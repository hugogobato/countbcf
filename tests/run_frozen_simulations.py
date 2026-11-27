#!/usr/bin/env python3
"""Run the committed simulation definitions offline with bounded resources.

The original R settings, DGPs, seeds and run_one_fit() bodies are parsed and
executed unchanged. Only package installation, destructive output initialization
and the outer loop are replaced. Each completed replicate is atomically added
to a CSV checkpoint. --smoke runs seed 1 of one selected configuration.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import datetime as dt
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import threading
import time

try:
    import psutil
except ImportError:
    psutil = None

THREAD_ENV = {key: "1" for key in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")}
DEPS = {"countbcf": ["countbcf"], "bcf_gauss": ["countbcf"],
        "causal_forest": ["grf"], "glm_poisson": ["stats", "MASS"],
        "glm_nb": ["MASS"], "glm_zip": ["pscl", "MASS"],
        "glm_zinb": ["pscl", "MASS"]}
ACTIVE: set[subprocess.Popen] = set()
ACTIVE_LOCK = threading.Lock()

# Evaluating the original expression objects preserves the function bodies and
# statistical settings. The two output-deletion expressions are skipped exactly;
# encountering any other unexpected top-level expression aborts execution.
R_DRIVER = r'''
.runner_args <- commandArgs(trailingOnly=TRUE)
.runner_lib <- Sys.getenv("CBCF_R_LIBRARY")
if (!nzchar(.runner_lib)) stop("CBCF_R_LIBRARY must identify the isolated library")
.libPaths(c(.runner_lib, .libPaths()))
options(warn=1)
.runner_method <- .runner_args[5]
.runner_packages <- strsplit(.runner_args[6], ",", fixed=TRUE)[[1]]
for (.runner_pkg in .runner_packages)
  suppressPackageStartupMessages(library(.runner_pkg, character.only=TRUE))
if (.runner_method %in% c("countbcf", "bcf_gauss")) {
  if (!startsWith(normalizePath(find.package("countbcf")),
                  paste0(normalizePath(.runner_lib), .Platform$file.sep)))
    stop("countbcf must be installed in CBCF_R_LIBRARY")
}
if (.runner_method == "causal_forest") {
  # grf's native thread pool does not obey OMP_NUM_THREADS. This process-local
  # resource wrapper changes only NULL's default from auto threads to one.
  # It covers training, S3 prediction and ATE's internal prediction calls.
  .runner_validate <- getFromNamespace("validate_num_threads", "grf")
  .runner_thread_wrapper <- local({
    original <- .runner_validate
    function(num.threads) original(if (is.null(num.threads)) 1L else num.threads)
  })
  assignInNamespace("validate_num_threads", .runner_thread_wrapper, "grf")
  stopifnot(getFromNamespace("validate_num_threads", "grf")(NULL) == 1L)
}
.runner_lines <- readLines(.runner_args[1], warn=FALSE)
.runner_start <- grep("^N_SIM[[:space:]]*<-", .runner_lines)
if (length(.runner_start) != 1L) stop("Expected exactly one N_SIM assignment")
.runner_expr <- parse(text=.runner_lines[.runner_start:length(.runner_lines)])
.runner_seen <- FALSE
for (.runner_ex in .runner_expr) {
  if (is.call(.runner_ex) && as.character(.runner_ex[[1]]) %in% c("<-", "=")) {
    eval(.runner_ex, envir=.GlobalEnv)
    if (identical(.runner_ex[[2]], as.name("run_one_fit"))) {
      .runner_seen <- TRUE
      break
    }
  } else if (identical(.runner_ex, quote(if (file.exists(OUT_CSV)) file.remove(OUT_CSV))) ||
             identical(.runner_ex, quote(if (file.exists(LOG_FILE)) file.remove(LOG_FILE)))) {
    next
  } else stop("Unexpected runner expression before run_one_fit: ",
              paste(deparse(.runner_ex), collapse=" "))
}
if (!.runner_seen || !is.function(run_one_fit)) stop("Missing run_one_fit")
stopifnot(identical(METHOD, .runner_method), N_SIM == 100L,
          NBURN == 1000L, NSIM == 1000L, NTHIN == 1L)
OUT_CSV <- normalizePath(.runner_args[2], mustWork=FALSE)
LOG_FILE <- normalizePath(.runner_args[3], mustWork=FALSE)
.runner_limit <- as.integer(.runner_args[4])
stopifnot(.runner_limit >= 1L, .runner_limit <= N_SIM)
.runner_existing <- if (file.exists(OUT_CSV))
  read.csv(OUT_CSV, stringsAsFactors=FALSE, check.names=FALSE) else NULL
if (!is.null(.runner_existing)) {
  stopifnot("sim" %in% names(.runner_existing),
    !anyDuplicated(.runner_existing$sim),
    all(.runner_existing$sim %in% seq_len(N_SIM)),
    all(.runner_existing$method == METHOD),
    all(.runner_existing$dgp == DGP_NAME),
    all(.runner_existing$N == N), all(.runner_existing$P == P),
    all(.runner_existing$ate_target == ATE_TARGET))
}
.runner_done <- if (is.null(.runner_existing)) integer() else .runner_existing$sim
log_msg("OFFLINE BEGIN method=%s requested=%d completed=%d NBURN=%d NSIM=%d NTHIN=%d",
        METHOD, .runner_limit, length(.runner_done), NBURN, NSIM, NTHIN)
for (.runner_sim in setdiff(seq_len(.runner_limit), .runner_done)) {
  log_msg("sim=%d/%d", .runner_sim, N_SIM)
  .runner_df <- run_one_fit(.runner_sim)
  stopifnot(nrow(.runner_df) == 1L, .runner_df$sim == .runner_sim)
  if (!is.null(.runner_existing) &&
      !identical(names(.runner_existing), names(.runner_df)))
    stop("Checkpoint schema differs from current runner")
  .runner_existing <- rbind(.runner_existing, .runner_df)
  .runner_existing <- .runner_existing[order(.runner_existing$sim), , drop=FALSE]
  .runner_tmp <- paste0(OUT_CSV, ".tmp")
  write.table(.runner_existing, .runner_tmp, sep=",", row.names=FALSE,
              col.names=TRUE, na="NA")
  stopifnot(file.rename(.runner_tmp, OUT_CSV))
  gc(verbose=FALSE)
}
log_msg("OFFLINE END method=%s rows=%d -> %s", METHOD, nrow(.runner_existing), OUT_CSV)
'''

R_ENVIRONMENT = r'''
.libPaths(c(Sys.getenv("CBCF_R_LIBRARY"), .libPaths()))
cat("CBCF\tR\t", R.version.string, "\n", sep="")
cat("CBCF\tRNG\t", paste(RNGkind(), collapse=","), "\n", sep="")
for (p in commandArgs(trailingOnly=TRUE)) {
  if (!requireNamespace(p, quietly=TRUE)) {
    cat("CBCF\tMISSING\t",p,"\n",sep="")
  } else {
    cat("CBCF\tPACKAGE\t",p,"\t",as.character(packageVersion(p)),"\t",
        normalizePath(find.package(p)),"\n",sep="")
    if (p == "countbcf") {
      f <- getLoadedDLLs()[["countbcf"]][["path"]]
      cat("CBCF\tNATIVE\t",normalizePath(f),"\n",sep="")
    }
  }
}
cat("CBCF\tSESSION_BEGIN\n")
print(sessionInfo())
cat("CBCF\tSESSION_END\n")
'''


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()


def atomic_json(path: Path, value) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def available_gib() -> float:
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 1024**2
    raise RuntimeError("Cannot read available host memory")


def memory_check(rss_budget: float) -> None:
    available = available_gib()
    needed = 8 + rss_budget
    if available < needed:
        raise RuntimeError(f"{available:.1f} GiB available; {needed:.1f} required "
                           "including the 8 GiB desktop reserve")



def terminate_active() -> None:
    # start_new_session=True gives each of our subprocess trees its own group.
    # Check that the still-running root owns that group before sending a signal.
    with ACTIVE_LOCK:
        processes = list(ACTIVE)
    for process in processes:
        try:
            if process.poll() is None and os.getpgid(process.pid) == process.pid:
                os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    deadline = time.monotonic() + 2
    while time.monotonic() < deadline and any(p.poll() is None for p in processes):
        time.sleep(.1)
    for process in processes:
        try:
            if process.poll() is None and os.getpgid(process.pid) == process.pid:
                os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


class ResourceWatch:
    """Conservative sum of RSS over our active subprocess roots/descendants."""
    def __init__(self, args):
        self.args = args
        self.stop_event = threading.Event()
        self.tripped = threading.Event()
        self.lock = threading.Lock()
        self.started = utc()
        self.reason = None
        self.samples = 0
        self.peak_rss_bytes = 0
        self.minimum_available_gib = available_gib()
        self.root_peaks = {}
        self.thread = threading.Thread(target=self.monitor, name="simulation-memory", daemon=True)

    def start(self):
        if psutil is None:
            raise RuntimeError("Install psutil before running: required for the aggregate RSS watchdog")
        self.thread.start()

    def monitor(self):
        try:
            while not self.stop_event.is_set():
                self.sample()
                if self.tripped.is_set():
                    terminate_active()
                    return
                self.stop_event.wait(.25)
        except Exception as error:
            # Losing the watchdog is itself a stop condition, not permission to
            # keep running an unmonitored pool.
            self.trip(f"Resource watchdog failed: {error}")
            terminate_active()

    def trip(self, reason):
        with self.lock:
            if not self.tripped.is_set():
                self.reason = reason
                self.tripped.set()
                print("RESOURCE STOP: " + reason, file=sys.stderr, flush=True)

    def sample(self):
        with ACTIVE_LOCK:
            roots = list(ACTIVE)
        seen = set()
        total = 0
        root_samples = {}
        for root in roots:
            if root.poll() is not None:
                continue
            try:
                process = psutil.Process(root.pid)
                members = [process] + process.children(recursive=True)
            except psutil.NoSuchProcess:
                continue
            rss = 0
            for member in members:
                if member.pid in seen:
                    continue
                try:
                    rss += member.memory_info().rss
                    seen.add(member.pid)
                except psutil.NoSuchProcess:
                    pass
            total += rss
            root_samples[root.pid] = rss
        available = available_gib()
        with self.lock:
            self.samples += 1
            self.peak_rss_bytes = max(self.peak_rss_bytes, total)
            self.minimum_available_gib = min(self.minimum_available_gib, available)
            for pid, rss in root_samples.items():
                self.root_peaks[pid] = max(self.root_peaks.get(pid, 0), rss)
        if total > self.args.rss_gb * 1024**3:
            self.trip(f"Aggregate subprocess RSS {total/1024**3:.2f} GiB exceeded "
                      f"{self.args.rss_gb:.2f} GiB budget")
        elif available < 8:
            self.trip(f"Host available memory {available:.2f} GiB fell below the 8 GiB reserve")

    def root_peak(self, pid):
        with self.lock:
            return self.root_peaks.get(pid, 0)

    def finish(self):
        self.stop_event.set()
        self.thread.join(timeout=5)
        report = {"started_utc": self.started, "finished_utc": utc(),
                  "sampling_seconds": .25, "samples": self.samples,
                  "aggregate_rss_budget_gib": self.args.rss_gb,
                  "per_process_address_space_gib": self.args.memory_gb,
                  "workers": self.args.workers,
                  "peak_aggregate_rss_bytes": self.peak_rss_bytes,
                  "minimum_host_available_gib": self.minimum_available_gib,
                  "subprocess_tree_peak_rss_bytes": self.root_peaks,
                  "stop_reason": self.reason,
                  "measurement": "Sum of RSS for active child roots and recursive descendants; shared pages counted repeatedly"}
        stamp = re.sub(r"[^0-9]", "", self.started)
        atomic_json(self.args.output / "status" / f"resources_{stamp}.json", report)
        atomic_json(self.args.output / "status/resource_peaks.json", report)
        return report


def git(root: Path, *args: str) -> str:
    completed = subprocess.run(["git", "-C", str(root), *args], check=False,
                               text=True, capture_output=True)
    return completed.stdout.strip() if completed.returncode == 0 else ""


def configurations(root: Path) -> list[dict]:
    out = []
    for study in ("count", "zi"):
        for path in sorted((root / "tests" / f"runners_{study}").glob("*.R")):
            source = path.read_text()
            fields = {}
            for name in ("METHOD", "DGP_NAME", "FACTOR_VAR", "N", "P", "ATE_TARGET",
                         "KAPPA", "COUNT_MODEL", "OUT_CSV", "NBURN", "NSIM", "NTHIN", "N_SIM"):
                match = re.search(rf"^{name}\s*<-\s*(.+?)\s*$", source, re.M)
                if match is None:
                    raise RuntimeError(f"Missing {name}: {path}")
                fields[name] = match.group(1).strip().strip('"')
            method = fields["METHOD"]
            if method not in DEPS:
                raise RuntimeError(f"Unrecognized method {method}")
            out.append({"runner": str(path.relative_to(root)), "study": study,
                        "method": method, "settings": fields,
                        "runner_sha256": sha256(path)})
    return out


def source_identity(root: Path) -> dict:
    paths = [root / "DESCRIPTION", root / "NAMESPACE"]
    for folder, suffixes in (("R", (".R",)), ("src", (".cpp", ".h", ".win"))):
        paths.extend(p for p in (root / folder).glob("*")
                     if p.is_file() and (p.suffix in suffixes or p.name == "Makevars"))
    frozen_driver = root / "tests/run_frozen_simulations.py"
    if sha256(frozen_driver) != sha256(Path(__file__).resolve()):
        raise RuntimeError("Invoke the driver matching the frozen checkout")
    paths.append(frozen_driver)
    return {str(p.relative_to(root)): sha256(p) for p in sorted(paths)}


def child_env(library: Path) -> dict:
    env = os.environ.copy()
    env.update(THREAD_ENV)
    env["CBCF_R_LIBRARY"] = str(library)
    env["R_DEFAULT_PACKAGES"] = "datasets,utils,grDevices,graphics,stats,methods"
    return env


def probe_environment(packages: list[str], library: Path, cap: float) -> tuple[dict, str]:
    cmd = ["prlimit", f"--as={int(cap * 1024**3)}", "--", "Rscript", "--vanilla",
           "-e", R_ENVIRONMENT, *packages]
    result = subprocess.run(cmd, env=child_env(library), text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError("Environment probe failed: " + result.stderr[-3000:])
    metadata = {"R": "", "RNG": "", "packages": {}, "missing": []}
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 2 or fields[0] != "CBCF":
            continue
        if fields[1] in ("R", "RNG"):
            metadata[fields[1]] = fields[2]
        elif fields[1] == "MISSING":
            metadata["missing"].append(fields[2])
        elif fields[1] == "PACKAGE":
            metadata["packages"][fields[2]] = {"version": fields[3], "path": fields[4]}
        elif fields[1] == "NATIVE":
            metadata["native_sha256"] = sha256(Path(fields[2]))
    return metadata, result.stdout + result.stderr


def checkpoint_rows(path: Path, config: dict) -> tuple[int, int, set[int]]:
    if not path.exists():
        return 0, 0, set()
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not {"sim", "method", "dgp", "N", "P", "ate_target", "error"}.issubset(reader.fieldnames):
            raise RuntimeError(f"Invalid checkpoint columns: {path}")
        rows = list(reader)
    sims = [int(row["sim"]) for row in rows]
    settings = config["settings"]
    if len(sims) != len(set(sims)) or any(sim < 1 or sim > 100 for sim in sims):
        raise RuntimeError(f"Duplicate or invalid replicate IDs: {path}")
    for row in rows:
        if (row["method"] != config["method"] or row["dgp"] != settings["DGP_NAME"] or
                int(row["N"]) != int(settings["N"].rstrip("L")) or
                int(row["P"]) != int(settings["P"].rstrip("L")) or
                float(row["ate_target"]) != float(settings["ATE_TARGET"])):
            raise RuntimeError(f"Checkpoint settings mismatch: {path}")
    failed = sum(row["error"] not in ("NA", "", "None") for row in rows)
    return len(rows), failed, set(sims)


def run_config(config: dict, args, run_identity: dict, wrapper: Path, watch: ResourceWatch) -> dict:
    root, output = args.root, args.output
    name = Path(config["runner"]).stem
    csv_path = output / "raw" / config["settings"]["OUT_CSV"]
    manifest = output / "manifests" / (name + ".json")
    status_path = output / "status" / (name + ".json")
    lock_path = output / "status" / (name + ".lock")
    identity = {"run": run_identity, "configuration": config}
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if manifest.exists():
            if json.loads(manifest.read_text()) != identity:
                raise RuntimeError(f"Source/environment identity changed; use a fresh output: {manifest}")
        elif csv_path.exists():
            raise RuntimeError(f"CSV without a strict identity manifest: {csv_path}")
        else:
            atomic_json(manifest, identity)
        count, failed, sims = checkpoint_rows(csv_path, config)
        wanted = set(range(1, args.replicates + 1))
        if wanted.issubset(sims):
            status = {"runner": config["runner"], "status": "already_complete",
                      "rows": count, "fit_errors": failed, "updated_utc": utc()}
            atomic_json(status_path, status)
            print(f"SKIP {name}: {count} rows ({failed} fit errors)", flush=True)
            return status
        if watch.tripped.is_set():
            raise RuntimeError(watch.reason)
        # The live watchdog enforces the RSS pool budget; each process also has
        # a hard address-space cap. No additional process starts below reserve.
        if available_gib() < 8:
            raise RuntimeError("Available host memory fell below the desktop reserve")
        started = time.monotonic()
        status = {"runner": config["runner"], "status": "running", "started_utc": utc(),
                  "requested_replicates": args.replicates, "previous_rows": count}
        atomic_json(status_path, status)
        print(f"START {name}: {count}/{args.replicates} rows", flush=True)
        command = ["prlimit", f"--as={int(args.memory_gb * 1024**3)}", "--", "Rscript",
                   "--vanilla", str(wrapper), str(root / config["runner"]), str(csv_path),
                   str(output / "logs" / (name + ".log")), str(args.replicates),
                   config["method"], ",".join(DEPS[config["method"]])]
        with (output / "logs" / (name + ".stdout.log")).open("a") as log:
            log.write(f"\nInvocation {utc()}\n")
            log.flush()
            process = subprocess.Popen(command, cwd=root, env=child_env(args.library),
                                       stdout=log, stderr=subprocess.STDOUT,
                                       start_new_session=True)
            with ACTIVE_LOCK:
                ACTIVE.add(process)
                stop_now = watch.tripped.is_set()
            if stop_now:
                terminate_active()
            try:
                returncode = process.wait()
            finally:
                with ACTIVE_LOCK:
                    ACTIVE.discard(process)
        count, failed, sims = checkpoint_rows(csv_path, config)
        status.update(status=("complete_with_fit_errors" if failed else "complete")
                      if returncode == 0 and wanted.issubset(sims) else "process_failed",
                      returncode=returncode, rows=count, fit_errors=failed,
                      wall_seconds=time.monotonic() - started, finished_utc=utc(),
                      sampled_subprocess_tree_peak_rss_bytes=watch.root_peak(process.pid))
        if csv_path.exists():
            status["csv_sha256"] = sha256(csv_path)
        atomic_json(status_path, status)
        print(f"END {name}: {status['status']}; {count} rows; "
              f"{status['wall_seconds']:.1f}s", flush=True)
        return status


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1],
                   help="Frozen source checkout (default: parent of tests)")
    p.add_argument("--output", type=Path, help="Default: ROOT/reproducibility/clean_run/simulations")
    p.add_argument("--library", type=Path, default=os.getenv("CBCF_R_LIBRARY"),
                   help="Isolated installed R library; defaults to CBCF_R_LIBRARY")
    p.add_argument("--study", choices=("count", "zi"), help="Restrict to one study")
    p.add_argument("--method", action="append", choices=sorted(DEPS),
                   help="Restrict to a method; repeat to select multiple")
    p.add_argument("--config", action="append", help="Runner filename substring; repeat to select multiple")
    p.add_argument("--replicates", type=int, default=100,
                   help="Run original seeds 1..N, N<=100; does not alter original N_SIM")
    p.add_argument("--smoke", action="store_true",
                   help="Run original seed 1 for exactly one configuration; default is small countbcf Poisson")
    p.add_argument("--workers", type=int, default=1, choices=range(1, 7),
                   help="Independent configurations at once; default 1, maximum 6 under aggregate RSS watchdog")
    p.add_argument("--rss-gb", type=float, default=4,
                   help="Aggregate subprocess RSS budget, >0 and <=6 GiB; default 4; preserve 8 GiB host reserve")
    p.add_argument("--memory-gb", type=float, default=2, help="Per-process address-space cap, >0 and <=2 GiB")
    p.add_argument("--list", action="store_true", help="Read-only inventory; no R processes, files or fits")
    p.add_argument("--check-deps", action="store_true", help="Read-only R dependency/environment probe; no fits")
    return p


def main() -> int:
    args = parser().parse_args()
    args.root = args.root.expanduser().resolve()
    args.output = (args.output or args.root / "reproducibility/clean_run/simulations").expanduser().resolve()
    if not 0 < args.memory_gb <= 2 or not 0 < args.rss_gb <= 6 or not 1 <= args.replicates <= 100:
        raise RuntimeError("Use 0<memory-gb<=2, 0<rss-gb<=6 and 1<=replicates<=100")
    configs = configurations(args.root)
    if args.study:
        configs = [c for c in configs if c["study"] == args.study]
    if args.method:
        configs = [c for c in configs if c["method"] in args.method]
    if args.config:
        configs = [c for c in configs if any(s in Path(c["runner"]).name for s in args.config)]
    if args.smoke:
        args.replicates = 1
        if not args.study and not args.method and not args.config:
            configs = [c for c in configs if Path(c["runner"]).name ==
                       "run_count_countbcf_linear_poisson_cate_N100_P5_ATE125.R"]
        if len(configs) != 1:
            raise RuntimeError("--smoke requires exactly one configuration; supply --config")
    if not configs:
        raise RuntimeError("No matching configurations")
    if args.list:
        counts = {}
        for config in configs:
            key = f"{config['study']}:{config['method']}"
            counts[key] = counts.get(key, 0) + 1
        print(json.dumps({"configurations": len(configs), "replicates_per_configuration": args.replicates,
                          "total_fits": len(configs) * args.replicates, "by_study_method": counts,
                          "runners": [c["runner"] for c in configs]}, indent=2))
        return 0
    if not shutil.which("prlimit") or not Path("/proc/meminfo").exists():
        raise RuntimeError("This local runner requires Linux prlimit and /proc/meminfo for enforced memory safety")
    if args.library is None:
        raise RuntimeError("Set CBCF_R_LIBRARY or --library; no packages are installed automatically")
    args.library = Path(args.library).expanduser().resolve()
    if not args.library.is_dir():
        raise RuntimeError(f"Missing isolated library: {args.library}")
    memory_check(args.rss_gb)
    required_packages = sorted({p for c in configs for p in DEPS[c["method"]]})
    # A fixed probe set lets a smoke configuration resume in a full-grid run.
    packages = sorted({p for deps in DEPS.values() for p in deps})
    environment, session = probe_environment(packages, args.library, args.memory_gb)
    missing_required = sorted(set(required_packages) & set(environment["missing"]))
    if args.check_deps:
        print(json.dumps(environment, indent=2))
        return 1 if missing_required else 0
    if missing_required:
        raise RuntimeError("Missing dependencies (install separately before rerun): " + ", ".join(missing_required))
    if "countbcf" in environment["packages"]:
        package_path = Path(environment["packages"]["countbcf"]["path"])
        if not package_path.is_relative_to(args.library):
            raise RuntimeError("countbcf must be installed in the isolated library")
    for folder in ("raw", "logs", "manifests", "status", "environment"):
        (args.output / folder).mkdir(parents=True, exist_ok=True)
    wrapper = args.output / "environment/runner.R"
    if wrapper.exists() and wrapper.read_text() != R_DRIVER:
        raise RuntimeError("Execution wrapper changed; use a fresh output directory")
    wrapper.write_text(R_DRIVER)
    run_identity = {"format": 1, "source_commit": git(args.root, "rev-parse", "HEAD"),
                    "source_tags": git(args.root, "tag", "--points-at", "HEAD").splitlines(),
                    "source_tracked_dirty": bool(git(args.root, "status", "--porcelain", "--untracked-files=no")),
                    "source_sha256": source_identity(args.root),
                    "R_environment": environment, "native_threads": 1,
                    "grf_resource_override": "validate_num_threads(NULL) -> 1; all statistical settings unchanged"}
    identity_path = args.output / "environment/identity.json"
    if identity_path.exists() and json.loads(identity_path.read_text()) != run_identity:
        raise RuntimeError("Run source/environment identity changed; use a fresh output directory")
    atomic_json(identity_path, run_identity)
    (args.output / "environment/sessionInfo.txt").write_text(session)
    watch = ResourceWatch(args)
    watch.start()
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=args.workers)
    results = []
    try:
        futures = [pool.submit(run_config, c, args, run_identity, wrapper, watch) for c in configs]
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
    except BaseException as error:
        watch.trip(f"Invocation cancelled: {type(error).__name__}: {error}")
        terminate_active()
        pool.shutdown(wait=True, cancel_futures=True)
        raise
    else:
        pool.shutdown(wait=True)
    finally:
        resource_report = watch.finish()
    if watch.tripped.is_set():
        raise RuntimeError(resource_report["stop_reason"])
    atomic_json(args.output / "status/last_invocation.json", {"completed_utc": utc(),
                "requested_configurations": len(configs), "replicates": args.replicates,
                "workers": args.workers, "memory_gb_per_process": args.memory_gb,
                "aggregate_rss_budget_gb": args.rss_gb,
                "results": sorted(results, key=lambda x: x["runner"])})
    failed = sum(r["status"] == "process_failed" for r in results)
    print(f"Finished {len(results)} configurations; {failed} process failures. "
          "Fit failures remain in the raw CSV error column.")
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("Interrupted; completed replicate checkpoints retained.", file=sys.stderr)
        sys.exit(130)
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
