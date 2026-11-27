#!/usr/bin/env python3
"""Capture compact plain-text R/Python/countbcf/Git provenance metadata.

Writes three compact (< 10 KB each) plain-text files into --out-dir
(default: reproducibility/environment/):
  - sessionInfo.txt       : R sessionInfo() output (with countbcf attached if installed)
  - package_versions.csv  : Sorted Package,Version table for countbcf & study dependencies
  - provenance.json       : Timestamp, Git HEAD/tag/dirty status, R/Python/countbcf
                            versions, OS/CPU metadata, and CLI arguments

Safe to run outside a Git checkout (e.g., from a release tarball) and contains
zero hardcoded local user paths.

Examples (run from repository root):
  python3 reproducibility/simulations/scripts/record_environment.py
  python3 reproducibility/simulations/scripts/record_environment.py --out-dir /tmp/env_check --rlib /path/to/rlib
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

RELEVANT_R_PACKAGES = (
    "countbcf",
    "Rcpp",
    "RcppArmadillo",
    "Rcereal",
    "GIGrvg",
    "fastDummies",
    "methods",
    "MASS",
    "pscl",
    "grf",
    "dplyr",
    "readr",
    "tibble",
    "tidyr",
    "splines",
    "ggplot2",
    "posterior",
    "ranger",
    "pROC",
    "sandwich",
    "lmtest",
    "scales",
    "coda",
    "boot",
)


def find_repo_root(start: Path | None = None) -> Path:
    if start is not None:
        return start.resolve()
    cur = Path(__file__).resolve().parent
    for cand in (cur, *cur.parents):
        if (cand / "DESCRIPTION").is_file() or (cand / ".git").exists():
            return cand
    return Path(__file__).resolve().parents[3]


def _run_git(repo_root: Path, *args: str) -> tuple[bool, str]:
    try:
        proc = subprocess.run(
            ["git", *args],
            cwd=str(repo_root),
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=10,
            check=False,
        )
    except (FileNotFoundError, subprocess.SubprocessError, OSError):
        return False, ""
    if proc.returncode != 0:
        return False, ""
    return True, proc.stdout.strip()


def collect_git_info(repo_root: Path) -> dict[str, Any]:
    ok, inside = _run_git(repo_root, "rev-parse", "--is-inside-work-tree")
    if not ok or inside.lower() != "true":
        return {
            "in_git_repo": False,
            "commit": None,
            "commit_short": None,
            "branch": None,
            "tags_at_head": [],
            "dirty": None,
            "describe": None,
        }

    ok_head, commit = _run_git(repo_root, "rev-parse", "HEAD")
    ok_short, commit_short = _run_git(repo_root, "rev-parse", "--short", "HEAD")
    ok_branch, branch = _run_git(repo_root, "rev-parse", "--abbrev-ref", "HEAD")
    ok_tags, tags_raw = _run_git(repo_root, "tag", "--points-at", "HEAD")
    ok_status, status_raw = _run_git(repo_root, "status", "--porcelain")
    ok_desc, describe = _run_git(repo_root, "describe", "--tags", "--always", "--dirty")

    tags = [t.strip() for t in tags_raw.splitlines() if t.strip()] if ok_tags else []
    return {
        "in_git_repo": True,
        "commit": commit if ok_head else None,
        "commit_short": commit_short if ok_short else None,
        "branch": branch if ok_branch else None,
        "tags_at_head": tags,
        "dirty": bool(status_raw) if ok_status else None,
        "describe": describe if ok_desc else None,
    }


def parse_description_version(repo_root: Path) -> str | None:
    desc = repo_root / "DESCRIPTION"
    if not desc.is_file():
        return None
    try:
        text = desc.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    m = re.search(r"^Version:\s*(\S+)", text, flags=re.MULTILINE)
    return m.group(1).strip() if m else None


def detect_cpu_model() -> str:
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        try:
            for line in cpuinfo.read_text(encoding="utf-8", errors="replace").splitlines():
                if line.lower().startswith("model name"):
                    parts = line.split(":", 1)
                    if len(parts) == 2 and parts[1].strip():
                        return parts[1].strip()
        except OSError:
            pass
    proc = platform.processor()
    return proc.strip() if proc and proc.strip() else "unknown"


def sanitize_cli_args(cli_args: list[str], repo_root: Path) -> list[str]:
    home = str(Path.home())
    root = str(repo_root.resolve())
    out: list[str] = []
    for arg in cli_args:
        val = arg
        if root and root in val:
            val = val.replace(root, ".")
        if home and home in val:
            val = val.replace(home, "~")
        out.append(val)
    return out


def collect_r_info(
    out_dir: Path,
    rlib: str | None = None,
    all_packages: bool = False,
    write_files: bool = True,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    r_code = r"""
out_dir <- Sys.getenv("CBCF_ENV_OUT_DIR", unset = "")
rlib <- Sys.getenv("CBCF_ENV_RLIB", unset = "")
all_pkgs <- Sys.getenv("CBCF_ENV_ALL_PKGS", unset = "0") == "1"
write_files <- Sys.getenv("CBCF_ENV_WRITE_FILES", unset = "1") == "1"
seed_pkgs <- strsplit(Sys.getenv("CBCF_ENV_SEED_PKGS", unset = ""), ",", fixed = TRUE)[[1L]]
seed_pkgs <- seed_pkgs[nzchar(seed_pkgs)]

if (nzchar(rlib) && dir.exists(rlib)) {
  .libPaths(c(rlib, .libPaths()))
}

cbcf_installed <- requireNamespace("countbcf", quietly = TRUE)
if (cbcf_installed) {
  suppressPackageStartupMessages(library(countbcf))
}

si <- utils::sessionInfo()
if (write_files) {
  writeLines(utils::capture.output(print(si)), file.path(out_dir, "sessionInfo.txt"))
}

ip_mat <- utils::installed.packages()
ip_df <- data.frame(
  Package = as.character(ip_mat[, "Package"]),
  Version = as.character(ip_mat[, "Version"]),
  stringsAsFactors = FALSE
)
ip_df <- ip_df[!duplicated(ip_df$Package), , drop = FALSE]

if (!all_pkgs) {
  session_pkgs <- unique(c(
    si$basePkgs,
    names(si$otherPkgs),
    names(si$loadedOnly),
    seed_pkgs
  ))
  present_seeds <- intersect(session_pkgs, ip_df$Package)
  dep_pkgs <- tryCatch({
    deps <- tools::package_dependencies(
      present_seeds,
      db = ip_mat,
      which = c("Depends", "Imports", "LinkingTo"),
      recursive = TRUE
    )
    unique(unlist(deps, use.names = FALSE))
  }, error = function(e) character(0))
  keep <- unique(c(present_seeds, dep_pkgs))
  ip_df <- ip_df[ip_df$Package %in% keep, , drop = FALSE]
}

ip_df <- ip_df[order(ip_df$Package), , drop = FALSE]
if (write_files) {
  utils::write.csv(ip_df, file.path(out_dir, "package_versions.csv"), row.names = FALSE)
}

cbcf_ver <- if (cbcf_installed) as.character(utils::packageVersion("countbcf")) else ""
cat("R_VERSION=", paste(R.version$major, R.version$minor, sep = "."), "\n", sep = "")
cat("R_VERSION_STRING=", R.version.string, "\n", sep = "")
cat("R_PLATFORM=", R.version$platform, "\n", sep = "")
cat("COUNTBCF_INSTALLED=", if (cbcf_installed) "true" else "false", "\n", sep = "")
cat("COUNTBCF_VERSION=", cbcf_ver, "\n", sep = "")
cat("N_PACKAGES_RECORDED=", nrow(ip_df), "\n", sep = "")
"""

    env = os.environ.copy()
    env["CBCF_ENV_OUT_DIR"] = str(out_dir)
    env["CBCF_ENV_RLIB"] = rlib or ""
    env["CBCF_ENV_ALL_PKGS"] = "1" if all_packages else "0"
    env["CBCF_ENV_WRITE_FILES"] = "1" if write_files else "0"
    env["CBCF_ENV_SEED_PKGS"] = ",".join(RELEVANT_R_PACKAGES)
    if rlib:
        prev = env.get("R_LIBS", "")
        env["R_LIBS"] = f"{rlib}:{prev}" if prev else rlib

    info: dict[str, Any] = {
        "available": False,
        "version": None,
        "version_string": None,
        "platform": None,
        "countbcf_installed": False,
        "countbcf_version": None,
        "n_packages_recorded": 0,
    }

    try:
        proc = subprocess.run(
            ["Rscript", "--vanilla", "-e", r_code],
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=60,
            check=False,
        )
    except (FileNotFoundError, subprocess.SubprocessError, OSError) as exc:
        (out_dir / "sessionInfo.txt").write_text(
            f"Rscript unavailable while capturing environment: {exc}\n",
            encoding="utf-8",
        )
        (out_dir / "package_versions.csv").write_text("Package,Version\n", encoding="utf-8")
        return info

    if proc.returncode != 0:
        err_msg = (proc.stderr or proc.stdout or "").strip()
        (out_dir / "sessionInfo.txt").write_text(
            f"Rscript returned exit code {proc.returncode}:\n{err_msg}\n",
            encoding="utf-8",
        )
        (out_dir / "package_versions.csv").write_text("Package,Version\n", encoding="utf-8")
        return info

    kv: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            kv[k.strip()] = v.strip()

    info["available"] = True
    info["version"] = kv.get("R_VERSION") or None
    info["version_string"] = kv.get("R_VERSION_STRING") or None
    info["platform"] = kv.get("R_PLATFORM") or None
    info["countbcf_installed"] = kv.get("COUNTBCF_INSTALLED") == "true"
    info["countbcf_version"] = kv.get("COUNTBCF_VERSION") or None
    try:
        info["n_packages_recorded"] = int(kv.get("N_PACKAGES_RECORDED", "0"))
    except ValueError:
        info["n_packages_recorded"] = 0
    return info


def capture_environment(
    out_dir: Path,
    *,
    repo_root: Path | None = None,
    rlib: str | None = None,
    script: str | None = None,
    cli_args: list[str] | None = None,
    extra: dict[str, Any] | None = None,
    all_packages: bool = False,
    overwrite_r_files: bool = True,
    provenance_filename: str = "provenance.json",
) -> dict[str, Any]:
    root = find_repo_root(repo_root)
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    write_r = overwrite_r_files or not (
        (out_dir / "sessionInfo.txt").is_file() and (out_dir / "package_versions.csv").is_file()
    )
    r_info = collect_r_info(out_dir, rlib=rlib, all_packages=all_packages, write_files=write_r)
    r_info["countbcf_source_version"] = parse_description_version(root)

    provenance: dict[str, Any] = {
        "schema_version": 1,
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "script": script or "reproducibility/simulations/scripts/record_environment.py",
        "cli_args": sanitize_cli_args(list(cli_args or []), root),
        "git": collect_git_info(root),
        "r": r_info,
        "python": {
            "version": platform.python_version(),
        },
        "system": {
            "os": platform.system(),
            "os_release": platform.release(),
            "machine": platform.machine(),
            "cpu_count": os.cpu_count(),
            "cpu_model": detect_cpu_model(),
        },
        "files": {
            "session_info": "sessionInfo.txt",
            "package_versions": "package_versions.csv",
            "provenance": provenance_filename,
        },
    }
    if extra:
        provenance["run"] = extra

    (out_dir / provenance_filename).write_text(
        json.dumps(provenance, indent=2, sort_keys=False) + "\n",
        encoding="utf-8",
    )
    return provenance


def main() -> int:
    repo_root = find_repo_root()
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=repo_root / "reproducibility" / "environment",
        help="Destination directory for sessionInfo.txt, package_versions.csv, provenance.json",
    )
    parser.add_argument(
        "--rlib",
        type=str,
        default=None,
        help="Optional R library path containing countbcf",
    )
    parser.add_argument(
        "--all-packages",
        action="store_true",
        help="Record all installed R packages instead of countbcf + study dependency closure",
    )
    args = parser.parse_args()

    rlib_raw = args.rlib or os.environ.get("CBCF_R_LIBRARY") or None
    rlib = str(Path(rlib_raw).resolve()) if rlib_raw else None
    prov = capture_environment(
        args.out_dir,
        repo_root=repo_root,
        rlib=rlib,
        script="reproducibility/simulations/scripts/record_environment.py",
        cli_args=sys.argv[1:],
        all_packages=args.all_packages,
    )
    commit = prov["git"]["commit_short"] or "not-a-git-repo"
    cbcf_v = prov["r"]["countbcf_version"] or f"not-installed (source {prov['r']['countbcf_source_version']})"
    print(
        f"Recorded environment provenance in {args.out_dir.resolve()} "
        f"(git={commit}, R={prov['r']['version']}, countbcf={cbcf_v}, "
        f"packages={prov['r']['n_packages_recorded']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
