#!/usr/bin/env python3
"""Unified, hardware-aware local runner for the corrected synthetic Monte Carlo study.

Supports three presets plus custom filters:
  - smoke     : 1 seed (41001), tiny MCMC budget (nburn=40, nsim=40), two representative
                DGPs (linear_poisson_cate, linear_zip_cate) across countbcf + comparators.
                Completes in ~15-30 seconds to verify end-to-end execution.
  - ref       : Reference cell (N=250, P=5, ATE=1.25) across all 8 corrected DGPs and
                5 methods per study (seeds 41001:41100 by default).
  - ablations : Six one-at-a-time ablation settings (N in {100, 500}, P in {50, 250},
                ATE in {0.50, 2.50}) across all 8 corrected DGPs.
  - all       : Reference cell + all six ablation settings.

Examples (run from repository root):
  python3 reproducibility/simulations/scripts/run_benchmark.py --mode smoke
  python3 reproducibility/simulations/scripts/run_benchmark.py --mode ref --methods glm_poisson,glm_nb,glm_zip,glm_zinb,causal_forest
  python3 reproducibility/simulations/scripts/run_benchmark.py --mode ref --seeds 41001:41020 --workers 4
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from record_environment import capture_environment

SIM_ROOT = Path(__file__).resolve().parents[1]

COUNT_DGPS = [
    "linear_poisson_cate",
    "nonlinear_poisson_cate",
    "linear_nb_cate",
    "nonlinear_nb_cate",
]
ZI_DGPS = [
    "linear_zip_cate",
    "nonlinear_zip_cate",
    "linear_zinb_cate",
    "nonlinear_zinb_cate",
]
COUNT_METHODS = ["countbcf", "bcf_gauss", "glm_poisson", "glm_nb", "causal_forest"]
ZI_METHODS = ["countbcf", "bcf_gauss", "glm_zip", "glm_zinb", "causal_forest"]

REF_CELLS = [("REF", 250, 5, 1.25)]
ABLATION_CELLS = [
    ("N", 100, 5, 1.25),
    ("N", 500, 5, 1.25),
    ("P", 250, 50, 1.25),
    ("P", 250, 250, 1.25),
    ("ATE", 250, 5, 0.50),
    ("ATE", 250, 5, 2.50),
]


def parse_seeds(spec: str) -> list[int]:
    out: list[int] = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if ":" in part:
            lo_s, hi_s = part.split(":", 1)
            lo, hi = int(lo_s), int(hi_s)
            if lo > hi:
                raise ValueError(f"Invalid seed range: {part}")
            out.extend(range(lo, hi + 1))
        else:
            out.append(int(part))
    if not out:
        raise ValueError(f"Empty seed specification: {spec}")
    return out


def detect_worker_budget(requested: int | None) -> tuple[int, int]:
    """Choose safe worker count and GRF thread count respecting CPU load and RAM."""
    cpus = os.cpu_count() or 4
    try:
        load1 = os.getloadavg()[0]
    except OSError:
        load1 = 0.0
    avail_gb = 8.0
    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        for line in meminfo.read_text().splitlines():
            if line.startswith("MemAvailable:"):
                avail_gb = int(line.split()[1]) / (1024.0 * 1024.0)
                break
    headroom_cpus = max(1, int(cpus - max(2.0, load1) - 2))
    ram_cap = max(1, int((avail_gb - 4.0) / 0.75))
    workers = min(8, headroom_cpus, ram_cap)
    if requested is not None:
        workers = max(1, requested)
    grf_threads = 2 if workers * 2 <= max(2, cpus - 2) else 1
    return workers, grf_threads


def cell_tag(n: int, p: int, ate: float) -> str:
    return f"N{n}_P{p}_ATE{int(round(ate * 100))}"


def seeds_tag(seeds: list[int]) -> str:
    return f"{seeds[0]}_{seeds[-1]}" if len(seeds) > 1 else str(seeds[0])


def build_jobs(
    mode: str,
    methods_filter: set[str] | None,
    dgps_filter: set[str] | None,
) -> list[tuple[str, str, int, int, float]]:
    if mode == "smoke":
        jobs = [
            ("countbcf", "linear_poisson_cate", 250, 5, 1.25),
            ("glm_poisson", "linear_poisson_cate", 250, 5, 1.25),
            ("countbcf", "linear_zip_cate", 250, 5, 1.25),
            ("bcf_gauss", "linear_zip_cate", 250, 5, 1.25),
        ]
    else:
        cells = (
            REF_CELLS
            if mode == "ref"
            else ABLATION_CELLS
            if mode == "ablations"
            else REF_CELLS + ABLATION_CELLS
        )
        jobs = []
        for _, n, p, ate in cells:
            for dgp in COUNT_DGPS:
                for method in COUNT_METHODS:
                    jobs.append((method, dgp, n, p, ate))
            for dgp in ZI_DGPS:
                for method in ZI_METHODS:
                    jobs.append((method, dgp, n, p, ate))

    if methods_filter is not None:
        jobs = [j for j in jobs if j[0] in methods_filter]
    if dgps_filter is not None:
        jobs = [j for j in jobs if j[1] in dgps_filter]
    return jobs


def run_one_job(
    method: str,
    dgp: str,
    n: int,
    p: int,
    ate: float,
    seeds_spec: str,
    expected_n_seeds: int,
    out_dir: Path,
    rlib: str | None,
    grf_threads: int,
    nburn: int,
    nsim: int,
    nthin: int,
) -> dict:
    ctag = cell_tag(n, p, ate)
    stag = seeds_tag(parse_seeds(seeds_spec))
    raw_dir = out_dir / "raw"
    log_dir = out_dir / "logs"
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    prefix = raw_dir / f"{method}__{dgp}__{ctag}__{stag}"
    log_path = log_dir / f"{method}__{dgp}__{ctag}__{stag}.log"

    env = os.environ.copy()
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        CBCF_NBURN=str(nburn),
        CBCF_NSIM=str(nsim),
        CBCF_NTHIN=str(nthin),
    )
    if rlib:
        env["CBCF_R_LIBRARY"] = rlib
        prev = env.get("R_LIBS", "")
        env["R_LIBS"] = f"{rlib}:{prev}" if prev else rlib

    cmd = [
        "Rscript",
        str(SIM_ROOT / "scripts" / "fit_runner.R"),
        str(SIM_ROOT),
        method,
        dgp,
        seeds_spec,
        str(prefix),
        str(grf_threads),
        str(n),
        str(p),
        f"{ate:.2f}",
    ]
    t0 = time.time()
    with log_path.open("w") as lf:
        proc = subprocess.run(cmd, env=env, stdout=lf, stderr=subprocess.STDOUT, text=True)
    elapsed = time.time() - t0

    m_csv = Path(f"{prefix}_metrics.csv")
    q_csv = Path(f"{prefix}_quintiles.csv")
    n_rows = n_q = n_err = 0
    if m_csv.exists():
        with m_csv.open() as f:
            rows = list(csv.DictReader(f))
            n_rows = len(rows)
            n_err = sum(1 for r in rows if r["error"] not in ("NA", "", "NULL"))
    if q_csv.exists():
        with q_csv.open() as f:
            n_q = sum(1 for _ in csv.DictReader(f))

    ok = proc.returncode == 0 and n_rows == expected_n_seeds and n_q == 5 * expected_n_seeds
    return {
        "method": method,
        "dgp": dgp,
        "cell": ctag,
        "rc": proc.returncode,
        "ok": ok,
        "elapsed": elapsed,
        "n_rows": n_rows,
        "n_q": n_q,
        "n_err": n_err,
        "log": str(log_path),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mode", choices=("smoke", "ref", "ablations", "all"), default="smoke")
    parser.add_argument("--methods", type=str, default=None, help="Comma-separated method filter")
    parser.add_argument("--dgps", type=str, default=None, help="Comma-separated DGP filter")
    parser.add_argument("--seeds", type=str, default=None, help="Seed range (default: 41001 for smoke, 41001:41100 otherwise)")
    parser.add_argument("--workers", type=int, default=None, help="Max concurrent R workers")
    parser.add_argument("--rlib", type=str, default=None, help="Optional R library path containing countbcf")
    parser.add_argument("--nburn", type=int, default=None, help="MCMC burn-in (default: 40 for smoke, 1000 otherwise)")
    parser.add_argument("--nsim", type=int, default=None, help="MCMC saved draws (default: 40 for smoke, 1000 otherwise)")
    parser.add_argument("--nthin", type=int, default=1, help="MCMC thinning (default: 1)")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory (default: results/smoke for smoke, results/ otherwise)")
    args = parser.parse_args()

    seeds_spec = args.seeds or ("41001" if args.mode == "smoke" else "41001:41100")
    seeds = parse_seeds(seeds_spec)
    nburn = args.nburn if args.nburn is not None else (40 if args.mode == "smoke" else 1000)
    nsim = args.nsim if args.nsim is not None else (40 if args.mode == "smoke" else 1000)
    out_dir = (args.out_dir or (SIM_ROOT / "results" / "smoke" if args.mode == "smoke" else SIM_ROOT / "results")).resolve()

    methods_filter = {m.strip() for m in args.methods.split(",") if m.strip()} if args.methods else None
    dgps_filter = {d.strip() for d in args.dgps.split(",") if d.strip()} if args.dgps else None
    jobs = build_jobs(args.mode, methods_filter, dgps_filter)
    if not jobs:
        print("No jobs matched the requested filters.", file=sys.stderr)
        return 1

    rlib_raw = args.rlib or os.environ.get("CBCF_R_LIBRARY") or None
    rlib = str(Path(rlib_raw).resolve()) if rlib_raw else None
    workers, grf_threads = detect_worker_budget(args.workers)
    workers = min(workers, len(jobs))
    env_dir = out_dir / "environment"
    prov = capture_environment(
        env_dir,
        rlib=rlib,
        script="reproducibility/simulations/scripts/run_benchmark.py",
        cli_args=sys.argv[1:],
        extra={
            "mode": args.mode,
            "seeds": seeds_spec,
            "n_seeds": len(seeds),
            "nburn": nburn,
            "nsim": nsim,
            "nthin": args.nthin,
            "workers": workers,
            "grf_threads": grf_threads,
            "n_jobs": len(jobs),
            "methods_filter": sorted(methods_filter) if methods_filter else None,
            "dgps_filter": sorted(dgps_filter) if dgps_filter else None,
        },
    )
    git_tag_str = f" tags={prov['git']['tags_at_head']}" if prov["git"]["tags_at_head"] else ""
    print(
        f"Recorded provenance in {env_dir} "
        f"(git={prov['git']['commit_short'] or 'none'}{git_tag_str}, "
        f"dirty={prov['git']['dirty']}, R={prov['r']['version']}, "
        f"countbcf={prov['r']['countbcf_version'] or 'not-installed'})",
        flush=True,
    )
    print(
        f"Running mode={args.mode}: {len(jobs)} job(s), {len(seeds)} seed(s)/job "
        f"(nburn={nburn}, nsim={nsim}, workers={workers}, out_dir={out_dir})",
        flush=True,
    )

    t0 = time.time()
    results = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [
            ex.submit(
                run_one_job, m, d, n, p, ate, seeds_spec, len(seeds),
                out_dir, rlib, grf_threads, nburn, nsim, args.nthin,
            )
            for (m, d, n, p, ate) in jobs
        ]
        for idx, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            results.append(r)
            status = "OK" if r["ok"] else "FAIL"
            print(
                f"[{idx:3d}/{len(jobs)} {status}] {r['method']:13s} {r['dgp']:23s} {r['cell']:16s} "
                f"rows={r['n_rows']}/{len(seeds)} q={r['n_q']}/{5 * len(seeds)} err={r['n_err']} ({r['elapsed']:.1f}s)",
                flush=True,
            )

    bad = [r for r in results if not r["ok"]]
    print(f"\nCompleted {len(results)} job(s) in {time.time() - t0:.1f}s; failed={len(bad)}")
    if bad:
        for b in bad:
            print("  FAILED:", b)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
