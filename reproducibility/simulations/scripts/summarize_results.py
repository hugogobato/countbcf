#!/usr/bin/env python3
"""Aggregate and verify corrected synthetic benchmark results.

Reads per-replicate *_metrics.csv and *_quintiles.csv files from --raw-dir
(default: reproducibility/simulations/results/raw/), optionally extracting
matching CSVs from --import-zips-dir first, verifies paired dataset truth
across methods, and writes summary_all.csv, quintiles_all.csv, SUMMARY.md,
and LaTeX comparator tables into --out-dir.

Example (run from repository root):
  python3 reproducibility/simulations/scripts/summarize_results.py
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import statistics
import sys
import zipfile
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from record_environment import capture_environment

SIM_ROOT = Path(__file__).resolve().parents[1]

COUNT_DGPS = [
    ("linear_poisson_cate", "Linear Poisson"),
    ("nonlinear_poisson_cate", "Nonlinear Poisson"),
    ("linear_nb_cate", "Linear NB"),
    ("nonlinear_nb_cate", "Nonlinear NB"),
]
ZI_DGPS = [
    ("linear_zip_cate", "Linear ZIP"),
    ("nonlinear_zip_cate", "Nonlinear ZIP"),
    ("linear_zinb_cate", "Linear ZINB"),
    ("nonlinear_zinb_cate", "Nonlinear ZINB"),
]
STUDY_METHODS = {
    "count": [
        ("countbcf", "CountBCF"),
        ("bcf_gauss", "Gaussian BCF"),
        ("glm_poisson", "Poisson GLM"),
        ("glm_nb", "NB GLM"),
        ("causal_forest", "Causal forest"),
    ],
    "zi": [
        ("countbcf", "CountBCF"),
        ("bcf_gauss", "Gaussian BCF"),
        ("glm_zip", "ZIP GLM"),
        ("glm_zinb", "ZINB GLM"),
        ("causal_forest", "Causal forest"),
    ],
}

CANONICAL_CELLS = [
    (250, 5, 125, "REF"),
    (100, 5, 125, "N"),
    (500, 5, 125, "N"),
    (250, 50, 125, "P"),
    (250, 250, 125, "P"),
    (250, 5, 50, "ATE"),
    (250, 5, 250, "ATE"),
]


def _infer_factor_varied(n: int, p: int, ate_cents: int) -> str:
    if (n, p, ate_cents) == (250, 5, 125):
        return "REF"
    if p == 5 and ate_cents == 125:
        return "N"
    if n == 250 and ate_cents == 125:
        return "P"
    if n == 250 and p == 5:
        return "ATE"
    return "CUSTOM"


def row_cell(row: dict) -> tuple[int, int, int, str]:
    n = int(float(row.get("N") or 250))
    p = int(float(row.get("P") or 5))
    ate_cents = round(float(row.get("ate_target") or 1.25) * 100)
    fv = row.get("factor_varied") or _infer_factor_varied(n, p, ate_cents)
    return n, p, ate_cents, fv


def ordered_cells(rows: list[dict]) -> list[tuple[int, int, int, str]]:
    present = {row_cell(r)[:3]: row_cell(r)[3] for r in rows}
    ordered = [c for c in CANONICAL_CELLS if c[:3] in present]
    seen = {c[:3] for c in ordered}
    for (n, p, ate_cents), fv in sorted(present.items()):
        if (n, p, ate_cents) not in seen:
            ordered.append((n, p, ate_cents, fv))
    return ordered


def safe_mean(rows: list[dict], key: str) -> float:
    vals = []
    for r in rows:
        raw = r.get(key)
        if raw in (None, "", "NA", "NaN", "NULL", "Inf", "-Inf"):
            continue
        val = float(raw)
        if math.isfinite(val):
            vals.append(val)
    return statistics.mean(vals) if vals else float("nan")


def fmt_metric(val: float, fmt: str, mult: float = 1.0) -> str:
    if not math.isfinite(val):
        return "--"
    return format(val * mult, fmt)


def import_zips(zips_dir: Path, raw_dir: Path) -> int:
    imported = 0
    raw_dir.mkdir(parents=True, exist_ok=True)
    for zp in sorted(zips_dir.glob("*.zip")):
        with zipfile.ZipFile(zp, "r") as zf:
            for member in zf.namelist():
                name = Path(member).name
                if name.endswith("_metrics.csv") or name.endswith("_quintiles.csv"):
                    (raw_dir / name).write_bytes(zf.read(member))
                    imported += 1
    return imported


def load_all_rows(raw_dir: Path) -> tuple[list[dict], list[dict]]:
    m_map: dict[tuple[str, str, int, int, int, int], dict] = {}
    q_map: dict[tuple[str, str, int, int, int, int, int], dict] = {}
    for mp in sorted(raw_dir.glob("*_metrics.csv")):
        with mp.open() as f:
            for row in csv.DictReader(f):
                n, p, ate_cents, _ = row_cell(row)
                m_map[(row["method"], row["dgp"], n, p, ate_cents, int(row["seed"]))] = row
    for qp in sorted(raw_dir.glob("*_quintiles.csv")):
        with qp.open() as f:
            for row in csv.DictReader(f):
                n, p, ate_cents, _ = row_cell(row)
                q_map[(row["method"], row["dgp"], n, p, ate_cents, int(row["seed"]), int(row["truth_quintile"]))] = row
    return list(m_map.values()), list(q_map.values())


def verify_paired_truth(m_rows: list[dict]) -> None:
    ref: dict[tuple[str, int, int, int, int], tuple[float, float]] = {}
    for r in m_rows:
        n, p, ate_cents, _ = row_cell(r)
        key = (r["dgp"], n, p, ate_cents, int(r["seed"]))
        pair = (float(r["true_ate"]), float(r["cate_sd_true"]))
        if key not in ref:
            ref[key] = pair
        else:
            ate0, sd0 = ref[key]
            assert abs(ate0 - pair[0]) < 1e-10 and abs(sd0 - pair[1]) < 1e-10, f"Unpaired truth for {key}"


def summarize_subset(m_rows: list[dict], seed_filter, label: str) -> list[dict]:
    out = []
    cells = ordered_cells(m_rows)
    by_key: dict[tuple[str, str, str, int, int, int], list[dict]] = {}
    for r in m_rows:
        if not seed_filter(int(r["seed"])):
            continue
        n, p, ate_cents, _ = row_cell(r)
        by_key.setdefault((r["study"], r["dgp"], r["method"], n, p, ate_cents), []).append(r)

    for n, p, ate_cents, fv in cells:
        ate_target = ate_cents / 100.0
        for study, dgp_list, methods in [
            ("count", COUNT_DGPS, STUDY_METHODS["count"]),
            ("zi", ZI_DGPS, STUDY_METHODS["zi"]),
        ]:
            for dgp, dgp_label in dgp_list:
                for method, method_label in methods:
                    sub = by_key.get((study, dgp, method, n, p, ate_cents), [])
                    if not sub:
                        continue
                    ok = [r for r in sub if r["error"] in ("NA", "", "NULL")]
                    base = {
                        "subset": label, "factor_varied": fv, "N": n, "P": p, "ate_target": ate_target,
                        "study": study, "dgp": dgp, "dgp_label": dgp_label,
                        "method": method, "method_label": method_label,
                        "n_total": len(sub), "r": len(ok), "n_fail": len(sub) - len(ok),
                    }
                    if not ok:
                        out.append(base)
                        continue
                    sq_errs = [(float(r["ate_mean"]) - float(r["true_ate"])) ** 2 for r in ok]
                    biases = [float(r["ate_mean"]) - float(r["true_ate"]) for r in ok]
                    pehes = [float(r["pehe"]) for r in ok if r.get("pehe") not in (None, "", "NA", "NaN")]
                    out.append({
                        **base,
                        "ate_rmse": math.sqrt(statistics.mean(sq_errs)),
                        "ate_bias": statistics.mean(biases),
                        "ate_cov95": safe_mean(ok, "ate_coverage"),
                        "ate_width": safe_mean(ok, "ate_width"),
                        "pehe_mean": statistics.mean(pehes) if pehes else float("nan"),
                        "pehe_median": statistics.median(pehes) if pehes else float("nan"),
                        "pehe_sd": statistics.stdev(pehes) if len(pehes) > 1 else 0.0,
                        "cate_cov95": safe_mean(ok, "cate_cov95"),
                        "cate_width95": safe_mean(ok, "cate_ci_width95"),
                        "cate_cor": safe_mean(ok, "cate_cor"),
                        "elapsed_sec": safe_mean(ok, "elapsed_sec"),
                    })
    return out


def summarize_quintiles(q_rows: list[dict], seed_filter, label: str) -> list[dict]:
    out = []
    cells = ordered_cells(q_rows)
    by_key: dict[tuple[str, str, str, int, int, int, int], list[dict]] = {}
    for r in q_rows:
        if r["error"] not in ("NA", "", "NULL") or not seed_filter(int(r["seed"])):
            continue
        n, p, ate_cents, _ = row_cell(r)
        by_key.setdefault(
            (r["study"], r["dgp"], r["method"], n, p, ate_cents, int(r["truth_quintile"])), []
        ).append(r)

    for n, p, ate_cents, fv in cells:
        ate_target = ate_cents / 100.0
        for study, dgp_list, methods in [
            ("count", COUNT_DGPS, STUDY_METHODS["count"]),
            ("zi", ZI_DGPS, STUDY_METHODS["zi"]),
        ]:
            for dgp, dgp_label in dgp_list:
                for method, method_label in methods:
                    for q in range(1, 6):
                        sub = by_key.get((study, dgp, method, n, p, ate_cents, q), [])
                        if not sub:
                            continue
                        out.append({
                            "subset": label, "factor_varied": fv, "N": n, "P": p, "ate_target": ate_target,
                            "study": study, "dgp": dgp, "dgp_label": dgp_label,
                            "method": method, "method_label": method_label,
                            "truth_quintile": q, "r": len(sub),
                            "mean_truth": safe_mean(sub, "mean_truth"),
                            "mean_estimate": safe_mean(sub, "mean_estimate"),
                            "mean_bias": safe_mean(sub, "bias"),
                            "mean_rmse": safe_mean(sub, "rmse"),
                            "mean_cov95": safe_mean(sub, "coverage"),
                            "mean_width": safe_mean(sub, "width"),
                        })
    return out


def write_latex_tables(summary_ref: list[dict], out_dir: Path) -> None:
    for study, dgp_list, methods in [
        ("count", COUNT_DGPS, STUDY_METHODS["count"]),
        ("zi", ZI_DGPS, STUDY_METHODS["zi"]),
    ]:
        lines = [
            r"\begin{tabular}{llrrrrrrrr}",
            r"\toprule",
            r"& & & \multicolumn{3}{c}{ATE} & \multicolumn{4}{c}{CATE} \\",
            r"\cmidrule(lr){4-6}\cmidrule(lr){7-10}",
            r"Design & Method & $r$ & RMSE & Cov. (\%) & Width & PEHE (Mean) & PEHE (Med.) & Cov. (\%) & Width \\",
            r"\midrule",
        ]
        for dgp, dgp_label in dgp_list:
            first = True
            for method, method_label in methods:
                row = next((x for x in summary_ref if x["dgp"] == dgp and x["method"] == method), None)
                dcol = dgp_label if first else ""
                first = False
                if row is None or row["r"] == 0:
                    lines.append(f"{dcol} & {method_label} & 0 & -- & -- & -- & -- & -- & -- & -- \\\\")
                else:
                    lines.append(
                        f"{dcol} & {method_label} & {row['r']} & "
                        f"{fmt_metric(row['ate_rmse'], '.2f')} & {fmt_metric(row['ate_cov95'], '.1f', 100.0)} & "
                        f"{fmt_metric(row['ate_width'], '.2f')} & {fmt_metric(row['pehe_mean'], '.2f')} & "
                        f"{fmt_metric(row['pehe_median'], '.2f')} & {fmt_metric(row['cate_cov95'], '.1f', 100.0)} & "
                        f"{fmt_metric(row['cate_width95'], '.2f')} \\\\"
                    )
            lines.append(r"\addlinespace")
        lines.extend([r"\bottomrule", r"\end{tabular}"])
        (out_dir / f"comparators_{study}_corrected.tex").write_text("\n".join(lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--raw-dir", type=Path, default=SIM_ROOT / "results" / "raw")
    parser.add_argument("--out-dir", type=Path, default=SIM_ROOT / "results" / "tables")
    parser.add_argument("--import-zips-dir", type=Path, default=None, help="Optional folder of result ZIPs to unpack into --raw-dir")
    args = parser.parse_args()

    raw_dir = args.raw_dir.resolve()
    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    imported = 0
    if args.import_zips_dir is not None and args.import_zips_dir.is_dir():
        imported = import_zips(args.import_zips_dir.resolve(), raw_dir)

    if not raw_dir.is_dir():
        raise SystemExit(f"Raw results directory does not exist: {raw_dir}")

    m_rows, q_rows = load_all_rows(raw_dir)
    if not m_rows:
        raise SystemExit(f"No *_metrics.csv files found in {raw_dir}")
    verify_paired_truth(m_rows)

    all_rows = []
    all_q = []
    for label, fn in [
        ("all_100", lambda s: 41001 <= s <= 41100),
        ("batch20", lambda s: 41001 <= s <= 41020),
        ("batch80", lambda s: 41021 <= s <= 41100),
    ]:
        all_rows.extend(summarize_subset(m_rows, fn, label))
        all_q.extend(summarize_quintiles(q_rows, fn, label))

    if all_rows:
        fields = list(dict.fromkeys(k for r in all_rows for k in r.keys()))
        with (out_dir / "summary_all.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(all_rows)
    if all_q:
        qfields = list(dict.fromkeys(k for r in all_q for k in r.keys()))
        with (out_dir / "quintiles_all.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=qfields)
            w.writeheader()
            w.writerows(all_q)

    s100 = [r for r in all_rows if r["subset"] == "all_100"]
    s100_ref = [r for r in s100 if (r["N"], r["P"], round(r["ate_target"] * 100)) == (250, 5, 125)]
    s100_abl = [r for r in s100 if (r["N"], r["P"], round(r["ate_target"] * 100)) != (250, 5, 125)]
    write_latex_tables(s100_ref, out_dir)

    md = [
        "# Corrected Benchmark Summary",
        "",
        f"Loaded {len(m_rows)} replicate row(s) from `{raw_dir.name}/`"
        + (f" (imported {imported} file(s) from ZIP archives)." if imported else "."),
        "",
        "## REF Benchmark (`N=250, P=5, ATE=1.25`, `seeds 41001..41100`, paired across methods)",
        "",
        "| Study | Design | Method | $r$/$N_{\\text{tot}}$ | ATE RMSE | ATE Cov95 | PEHE Mean | PEHE Med | CATE Cov95 | CATE Width |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in s100_ref:
        if r["r"] == 0:
            md.append(f"| {r['study']} | {r['dgp_label']} | {r['method_label']} | 0/{r['n_total']} | -- | -- | -- | -- | -- | -- |")
        else:
            cov_ate = fmt_metric(r["ate_cov95"], ".1f", 100.0)
            cov_cate = fmt_metric(r["cate_cov95"], ".1f", 100.0)
            md.append(
                f"| {r['study']} | {r['dgp_label']} | {r['method_label']} | {r['r']}/{r['n_total']} | "
                f"{fmt_metric(r['ate_rmse'], '.3f')} | {cov_ate}% | {fmt_metric(r['pehe_mean'], '.3f')} | "
                f"{fmt_metric(r['pehe_median'], '.3f')} | {cov_cate}% | {fmt_metric(r['cate_width95'], '.2f')} |"
            )

    if s100_abl:
        md.extend([
            "",
            "## Ablation Cells (`N`, `P`, `ATE` sweeps, `seeds 41001..41100`, paired across methods)",
            "",
            "| Factor | N | P | ATE | Study | Design | Method | $r$/$N_{\\text{tot}}$ | ATE RMSE | ATE Cov95 | PEHE Mean | PEHE Med | CATE Cov95 | CATE Width |",
            "|---|---:|---:|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|",
        ])
        for r in s100_abl:
            if r["r"] == 0:
                md.append(
                    f"| {r['factor_varied']} | {r['N']} | {r['P']} | {r['ate_target']:.2f} | "
                    f"{r['study']} | {r['dgp_label']} | {r['method_label']} | 0/{r['n_total']} | -- | -- | -- | -- | -- | -- |"
                )
            else:
                cov_ate = fmt_metric(r["ate_cov95"], ".1f", 100.0)
                cov_cate = fmt_metric(r["cate_cov95"], ".1f", 100.0)
                md.append(
                    f"| {r['factor_varied']} | {r['N']} | {r['P']} | {r['ate_target']:.2f} | "
                    f"{r['study']} | {r['dgp_label']} | {r['method_label']} | {r['r']}/{r['n_total']} | "
                    f"{fmt_metric(r['ate_rmse'], '.3f')} | {cov_ate}% | {fmt_metric(r['pehe_mean'], '.3f')} | "
                    f"{fmt_metric(r['pehe_median'], '.3f')} | {cov_cate}% | {fmt_metric(r['cate_width95'], '.2f')} |"
                )

    (out_dir / "SUMMARY.md").write_text("\n".join(md) + "\n")

    env_dir = out_dir.parent / "environment" if out_dir.name == "tables" else out_dir / "environment"
    prov_name = "summarize_provenance.json" if (env_dir / "provenance.json").exists() else "provenance.json"
    capture_environment(
        env_dir,
        rlib=os.environ.get("CBCF_R_LIBRARY") or None,
        script="reproducibility/simulations/scripts/summarize_results.py",
        cli_args=sys.argv[1:],
        extra={
            "n_metric_rows": len(m_rows),
            "n_quintile_rows": len(q_rows),
            "imported_zip_files": imported,
        },
        overwrite_r_files=False,
        provenance_filename=prov_name,
    )
    print(f"Wrote summaries for {len(m_rows)} row(s) to {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
