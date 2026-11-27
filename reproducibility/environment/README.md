# Environment & Commit Provenance

This directory holds compact, plain-text software environment and Git commit provenance records for the `countbcf` reproduction workflows:

- `sessionInfo.txt`: Output of R `sessionInfo()` with `countbcf` loaded.
- `package_versions.csv`: Exact `Package,Version` snapshot for `countbcf` and the synthetic/applied study dependency closure.
- `provenance.json`: Machine-readable record of UTC timestamp, Git commit hash (`HEAD`), release tag(s), repository dirty status, R/Python/`countbcf` versions, and OS/CPU metadata.

## Regenerating this snapshot

From the repository root (after installing `countbcf` or pointing `--rlib` to an isolated library):

```bash
python3 reproducibility/simulations/scripts/record_environment.py
# Or with an isolated library:
python3 reproducibility/simulations/scripts/record_environment.py --rlib /path/to/rlib
```

Every run of `reproducibility/simulations/scripts/run_benchmark.py` also automatically writes an identical trio of compact provenance files to `<out-dir>/environment/`, and `Applied_Study/code/run_all.sh` records `sessionInfo.txt`, `package_versions.csv`, `loaded_package.txt`, and source/data manifests under `<CBCF_OUTDIR>/logs/`.
