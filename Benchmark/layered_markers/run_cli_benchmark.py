#!/usr/bin/env python
"""Flat vs layered markers through the CASSIA CLI (agent backends, e.g. devin-cli).

Same datasets, hierarchy, DE and rubric as run_layered_benchmark.py, but each
(dataset, condition, rep) is one `python -m CASSIA.cli annotate` run. Runs go
in parallel as hidden child processes (CREATE_NO_WINDOW via the shared
process_policy); clusters inside one run are sequential, as the CLI does them.

Example:
  python run_cli_benchmark.py --backend devin-cli --reps 3 --parallel 8
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_layered_benchmark as lb  # noqa: E402

POLICY_DIR = Path.home() / ".local" / "share" / "agent-headless"

# condition -> (marker file key, --marker-layers)
CONDITIONS = {
    "flat": ("flat", None),
    "layered_anon": ("anon", None),
    "layered_named": ("named", None),
    "named_global_first": ("named", ["global_relabel", "local", "target_vs_background"]),
    "named_no_lineage": ("named", ["global_relabel", "local"]),
    "layered_cassia": ("cassia", None),  # parent names from CASSIA (run_cassia_parent.py)
    "layered_cassia_general": ("cassiagen", None),  # CASSIA general-type parent names
}


def _no_console():
    """Follow the user's rule: background children never open a console."""
    os.environ["AGENT_BACKGROUND_NO_CONSOLE"] = "1"
    try:
        sys.path.insert(0, str(POLICY_DIR))
        import process_policy

        process_policy.install()
    except Exception as exc:  # still pass CREATE_NO_WINDOW explicitly below
        print(f"[warn] process_policy not installed: {exc}", flush=True)


def write_inputs(out: Path, datasets, n_genes: int, max_cells: int):
    meta = {}
    for ds in datasets:
        ds_dir = out / ds
        ds_dir.mkdir(parents=True, exist_ok=True)
        if not (ds_dir / "named_markers.csv").exists():
            print(f"[prep] {ds}", flush=True)
            adata, code, l2_real, tissue = lb.prepare(ds, max_cells, seed=0)
            flat, anon, named, hier = lb.build_markers(adata, n_genes, l2_real)
            flat.to_csv(ds_dir / "flat_markers.csv", index=False)
            anon.to_csv(ds_dir / "anon_markers.csv", index=False)
            named.to_csv(ds_dir / "named_markers.csv", index=False)
            pd.Series(code).rename("code").to_csv(ds_dir / "cluster_codes.csv")
            (ds_dir / "tissue.txt").write_text(tissue)
        meta[ds] = (ds_dir / "tissue.txt").read_text().strip()
    return meta


def run_one(job, args, out: Path):
    ds, tissue, cond, rep = job
    key, layers = CONDITIONS[cond]
    run_dir = out / ds / f"{cond}_rep{rep}"
    cmd = [
        sys.executable, "-m", "CASSIA.cli", "annotate",
        "-i", str(out / ds / f"{key}_markers.csv"),
        "--backend", args.backend,
        "--tissue", tissue, "--species", "human",
        "--n-genes", str(args.n_genes),
        "--out", str(run_dir),
        "--keep-going", "--resume",
        "--timeout", str(args.timeout),
    ]
    if args.model:
        cmd += ["--model", args.model]
    if layers:
        cmd += ["--marker-layers", *layers]
    t0 = time.time()
    log = (out / ds / f"{cond}_rep{rep}.log").open("w", encoding="utf-8")
    proc = subprocess.run(
        cmd, cwd=str(lb.ROOT / "CASSIA_python"), stdout=log, stderr=subprocess.STDOUT,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
    )
    log.close()
    return job, proc.returncode, time.time() - t0, run_dir


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--backend", default="devin-cli")
    ap.add_argument("--model", default=None)
    ap.add_argument("--datasets", nargs="+", default=["pbmc_hao_citeseq", "kidney_kpmp"])
    ap.add_argument("--conditions", nargs="+", default=list(CONDITIONS))
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--n-genes", type=int, default=50)
    ap.add_argument("--max-cells", type=int, default=500)
    ap.add_argument("--parallel", type=int, default=8)
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--out", default=None)
    ap.add_argument("--score-only", action="store_true")
    args = ap.parse_args()

    out = (Path(args.out) if args.out else HERE / "results" / time.strftime(f"cli_{args.backend}_%Y%m%d_%H%M%S")).resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out / "config.json").write_text(json.dumps(vars(args), indent=2))
    tissues = write_inputs(out, args.datasets, args.n_genes, args.max_cells)

    if not args.score_only:
        _no_console()
        jobs = [(ds, tissues[ds], cond, rep) for rep in range(1, args.reps + 1)
                for ds in args.datasets for cond in args.conditions]
        print(f"[run] {len(jobs)} CLI runs, {args.parallel} at a time", flush=True)
        with ThreadPoolExecutor(max_workers=args.parallel) as pool:
            futures = [pool.submit(run_one, job, args, out) for job in jobs]
            for fut in as_completed(futures):
                (ds, _, cond, rep), rc, secs, run_dir = fut.result()
                n = len(pd.read_csv(run_dir / "summary.csv")) if (run_dir / "summary.csv").exists() else 0
                print(f"  {ds:17s} {cond:19s} rep{rep}  rc={rc}  clusters={n}  {secs / 60:.1f} min", flush=True)

    rows = []
    for ds in args.datasets:
        code = pd.read_csv(out / ds / "cluster_codes.csv", index_col=0)["code"].to_dict()
        cases = pd.read_csv(lb.BENCH / "cases" / f"{ds}.csv")
        for cond in args.conditions:
            for rep in range(1, args.reps + 1):
                f = out / ds / f"{cond}_rep{rep}" / "summary.csv"
                if f.exists():
                    rows.append(lb.score(pd.read_csv(f), cases, code).assign(dataset=ds, condition=cond, rep=rep))
    scores = pd.concat(rows)
    scores.to_csv(out / "scores_long.csv", index=False)
    summary = (scores.groupby(["dataset", "condition"])[["lenient", "strict"]].mean()
               .mul(100).round(1).reset_index())
    summary["runs"] = scores.groupby(["dataset", "condition"])["rep"].nunique().values
    summary.to_csv(out / "summary.csv", index=False)
    print("\n" + summary.to_string(index=False))
    print(f"\nResults in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
