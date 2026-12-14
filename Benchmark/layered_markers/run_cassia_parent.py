#!/usr/bin/env python
"""Realistic parent names: let CASSIA annotate the parent groups first.

For each dataset already prepared by run_cli_benchmark.py, this
  1. runs one-vs-rest DE on the level-2 parent groups (same cells, seed 0),
  2. annotates those parents with the CASSIA CLI (one run per dataset),
  3. writes cassia_markers.csv (parent column = CASSIA's first detailed call)
     and cassiagen_markers.csv (parent column = CASSIA's general type)
     instead of the ground-truth name.

Then run run_cli_benchmark.py with --conditions layered_cassia layered_cassia_general on the same
--out directory.

Example:
  python run_cassia_parent.py --out results/cli_devin_v1 --datasets pbmc_hao_citeseq kidney_kpmp
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_layered_benchmark as lb  # noqa: E402
import run_cli_benchmark as cb  # noqa: E402


def parent_markers(ds: str, ds_dir: Path, max_cells: int):
    import scanpy as sc

    f = ds_dir / "parent_markers.csv"
    if f.exists():
        return
    adata, _, l2_real, _ = lb.prepare(ds, max_cells, seed=0)
    sc.tl.rank_genes_groups(adata, "l2", method="wilcoxon", pts=True)
    sc.get.rank_genes_groups_df(adata, group=None).to_csv(f, index=False)
    pd.Series(l2_real).rename("true_name").to_csv(ds_dir / "parent_true_names.csv")


def annotate_parents(ds: str, ds_dir: Path, args):
    run_dir = ds_dir / "parent_annotation"
    cmd = [
        sys.executable, "-m", "CASSIA.cli", "annotate",
        "-i", str(ds_dir / "parent_markers.csv"),
        "--backend", args.backend,
        "--tissue", (ds_dir / "tissue.txt").read_text().strip(), "--species", "human",
        "--n-genes", "50", "--out", str(run_dir),
        "--keep-going", "--resume", "--timeout", "600",
    ]
    with (ds_dir / "parent_annotation.log").open("w", encoding="utf-8") as log:
        rc = subprocess.run(
            cmd, cwd=str(lb.ROOT / "CASSIA_python"), stdout=log, stderr=subprocess.STDOUT,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        ).returncode
    return ds, rc, run_dir


def write_cassia_table(ds_dir: Path, run_dir: Path) -> pd.DataFrame:
    summ = pd.read_csv(run_dir / "summary.csv")
    summ["Cluster ID"] = summ["Cluster ID"].astype(str)
    call = {r["Cluster ID"]: str(r["Predicted Detailed Cell Type"]).split(",")[0].strip()
            for _, r in summ.iterrows()}
    general = dict(zip(summ["Cluster ID"], summ["Predicted General Cell Type"].astype(str)))
    true = pd.read_csv(ds_dir / "parent_true_names.csv", index_col=0)["true_name"].to_dict()
    leaf = pd.read_csv(ds_dir / "anon_markers.csv")
    leaf["parent"] = leaf["parent"].map(lambda p: call.get(str(p), p))
    leaf.to_csv(ds_dir / "cassia_markers.csv", index=False)
    # same table with CASSIA's general-type call as the parent name
    leaf_general = pd.read_csv(ds_dir / "anon_markers.csv")
    leaf_general["parent"] = leaf_general["parent"].map(lambda p: general.get(str(p), p))
    leaf_general.to_csv(ds_dir / "cassiagen_markers.csv", index=False)
    names = pd.DataFrame({"code": list(true), "true_name": list(true.values()),
                          "cassia_general": [general.get(c) for c in true],
                          "cassia_parent": [call.get(c) for c in true]})
    names.to_csv(ds_dir / "parent_names.csv", index=False)
    return names


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--backend", default="devin-cli")
    ap.add_argument("--max-cells", type=int, default=500)
    args = ap.parse_args()
    out = Path(args.out).resolve()

    for ds in args.datasets:
        print(f"[parent DE] {ds}", flush=True)
        parent_markers(ds, out / ds, args.max_cells)

    cb._no_console()
    with ThreadPoolExecutor(max_workers=len(args.datasets)) as pool:
        for ds, rc, run_dir in pool.map(lambda d: annotate_parents(d, out / d, args), args.datasets):
            print(f"[parent annotate] {ds} rc={rc}", flush=True)
            names = write_cassia_table(out / ds, run_dir)
            print(names.to_string(index=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
