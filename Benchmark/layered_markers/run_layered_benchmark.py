#!/usr/bin/env python
"""Flat vs layered (hierarchical DE) markers for runCASSIA_batch.

Uses llmcelltypeBench datasets that have rubric cases, builds a three-level
hierarchy from their Cell Ontology labels, and annotates every fine cell type
under three conditions:

  flat          one-vs-rest markers (CASSIA default ranking)
  layered_anon  hierarchical markers, parents given neutral codes
  layered_named hierarchical markers, parents given their real names

Cluster IDs shown to CASSIA are neutral codes (c01, c02, ...). Scoring uses the
llmcelltypeBench rubric (expected_terms / min_score) two ways: "lenient" (the
benchmark rule: general + detailed + mixed text) and "strict" (general type and
the first detailed call only).

Example:
  python run_layered_benchmark.py --datasets pbmc_hao_citeseq kidney_kpmp --reps 3
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BENCH = ROOT / "Benchmark" / "llmcelltypeBench"
sys.path.insert(0, str(ROOT / "CASSIA_python"))
sys.path.insert(0, str(ROOT / "Test" / "shared" / "python"))
sys.path.insert(0, str(ROOT / "Benchmark" / "core_run_cassia_batch" / "scripts"))

from score_core_batch_results import parse_expected_terms, score_text  # noqa: E402

NOISE_RE = re.compile(r"^(RPL|RPS|MRPL|MRPS|MT-|RNA5|RNU|RP11-|RP4-)", re.IGNORECASE)
NOISE_SET = {"MALAT1", "XIST", "NEAT1", "FTL", "FTH1"}

# fine Cell Ontology label -> (level 1, level 2)
HIERARCHIES = {
    "pbmc_hao_citeseq": {
        "tissue": "blood",
        "map": {
            "naive thymus-derived CD4-positive, alpha-beta T cell": ("T cell", "CD4 T cell"),
            "central memory CD4-positive, alpha-beta T cell": ("T cell", "CD4 T cell"),
            "effector memory CD4-positive, alpha-beta T cell": ("T cell", "CD4 T cell"),
            "CD4-positive, alpha-beta cytotoxic T cell": ("T cell", "CD4 T cell"),
            "naive regulatory T cell": ("T cell", "Regulatory T cell"),
            "memory regulatory T cell": ("T cell", "Regulatory T cell"),
            "naive thymus-derived CD8-positive, alpha-beta T cell": ("T cell", "CD8 T cell"),
            "central memory CD8-positive, alpha-beta T cell": ("T cell", "CD8 T cell"),
            "effector memory CD8-positive, alpha-beta T cell": ("T cell", "CD8 T cell"),
            "gamma-delta T cell": ("T cell", "Unconventional T cell"),
            "mucosal invariant T cell": ("T cell", "Unconventional T cell"),
            "natural killer cell": ("Innate lymphocyte", "NK cell"),
            "CD16-negative, CD56-bright natural killer cell, human": ("Innate lymphocyte", "NK cell"),
            "innate lymphoid cell": ("Innate lymphocyte", "Innate lymphoid cell"),
            "B cell": ("B lineage", "B cell"),
            "naive B cell": ("B lineage", "B cell"),
            "memory B cell": ("B lineage", "B cell"),
            "plasmablast": ("B lineage", "Antibody-secreting cell"),
            "CD14-positive monocyte": ("Myeloid", "Monocyte"),
            "CD14-low, CD16-positive monocyte": ("Myeloid", "Monocyte"),
            "conventional dendritic cell": ("Myeloid", "Dendritic cell"),
            "plasmacytoid dendritic cell": ("Myeloid", "Dendritic cell"),
            "platelet": ("Megakaryocyte lineage", "Platelet"),
            "hematopoietic stem cell": ("Progenitor", "Hematopoietic progenitor"),
        },
    },
    "kidney_kpmp": {
        "tissue": "kidney",
        "map": {
            "epithelial cell of proximal tubule": ("Epithelial", "Renal tubule"),
            "kidney loop of Henle thick ascending limb epithelial cell": ("Epithelial", "Renal tubule"),
            "kidney loop of Henle thin ascending limb epithelial cell": ("Epithelial", "Renal tubule"),
            "kidney loop of Henle thin descending limb epithelial cell": ("Epithelial", "Renal tubule"),
            "kidney distal convoluted tubule epithelial cell": ("Epithelial", "Renal tubule"),
            "kidney connecting tubule epithelial cell": ("Epithelial", "Renal tubule"),
            "kidney collecting duct principal cell": ("Epithelial", "Renal tubule"),
            "kidney collecting duct intercalated cell": ("Epithelial", "Renal tubule"),
            "podocyte": ("Epithelial", "Glomerular epithelium"),
            "parietal epithelial cell": ("Epithelial", "Glomerular epithelium"),
            "endothelial cell": ("Endothelial", "Endothelial cell"),
            "kidney interstitial cell": ("Stromal", "Interstitial cell"),
            "T cell": ("Immune", "Lymphoid"),
            "cytotoxic T cell": ("Immune", "Lymphoid"),
            "mature NK T cell": ("Immune", "Lymphoid"),
            "natural killer cell": ("Immune", "Lymphoid"),
            "B cell": ("Immune", "Lymphoid"),
            "mononuclear phagocyte": ("Immune", "Myeloid"),
            "kidney interstitial alternatively activated macrophage": ("Immune", "Myeloid"),
            "monocyte": ("Immune", "Myeloid"),
            "conventional dendritic cell": ("Immune", "Myeloid"),
        },
    },
}


_WELLS_MAP = {
    "naive thymus-derived CD4-positive, alpha-beta T cell": ("T cell", "CD4 T cell"),
    "central memory CD4-positive, alpha-beta T cell": ("T cell", "CD4 T cell"),
    "effector memory CD4-positive, alpha-beta T cell": ("T cell", "CD4 T cell"),
    "effector memory CD4-positive, alpha-beta T cell, terminally differentiated": ("T cell", "CD4 T cell"),
    "CD4-positive, alpha-beta memory T cell": ("T cell", "CD4 T cell"),
    "CD4-positive, CD25-positive, alpha-beta regulatory T cell": ("T cell", "CD4 T cell"),
    "naive thymus-derived CD8-positive, alpha-beta T cell": ("T cell", "CD8 T cell"),
    "central memory CD8-positive, alpha-beta T cell": ("T cell", "CD8 T cell"),
    "effector memory CD8-positive, alpha-beta T cell": ("T cell", "CD8 T cell"),
    "effector memory CD8-positive, alpha-beta T cell, terminally differentiated": ("T cell", "CD8 T cell"),
    "CD8-positive, alpha-beta memory T cell": ("T cell", "CD8 T cell"),
    "gamma-delta T cell": ("T cell", "Unconventional T cell"),
    "mucosal invariant T cell": ("T cell", "Unconventional T cell"),
    "CD16-negative, CD56-bright natural killer cell, human": ("Innate lymphocyte", "NK cell"),
    "CD16-positive, CD56-dim natural killer cell, human": ("Innate lymphocyte", "NK cell"),
    "immature innate lymphoid cell": ("Innate lymphocyte", "Innate lymphoid cell"),
    "group 1 innate lymphoid cell": ("Innate lymphocyte", "Innate lymphoid cell"),
    "group 3 innate lymphoid cell": ("Innate lymphocyte", "Innate lymphoid cell"),
    "B cell": ("B lineage", "B cell"),
    "naive B cell": ("B lineage", "B cell"),
    "memory B cell": ("B lineage", "B cell"),
    "germinal center B cell": ("B lineage", "B cell"),
    "plasmablast": ("B lineage", "Antibody-secreting cell"),
    "plasma cell": ("B lineage", "Antibody-secreting cell"),
    "macrophage": ("Myeloid", "Macrophage"),
    "conventional dendritic cell": ("Myeloid", "Dendritic cell"),
    "plasmacytoid dendritic cell": ("Myeloid", "Dendritic cell"),
    "mast cell": ("Myeloid", "Mast cell"),
    "progenitor cell": ("Progenitor", "Hematopoietic progenitor"),
}

HIERARCHIES.update({
    "wells_bone_marrow": {"tissue": "bone marrow", "map": _WELLS_MAP},
    "wells_lymph_node": {"tissue": "lymph node", "map": _WELLS_MAP},
    "wells_spleen": {"tissue": "spleen", "map": _WELLS_MAP},
    "wells_lung": {"tissue": "lung", "map": _WELLS_MAP},
    "lung_hlca": {
        "tissue": "lung",
        "map": {
            "pulmonary alveolar type 1 cell": ("Epithelial", "Alveolar epithelium"),
            "pulmonary alveolar type 2 cell": ("Epithelial", "Alveolar epithelium"),
            "club cell": ("Epithelial", "Airway epithelium"),
            "multiciliated columnar cell of tracheobronchial tree": ("Epithelial", "Airway epithelium"),
            "nasal mucosa goblet cell": ("Epithelial", "Airway epithelium"),
            "respiratory basal cell": ("Epithelial", "Airway epithelium"),
            "respiratory tract hillock cell": ("Epithelial", "Airway epithelium"),
            "capillary endothelial cell": ("Endothelial", "Endothelial cell"),
            "alveolar adventitial fibroblast": ("Stromal", "Fibroblast"),
            "lung pericyte": ("Stromal", "Mural cell"),
            "tracheobronchial smooth muscle cell": ("Stromal", "Mural cell"),
        },
    },
    "intestine_ts_2022": {
        "tissue": "small intestine",
        "map": {
            "BEST4+ enterocyte": ("Epithelial", "Absorptive epithelium"),
            "enterocyte of epithelium proper of duodenum": ("Epithelial", "Absorptive epithelium"),
            "enterocyte of epithelium proper of ileum": ("Epithelial", "Absorptive epithelium"),
            "enteroendocrine cell of small intestine": ("Epithelial", "Secretory epithelium"),
            "intestinal tuft cell": ("Epithelial", "Secretory epithelium"),
            "paneth cell of epithelium of small intestine": ("Epithelial", "Secretory epithelium"),
            "small intestine goblet cell": ("Epithelial", "Secretory epithelium"),
            "intestinal crypt stem cell of small intestine": ("Epithelial", "Intestinal stem cell"),
            "enteroglial cell": ("Glial", "Enteric glia"),
        },
    },
})


def is_noise(g: str) -> bool:
    return bool(NOISE_RE.match(g)) or g.upper() in NOISE_SET


def prepare(dataset: str, max_cells: int, seed: int):
    import scanpy as sc

    try:  # same accelerator as llmcelltypeBench; verified identical wilcoxon output
        import autozyme
        autozyme.activate("scanpy")
    except Exception:
        pass

    spec = HIERARCHIES[dataset]
    adata = sc.read_h5ad(BENCH / "data" / "raw" / f"{dataset}.h5ad")
    adata.var_names = adata.var["feature_name"].astype(str).values
    adata.var_names_make_unique()
    adata.obs["cell_type"] = adata.obs["cell_type"].astype(str)
    missing = set(adata.obs["cell_type"]) - set(spec["map"])
    if missing:
        raise ValueError(f"{dataset}: no hierarchy entry for {sorted(missing)}")

    rng = np.random.default_rng(seed)
    keep = []
    for _, idx in adata.obs.groupby("cell_type").indices.items():
        keep.extend(rng.choice(idx, size=min(len(idx), max_cells), replace=False))
    adata = adata[np.sort(keep)].copy()
    adata = adata[:, [not is_noise(g) for g in adata.var_names]].copy()
    sc.pp.filter_genes(adata, min_cells=max(10, int(0.005 * adata.n_obs)))
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    fine = sorted(adata.obs["cell_type"].unique())
    code = {ct: f"c{i + 1:02d}" for i, ct in enumerate(fine)}
    l1_names = sorted({spec["map"][ct][0] for ct in fine})
    l2_names = sorted({spec["map"][ct][1] for ct in fine})
    l1_code = {n: f"grp{i + 1}" for i, n in enumerate(l1_names)}
    l2_code = {n: f"node{chr(ord('a') + i)}" for i, n in enumerate(l2_names)}
    adata.obs["fine"] = adata.obs["cell_type"].map(code).astype("category")
    adata.obs["l1"] = adata.obs["cell_type"].map(lambda c: l1_code[spec["map"][c][0]]).astype("category")
    adata.obs["l2"] = adata.obs["cell_type"].map(lambda c: l2_code[spec["map"][c][1]]).astype("category")
    l2_real = {v: k for k, v in l2_code.items()}
    return adata, code, l2_real, spec["tissue"]


def build_markers(adata, n_genes: int, l2_real: dict):
    import scanpy as sc
    import CASSIA

    t0 = time.time()
    sc.tl.rank_genes_groups(adata, "fine", method="wilcoxon", pts=True)
    flat = sc.get.rank_genes_groups_df(adata, group=None)
    print(f"  flat DE: {time.time() - t0:.0f}s", flush=True)

    t0 = time.time()
    hier = CASSIA.compute_hierarchical_marker_sets(
        adata, level_cols=["l1", "l2", "fine"], n_genes=n_genes, method="wilcoxon",
    )
    print(f"  hierarchical DE: {time.time() - t0:.0f}s", flush=True)
    leaf_anon = hier["by_level"][2].copy()
    leaf_named = leaf_anon.copy()
    leaf_named["parent"] = leaf_named["parent"].map(lambda p: l2_real.get(str(p), p))
    return flat, leaf_anon, leaf_named, hier


# condition -> (marker table key, marker_layers)
CONDITIONS = {
    "flat": ("flat", None),
    "layered_anon": ("anon", None),
    "layered_named": ("named", None),
    "named_global_first": ("named", ["global_relabel", "local", "target_vs_background"]),
    "named_no_lineage": ("named", ["global_relabel", "local"]),
    "anon_global_first": ("anon", ["global_relabel", "local", "target_vs_background"]),
}


def run_condition(marker, out_json: Path, tissue: str, cfg: dict, n_genes: int, workers: int,
                  marker_layers=None):
    import CASSIA

    CASSIA.runCASSIA_batch(
        marker=marker,
        output_name=str(out_json),
        n_genes=n_genes,
        model=cfg["model"],
        provider=cfg["provider"],
        temperature=cfg["temperature"],
        tissue=tissue,
        species="human",
        max_workers=workers,
        validate_api_key_before_start=False,
        verbose=False,
        marker_layers=marker_layers,
    )
    return pd.read_csv(out_json.with_name(out_json.stem + "_summary.csv"))


def score(summary: pd.DataFrame, cases: pd.DataFrame, code: dict, run_codes=None) -> pd.DataFrame:
    by_code = summary.set_index(summary["Cluster ID"].astype(str))
    rows = []
    for case in cases.itertuples():
        ct = case.case_id.split("__", 1)[1]
        # llmcelltypeBench truncates case_id slugs (60 chars), so match by prefix.
        slugs = {k: re.sub(r"[^A-Za-z0-9]+", "_", k).strip("_") for k in code}
        match = [k for k, sl in slugs.items() if sl == ct] or [k for k, sl in slugs.items() if sl.startswith(ct)]
        if not match or pd.isna(case.expected_terms):
            continue
        cid = code[match[0]]
        if run_codes is not None and cid not in run_codes:
            continue
        terms = parse_expected_terms(case.expected_terms)
        if cid not in by_code.index:
            rows.append({"case_id": case.case_id, "cluster": cid, "lenient": False, "strict": False})
            continue
        r = by_code.loc[cid]
        general = str(r["Predicted General Cell Type"])
        detailed = str(r["Predicted Detailed Cell Type"])
        mixed = str(r.get("Possible Mixed Cell Types", ""))
        lenient_hits, _, _ = score_text(" | ".join([general, detailed, mixed]), terms)
        strict_hits, _, _ = score_text(" | ".join([general, detailed.split(",")[0]]), terms)
        rows.append({
            "case_id": case.case_id, "cluster": cid, "difficulty": case.difficulty,
            "expected": case.expected_cell_type, "general": general, "top_detailed": detailed.split(",")[0],
            "lenient": lenient_hits >= int(case.min_score), "strict": strict_hits >= int(case.min_score),
        })
    return pd.DataFrame(rows)


def rescore(out: Path) -> pd.DataFrame:
    """Re-score saved *_summary.csv files (no API calls)."""
    rows = []
    for ds_dir in sorted(p for p in out.iterdir() if p.is_dir()):
        code = pd.read_csv(ds_dir / "cluster_codes.csv", index_col=0)["code"].to_dict()
        cases = pd.read_csv(BENCH / "cases" / f"{ds_dir.name}.csv")
        for f in sorted(ds_dir.glob("*_rep*_summary.csv")):
            m = re.match(r"(.+)_rep(\d+)_summary", f.stem)
            rows.append(score(pd.read_csv(f), cases, code).assign(dataset=ds_dir.name, condition=m.group(1), rep=int(m.group(2))))
    scores = pd.concat(rows)
    scores.to_csv(out / "scores_long.csv", index=False)
    summary = (scores.groupby(["dataset", "condition"])[["lenient", "strict"]].mean()
               .mul(100).round(1).reset_index())
    summary.to_csv(out / "summary.csv", index=False)
    return scores


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=["pbmc_hao_citeseq", "kidney_kpmp"])
    ap.add_argument("--conditions", nargs="+", default=["flat", "layered_anon", "layered_named"])
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--n-genes", type=int, default=50)
    ap.add_argument("--max-cells", type=int, default=500)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--limit", type=int, default=None, help="only first N fine types (smoke test)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--rescore", action="store_true", help="only re-score an existing --out directory")
    args = ap.parse_args()
    if args.rescore:
        scores = rescore(Path(args.out))
        print(pd.read_csv(Path(args.out) / "summary.csv").to_string(index=False))
        return 0

    from test_utils import load_config, setup_api_keys

    if not setup_api_keys():
        raise SystemExit("No API keys in Test/config/api_keys.env")
    llm = load_config()["llm"]
    cfg = {"model": llm["model"], "provider": llm["provider"], "temperature": llm.get("temperature", 0.3)}

    out = Path(args.out) if args.out else HERE / "results" / time.strftime("run_%Y%m%d_%H%M%S")
    out.mkdir(parents=True, exist_ok=True)
    (out / "config.json").write_text(json.dumps({**vars(args), **cfg}, indent=2))

    all_scores = []
    for ds in args.datasets:
        print(f"\n=== {ds} ===", flush=True)
        adata, code, l2_real, tissue = prepare(ds, args.max_cells, seed=0)
        cases = pd.read_csv(BENCH / "cases" / f"{ds}.csv")
        flat, leaf_anon, leaf_named, hier = build_markers(adata, args.n_genes, l2_real)
        ds_dir = out / ds
        ds_dir.mkdir(exist_ok=True)
        pd.Series(code).rename("code").to_csv(ds_dir / "cluster_codes.csv")
        leaf_named.to_csv(ds_dir / "leaf_layered_markers.csv", index=False)
        flat.to_csv(ds_dir / "flat_markers_long.csv", index=False)
        (ds_dir / "hierarchy_skipped.json").write_text(json.dumps(hier["metadata"]["skipped"], indent=2))

        inputs = {"flat": flat, "anon": leaf_anon, "named": leaf_named}
        if args.limit:
            keep = sorted(code.values())[: args.limit]
            inputs = {
                "flat": flat[flat["group"].astype(str).isin(keep)],
                "anon": leaf_anon[leaf_anon["cluster"].isin(keep)],
                "named": leaf_named[leaf_named["cluster"].isin(keep)],
            }
        for rep in range(1, args.reps + 1):
            for cond in args.conditions:
                t0 = time.time()
                key, layers = CONDITIONS[cond]
                summary = run_condition(inputs[key], ds_dir / f"{cond}_rep{rep}.json", tissue, cfg,
                                        args.n_genes, args.workers, marker_layers=layers)
                sc_df = score(summary, cases, code, run_codes=set(keep) if args.limit else None).assign(dataset=ds, condition=cond, rep=rep)
                all_scores.append(sc_df)
                pd.concat(all_scores).to_csv(out / "scores_long.csv", index=False)
                print(f"  rep{rep} {cond:14s} lenient {sc_df['lenient'].mean():.0%}  strict "
                      f"{sc_df['strict'].mean():.0%}  (n={len(sc_df)}, {time.time() - t0:.0f}s)", flush=True)

    scores = pd.concat(all_scores)
    summary = (scores.groupby(["dataset", "condition"])[["lenient", "strict"]].mean()
               .mul(100).round(1).reset_index())
    summary.to_csv(out / "summary.csv", index=False)
    print("\n" + summary.to_string(index=False))
    print(f"\nResults in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
