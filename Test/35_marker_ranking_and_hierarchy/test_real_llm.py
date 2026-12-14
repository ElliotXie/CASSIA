"""
CASSIA Test 35 (live LLM): new ranking methods and layered hierarchical markers.

Uses PBMC3k (8 known cell types) with labels replaced by anonymous codes so the
LLM only sees marker evidence. Runs four annotation passes:

  A. flat one-vs-rest markers, ranking_method="avg_log2FC" (baseline)
  B. flat markers, ranking_method="logfc_pval"
  C. flat markers, ranking_method="p_val_adj", marker_filters=False (issue #6)
  D. three-level hierarchy (major > type > subtype) layered markers

Needs an API key in Test/config/api_keys.env. Usage:
    python test_real_llm.py
"""

import json
import sys
import time
import warnings
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")
HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "shared" / "python"))
from test_utils import setup_cassia_imports, load_config, setup_api_keys  # noqa: E402

setup_cassia_imports()
import scanpy as sc  # noqa: E402
import CASSIA  # noqa: E402

TRUTH = {
    "CD4 T cells": ("Lymphoid", "T", "CD4 T cell"),
    "CD8 T cells": ("Lymphoid", "T", "CD8 T cell"),
    "NK cells": ("Lymphoid", "NK", "NK cell"),
    "B cells": ("Lymphoid", "B", "B cell"),
    "CD14+ Monocytes": ("Myeloid", "Mono", "CD14 monocyte"),
    "FCGR3A+ Monocytes": ("Myeloid", "Mono", "CD16 monocyte"),
    "Dendritic cells": ("Myeloid", "DC", "dendritic cell"),
    "Megakaryocytes": ("Mega", "Mega", "megakaryocyte/platelet"),
}

# Keyword checks for a loose correctness call on the detailed prediction.
EXPECT = {
    "CD4 T cell": [["cd4"], ["helper"], ["naive t"], ["memory t"], ["central memory"]],
    "CD8 T cell": [["cd8"], ["cytotoxic t"]],
    "NK cell": [["nk"], ["natural killer"]],
    "B cell": [["b cell"], ["b-cell"], ["b lymph"]],
    "CD14 monocyte": [["cd14"], ["classical mono"]],
    "CD16 monocyte": [["cd16"], ["fcgr3a"], ["non-classical"], ["nonclassical"]],
    "dendritic cell": [["dendritic"], ["dc"]],
    "megakaryocyte/platelet": [["megakaryocyte"], ["platelet"]],
}


def anonymize(adata):
    major_codes, type_codes, sub_codes = {}, {}, {}
    rows = []
    for lab in adata.obs["louvain"].astype(str):
        mj, ty, _ = TRUTH[lab]
        major_codes.setdefault(mj, f"grp{len(major_codes) + 1}")
        type_codes.setdefault(ty, f"node{chr(ord('a') + len(type_codes))}")
        sub_codes.setdefault(lab, f"S{len(sub_codes) + 1}")
        rows.append((major_codes[mj], type_codes[ty], sub_codes[lab]))
    adata.obs["major"] = pd.Categorical([r[0] for r in rows])
    adata.obs["type"] = pd.Categorical([r[1] for r in rows])
    adata.obs["subtype"] = pd.Categorical([r[2] for r in rows])
    return {code: TRUTH[lab][2] for lab, code in sub_codes.items()}


def is_correct(truth, general, detailed):
    # Judge only the top detailed call, not the listed alternatives.
    top = str(detailed).split(",")[0]
    text = f"{general} {top}".lower()
    if truth == "CD4 T cell" and "cd8" in text and "cd4" not in text:
        return False
    if truth == "CD14 monocyte" and ("non-classical" in text or "nonclassical" in text
                                     or ("cd16" in text and "cd14" not in text)):
        return False
    return any(all(k in text for k in kws) for kws in EXPECT[truth])


PROMPT_INFO = {}


def _install_prompt_spy():
    """Record the additional_info each runCASSIA call receives (the conversations
    JSON stores replies only, not prompts)."""
    import CASSIA.engine.tools_function as tf
    real = tf.runCASSIA

    def spy(*args, **kwargs):
        PROMPT_INFO.setdefault(PROMPT_INFO.get("_pass"), []).append(kwargs.get("additional_info") or "")
        return real(*args, **kwargs)

    tf.runCASSIA = spy


def run_pass(name, marker, out_dir, cfg, **kwargs):
    out = out_dir / f"{name}.json"
    t0 = time.time()
    PROMPT_INFO["_pass"] = name
    CASSIA.runCASSIA_batch(
        marker=marker,
        output_name=str(out),
        n_genes=30,
        model=cfg["llm"]["model"],
        provider=cfg["llm"]["provider"],
        temperature=cfg["llm"].get("temperature", 0.3),
        tissue="peripheral blood (PBMC)",
        species="human",
        max_workers=4,
        validate_api_key_before_start=False,
        verbose=False,
        **kwargs,
    )
    summary = pd.read_csv(out_dir / f"{name}_summary.csv")
    with open(out_dir / f"{name}_conversations.json", encoding="utf-8") as fh:
        convs = json.load(fh)
    print(f"  {name}: {len(summary)} clusters in {time.time() - t0:.0f}s")
    return summary, convs


def main():
    cfg = load_config()
    if not setup_api_keys():
        raise SystemExit("No API keys found in Test/config/api_keys.env")

    _install_prompt_spy()
    out_dir = HERE / "results" / time.strftime("real_llm_%Y%m%d_%H%M%S")
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(HERE.parent / "data" / "pbmc3k_processed.h5ad")
    truth = anonymize(adata)
    print("Anonymized subtypes:", truth)

    # Flat one-vs-rest markers on the leaf codes.
    sc.tl.rank_genes_groups(adata, "subtype", method="wilcoxon", use_raw=True, pts=True)
    flat = sc.get.rank_genes_groups_df(adata, group=None)

    # Three-level hierarchy.
    hier = CASSIA.compute_hierarchical_marker_sets(
        adata, level_cols=["major", "type", "subtype"], n_genes=30,
        method="wilcoxon", use_raw=True, output_dir=str(out_dir / "hier"),
    )
    leaf = hier["by_level"][2].copy()
    print("Hierarchy skipped:", hier["metadata"].get("skipped"))
    leaf.to_csv(out_dir / "leaf_layered_markers.csv", index=False)

    passes = {
        "A_flat_avg_log2FC": (flat, {"ranking_method": "avg_log2FC"}),
        "B_flat_logfc_pval": (flat, {"ranking_method": "logfc_pval"}),
        "C_flat_pval_nofilter": (flat, {"ranking_method": "p_val_adj", "marker_filters": False}),
        "D_layered_hierarchy": (leaf, {}),
    }
    results = {}
    for name, (marker, kw) in passes.items():
        results[name] = run_pass(name, marker, out_dir, cfg, **kw)

    # Score.
    rows = []
    for name, (summary, _) in results.items():
        for _, r in summary.iterrows():
            code = str(r["Cluster ID"])
            t = truth.get(code, "?")
            ok = is_correct(t, r["Predicted General Cell Type"], r["Predicted Detailed Cell Type"]) if t != "?" else False
            rows.append({"pass": name, "cluster": code, "truth": t,
                         "general": r["Predicted General Cell Type"],
                         "detailed": str(r["Predicted Detailed Cell Type"])[:80],
                         "correct": ok,
                         "markers": str(r["Marker List"])[:90]})
    scored = pd.DataFrame(rows)
    scored.to_csv(out_dir / "scored.csv", index=False)

    pd.set_option("display.width", 250, "display.max_colwidth", 80)
    for name in passes:
        sub = scored[scored["pass"] == name]
        print(f"\n=== {name}: {int(sub['correct'].sum())}/{len(sub)} correct ===")
        print(sub[["cluster", "truth", "general", "detailed", "correct"]].to_string(index=False))

    # Prompt check for the layered pass.
    infos = PROMPT_INFO.get("D_layered_hierarchy", [])
    blob = "\n".join(infos)
    checks = {
        "8 layered prompts": len(infos) >= 8,
        "layer intro for clusters with >1 list": blob.count("computed in several comparisons") >= 4,
        "lineage label in prompt": "Lineage markers" in blob,
        "subtype label in prompt": "Subtype markers" in blob,
        "parent not named by default": "subclusters of the" not in blob,
        "flat passes have no layer text": not any(
            "computed in several comparisons" in t
            for k, v in PROMPT_INFO.items() if k != "D_layered_hierarchy" and isinstance(v, list) for t in v),
    }
    print("\nLayered prompt checks:", checks)
    if infos:
        print("\nPrompt excerpt (first layered cluster):\n", infos[0][:1200])
    (out_dir / "layered_prompt_info.txt").write_text("\n\n----\n\n".join(infos), encoding="utf-8")

    print(f"\nResults in {out_dir}")
    if not all(checks.values()):
        raise SystemExit("Layered context missing from prompts")
    if any(len(s) != 8 for s, _ in results.values()):
        raise SystemExit("A pass did not return 8 clusters")


if __name__ == "__main__":
    main()
