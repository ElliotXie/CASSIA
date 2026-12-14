"""
CASSIA Test 35: Marker Ranking Methods and Hierarchical Marker Sets
===================================================================
Offline tests (no LLM calls) for:
  - the new ranking methods (logfc_pval, rank_product, specificity, auc)
  - adjustable marker_filters
  - compute_hierarchical_marker_sets on a three-level hierarchy
  - layered marker tables flowing into runCASSIA_batch and subclustering prompts

Usage:
    python test_marker_ranking_and_hierarchy.py
"""

import sys
import tempfile
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent.parent / "CASSIA_python"))

from CASSIA import (  # noqa: E402
    compute_hierarchical_marker_sets,
    get_top_markers,
    loadmarker,
    prepare_marker_table,
)
from CASSIA.core.marker_utils import (  # noqa: E402
    VALID_RANKING_METHODS,
    layered_marker_inputs,
    resolve_marker_filters,
)


# ---------------------------------------------------------------------------
# Ranking
# ---------------------------------------------------------------------------

def make_seurat_markers():
    rows = []
    # cluster A: G1 big FC weak p; G2 small FC strong p; SHARED marks every cluster
    for cluster, genes in {
        "A": [("G1", 3.0, 1e-3, 0.9, 0.1), ("G2", 0.8, 1e-50, 0.8, 0.5), ("SHARED", 2.5, 1e-20, 0.9, 0.2),
              ("LOWPCT", 4.0, 1e-30, 0.05, 0.0)],
        "B": [("G3", 2.0, 1e-10, 0.7, 0.1), ("SHARED", 2.4, 1e-20, 0.9, 0.2)],
        "C": [("G4", 1.0, 0.0, 0.6, 0.2), ("G5", 1.5, 0.0, 0.6, 0.2), ("SHARED", 2.6, 1e-20, 0.9, 0.2)],
    }.items():
        for gene, lfc, padj, p1, p2 in genes:
            rows.append({"p_val": padj, "avg_log2FC": lfc, "pct.1": p1, "pct.2": p2,
                         "p_val_adj": padj, "cluster": cluster, "gene": gene})
    return pd.DataFrame(rows)


def markers_of(result, cluster):
    return result.loc[result["cluster"] == cluster, "markers"].iloc[0].split(",")


def test_existing_methods_still_work():
    df = make_seurat_markers()
    assert markers_of(get_top_markers(df, n_genes=5), "A") == ["G1", "SHARED", "G2"]
    assert markers_of(get_top_markers(df, n_genes=5, ranking_method="p_val_adj"), "A") == ["G2", "SHARED", "G1"]
    # p_val_adj ties (both 0) are broken by avg_log2FC
    assert markers_of(get_top_markers(df, n_genes=5, ranking_method="p_val_adj"), "C") == ["G5", "G4", "SHARED"]


def test_new_methods():
    df = make_seurat_markers()
    for method in ["logfc_pval", "rank_product", "specificity"]:
        assert method in VALID_RANKING_METHODS
        result = get_top_markers(df, n_genes=5, ranking_method=method)
        assert set(result["cluster"]) == {"A", "B", "C"}

    # logfc_pval: SHARED = 2.5*20 = 50 > G2 = 0.8*50 = 40 > G1 = 3*3 = 9
    assert markers_of(get_top_markers(df, n_genes=5, ranking_method="logfc_pval"), "A") == ["SHARED", "G2", "G1"]
    # specificity pushes the gene shared by all clusters below the cluster-specific G1
    spec = markers_of(get_top_markers(df, n_genes=5, ranking_method="specificity"), "A")
    assert spec.index("G1") < spec.index("SHARED")


def test_auc_method():
    df = make_seurat_markers()
    df["auc"] = np.linspace(0.6, 0.99, len(df))
    result = get_top_markers(df, n_genes=1, ranking_method="auc")
    best_a = df[(df.cluster == "A") & (df.gene != "LOWPCT")].sort_values("auc").gene.iloc[-1]
    assert markers_of(result, "A") == [best_a]
    try:
        get_top_markers(make_seurat_markers(), ranking_method="auc")
    except ValueError as exc:
        assert "AUC" in str(exc)
    else:
        raise AssertionError("auc ranking without an AUC column should fail")


def test_marker_filters():
    df = make_seurat_markers()
    assert resolve_marker_filters(False) == {"max_p_val_adj": None, "min_log2fc": None, "min_pct": None}
    # LOWPCT is dropped by the default min_pct filter...
    assert "LOWPCT" not in markers_of(get_top_markers(df, n_genes=10), "A")
    # ...and kept when the pct filter is switched off
    kept = get_top_markers(df, n_genes=10, marker_filters={"min_pct": None})
    assert "LOWPCT" in markers_of(kept, "A")
    # Stricter p filter removes G1 (p = 1e-3)
    strict = get_top_markers(df, n_genes=10, marker_filters={"max_p_val_adj": 1e-5})
    assert "G1" not in markers_of(strict, "A")
    try:
        get_top_markers(df, marker_filters={"bogus": 1})
    except ValueError as exc:
        assert "bogus" in str(exc)
    else:
        raise AssertionError("unknown filter keys should fail")


def test_builtin_data_all_methods():
    df = loadmarker("unprocessed")
    for method in ["avg_log2FC", "p_val_adj", "pct_diff", "logfc_pval", "rank_product", "specificity"]:
        result = get_top_markers(df.copy(), n_genes=20, ranking_method=method)
        assert len(result) == 6, method
        assert all(len(m.split(",")) == 20 for m in result["markers"]), method


# ---------------------------------------------------------------------------
# Hierarchical marker sets
# ---------------------------------------------------------------------------

def make_three_level_anndata(seed=0):
    import anndata as ad

    rng = np.random.default_rng(seed)
    genes = ["PTPRC", "CD3E", "CD8A", "GZMK", "CCR7", "CD4", "MS4A1", "EPCAM", "KRT8", "MUC2", "LGR5", "NOISE"]
    spec = {
        # (major, minor, fine): high genes
        ("Immune", "T", "CD8_Tem"): ["PTPRC", "CD3E", "CD8A", "GZMK"],
        ("Immune", "T", "CD8_Tn"): ["PTPRC", "CD3E", "CD8A", "CCR7"],
        ("Immune", "T", "CD4_T"): ["PTPRC", "CD3E", "CD4"],
        ("Immune", "B", "B_naive"): ["PTPRC", "MS4A1"],
        ("Epithelial", "Goblet", "Goblet"): ["EPCAM", "KRT8", "MUC2"],
        ("Epithelial", "Stem", "Stem"): ["EPCAM", "KRT8", "LGR5"],
    }
    rows, obs = [], []
    for (major, minor, fine), high in spec.items():
        for _ in range(25):
            expr = rng.poisson(0.2, len(genes)).astype(float)
            for gene in high:
                expr[genes.index(gene)] += rng.poisson(6)
            rows.append(expr)
            obs.append({"major": major, "minor": minor, "fine": fine})
    return ad.AnnData(np.log1p(np.array(rows)), obs=pd.DataFrame(obs), var=pd.DataFrame(index=genes))


def test_hierarchical_marker_sets(tmp_dir):
    adata = make_three_level_anndata()
    result = compute_hierarchical_marker_sets(
        adata, level_cols=["major", "minor", "fine"], n_genes=5, method="t-test",
        output_dir=tmp_dir / "hier",
    )
    combined = result["combined_markers"]
    assert set(result["by_level"]) == {0, 1, 2}

    # Level 0: Immune / Epithelial, cluster vs rest only
    level0 = result["by_level"][0].set_index("cluster")
    assert set(level0.index) == {"Immune", "Epithelial"}
    assert "PTPRC" in level0.loc["Immune", "global_relabel_markers"]

    # Level 2: CD8_Tem under T. Local (vs CD8_Tn, CD4_T) is GZMK; lineage list has PTPRC/CD3E.
    row = combined[(combined["level"] == 2) & (combined["cluster"] == "CD8_Tem")].iloc[0]
    assert row["parent"] == "T"
    assert row["path"] == "Immune > T > CD8_Tem"
    assert row["local_markers"].split(", ")[0] == "GZMK"
    lineage = row["target_vs_background_markers"].split(", ")
    assert "CD3E" in lineage and "PTPRC" in lineage

    # Single-child parents (B, Goblet, Stem) have no local list but keep the other layers
    b_row = combined[(combined["level"] == 2) & (combined["cluster"] == "B_naive")].iloc[0]
    assert b_row["local_markers"] == ""
    assert "MS4A1" in b_row["target_vs_background_markers"]
    assert any("single child" in s["reason"] for s in result["metadata"]["skipped"])

    assert (tmp_dir / "hier" / "hierarchical_markers.csv").exists()
    assert (tmp_dir / "hier" / "hierarchical_markers_level2.csv").exists()
    return combined


def test_rank_by_options():
    adata = make_three_level_anndata()
    from CASSIA import compute_subcluster_marker_sets

    default = compute_subcluster_marker_sets(adata, "minor", "T", "fine", n_genes=4, method="t-test")
    assert default["metadata"]["rank_by"] == "avg_log2FC"
    local = default["local_markers"]
    for _, grp in local.groupby("subcluster"):
        lfc = grp.sort_values("rank")["avg_log2FC"].tolist()
        assert lfc == sorted(lfc, reverse=True)
        assert (grp["pct.1"] >= 0.1).all() and (grp["p_val_adj"] <= 0.05).all()

    by_score = compute_subcluster_marker_sets(adata, "minor", "T", "fine", n_genes=4, method="t-test",
                                              rank_by="score", max_p_val_adj=None, min_pct=None)
    assert by_score["metadata"]["rank_by"] == "score"
    try:
        compute_subcluster_marker_sets(adata, "minor", "T", "fine", rank_by="bogus")
    except ValueError as err:
        assert "rank_by" in str(err)
    else:
        raise AssertionError("bogus rank_by accepted")


def test_duplicate_child_labels_use_path():
    import anndata as ad

    adata = make_three_level_anndata()
    # Same fine label "Cycling" under two different parents
    fine = adata.obs["fine"].astype(str).copy()
    fine[fine == "CD4_T"] = "Cycling"
    fine[fine == "Stem"] = "Cycling"
    adata.obs["fine"] = fine.values
    result = compute_hierarchical_marker_sets(adata, level_cols=["major", "minor", "fine"], n_genes=3,
                                              method="t-test", include_top_level=False)
    level2 = result["by_level"][2]
    assert "Immune > T > Cycling" in set(level2["cluster"])
    assert "Epithelial > Stem > Cycling" in set(level2["cluster"])
    assert "CD8_Tem" in set(level2["cluster"])


# ---------------------------------------------------------------------------
# Layered tables into the annotation entry points
# ---------------------------------------------------------------------------

def test_layered_inputs_and_subcluster_prompt(combined):
    level2 = combined[combined["level"] == 2]
    row = level2[level2["cluster"] == "CD8_Tem"].iloc[0]
    layers = ["target_vs_background_markers", "local_markers", "global_relabel_markers"]
    merged, context = layered_marker_inputs(row, layers)
    assert merged[0] in row["target_vs_background_markers"]
    assert len(merged) == len({g.upper() for g in merged})
    assert "Lineage markers" in context and "Subtype markers" in context
    # Parent names are opt-in: off by default, present when asked for
    assert "subclusters of" not in context and "'T'" not in context
    _, named_context = layered_marker_inputs(row, layers, include_parent_name=True)
    assert "one of several subclusters of the 'T' population" in named_context

    # Only child (B_naive is the sole child of B): lineage == global, so the
    # duplicate list is dropped, nothing layered is left and the parent is not named.
    b_row = level2[level2["cluster"] == "B_naive"].iloc[0]
    assert b_row["target_vs_background_markers"] == b_row["global_relabel_markers"]
    b_merged, b_context = layered_marker_inputs(b_row, layers)
    assert b_merged and b_context == ""
    b_text = prepare_marker_table(level2).set_index("cluster").loc["B_naive", "markers"]
    assert b_text.count("markers:") == 1

    collapsed = prepare_marker_table(level2)
    assert list(collapsed.columns) == ["cluster", "markers"]
    text = collapsed.loc[collapsed["cluster"] == "CD8_Tem", "markers"].iloc[0]
    assert text.startswith("Lineage markers:") and "Subtype markers: GZMK" in text

    from CASSIA.agents.subclustering.subclustering import (
        _parse_marker_values,
        construct_prompt_from_csv_subcluster,
    )
    prompt = construct_prompt_from_csv_subcluster(level2[level2["parent"] == "T"], "T cells", n_genes=5)
    assert "Cluster CD8_Tem: Lineage markers:" in prompt
    parsed = _parse_marker_values(text)
    assert all(":" not in gene for gene in parsed) and "GZMK" in parsed


def test_layered_table_in_batch(combined, tmp_dir):
    from CASSIA.engine import tools_function

    level2 = combined[combined["level"] == 2]
    seen = {}

    def fake_runCASSIA(**kwargs):
        seen[tuple(kwargs["marker_list"])] = kwargs["additional_info"]
        return {"main_cell_type": "x", "sub_cell_types": [], "possible_mixed_cell_types": []}, [], {}

    with mock.patch.object(tools_function, "runCASSIA", side_effect=fake_runCASSIA), \
         mock.patch.object(tools_function, "_validate_single_provider", return_value=(True, None)):
        try:
            tools_function.runCASSIA_batch(
                level2, output_name=str(tmp_dir / "batch_out"), n_genes=5, model="gpt-x",
                temperature=0, provider="openai", tissue="colon", species="human",
                additional_info="Colon biopsy", max_workers=1, validate_api_key_before_start=False,
                auto_convert_ids=False, marker_layers=["local", "target_vs_background"], verbose=False,
            )
        except Exception:
            # Output writing may fail on the fake results; the prompts are what we check.
            pass

    assert len(seen) == len(level2)
    with_subtype = 0
    for markers, info in seen.items():
        assert info.startswith("Colon biopsy")
        assert "Global markers" not in info  # not requested
        if "Subtype markers" in info:
            with_subtype += 1
            assert "subclusters of" not in info  # parent name is opt-in
            # Subtype layer is listed first because marker_layers asked for it first
            assert info.index("Subtype markers") < info.index("Lineage markers")
        else:
            # Only children have a single list: no layer text, no parent hint
            assert info == "Colon biopsy"
    # Only the three T-cell children have siblings; B, Goblet and Stem are only children
    assert with_subtype == 3


def test_layered_table_in_cli(combined, tmp_dir):
    from CASSIA.cli.backends import AGENT_BACKENDS, AgentCLIBackend, render_agent_argv
    from CASSIA.cli.runner import extract_json_object, load_marker_clusters

    # agents sometimes emit trailing commas; the parser must still read them
    parsed = extract_json_object('done\n{"main_cell_type": "NK cell", "sub_cell_types": ["a", "b", ], }')
    assert parsed["sub_cell_types"] == ["a", "b"]

    path = tmp_dir / "layered_cli.csv"
    combined[combined["level"] == 2].to_csv(path, index=False)
    clusters = {c.cluster_id: c for c in load_marker_clusters(
        path, n_genes=5, marker_layers=["global_relabel", "local", "target_vs_background"])}
    cd8 = clusters["CD8_Tem"]
    assert cd8.context.index("Global markers") < cd8.context.index("Subtype markers")
    assert "subclusters of" not in cd8.context  # parent name is opt-in
    assert clusters["B_naive"].context is None  # only child: one list, no layer text
    named = {c.cluster_id: c for c in load_marker_clusters(path, n_genes=5, include_parent_name=True)}
    assert "one of several subclusters of the 'T' population" in named["CD8_Tem"].context
    assert named["B_naive"].context is None  # only children are never named

    argv = render_agent_argv(AGENT_BACKENDS["devin-cli"], "x", tmp_dir / "p.md", {})
    assert "--prompt-file" in argv and str(tmp_dir / "p.md") in argv and "x" not in argv
    assert "devin-cli" in AgentCLIBackend._BACKENDS_SUPPORTING_MODEL_FLAG


def run_all_tests():
    test_existing_methods_still_work()
    test_new_methods()
    test_auc_method()
    test_marker_filters()
    test_builtin_data_all_methods()
    print("Ranking tests passed")

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        combined = test_hierarchical_marker_sets(tmp_dir)
        test_rank_by_options()
        test_duplicate_child_labels_use_path()
        print("Hierarchical marker set tests passed")
        test_layered_inputs_and_subcluster_prompt(combined)
        test_layered_table_in_batch(combined, tmp_dir)
        test_layered_table_in_cli(combined, tmp_dir)
        print("Layered input tests passed")
    return True


if __name__ == "__main__":
    success = run_all_tests()
    sys.exit(0 if success else 1)
