"""Fast API tests for direct Fused Boost; no network or real LLM calls."""

import json
import sys
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "CASSIA_python"))

import CASSIA
from CASSIA.agents.annotation_boost import fused_annotation_boost as fused
from CASSIA.engine import tools_function


def test_fused_annotationboost_reuses_v2_and_queries_before_final(tmp_path, monkeypatch):
    marker = pd.DataFrame(
        [
            {"cluster": "0", "gene": "CD3D", "avg_log2FC": 3.2, "pct.1": 0.91, "pct.2": 0.04, "p_val_adj": 1e-20},
            {"cluster": "0", "gene": "TRAC", "avg_log2FC": 2.8, "pct.1": 0.88, "pct.2": 0.05, "p_val_adj": 1e-18},
            {"cluster": "0", "gene": "MS4A1", "avg_log2FC": -0.4, "pct.1": 0.02, "pct.2": 0.31, "p_val_adj": 0.01},
            {"cluster": "1", "gene": "MS4A1", "avg_log2FC": 3.4, "pct.1": 0.89, "pct.2": 0.03, "p_val_adj": 1e-24},
        ]
    )
    responses = iter(
        [
            "The leading hypothesis is a T cell.\n<check_genes>CD3D,TRAC,MS4A1</check_genes>",
            json.dumps(
                {
                    "final_cell_type": "T cell",
                    "final_sub_cell_type": "conventional T cell",
                    "ranked_sub_cell_types": ["conventional T cell", "activated T cell", "NK-like T cell"],
                    "possible_mixed_cell_types": [],
                    "confidence": "high",
                    "changed_from_original": None,
                    "checked_genes": ["CD3D", "TRAC", "MS4A1"],
                    "supporting_markers": ["CD3D", "TRAC"],
                    "refuting_markers": ["MS4A1"],
                    "alternatives": ["B cell"],
                    "evidence": "A coherent T-cell program is enriched and MS4A1 is not enriched.",
                    "recommended_next_steps": "",
                }
            ),
        ]
    )
    prompts = []

    def fake_call_llm(**kwargs):
        prompts.append(kwargs["prompt"])
        return next(responses)

    monkeypatch.setattr(fused, "call_llm", fake_call_llm)
    output_base = tmp_path / "cluster_0"
    result = CASSIA.runCASSIA(
        marker_list=marker,
        tissue="PBMC",
        species="human",
        mode="fused_boost",
        cluster_name="0",
        output_name=str(output_base),
        boost_iterations=2,
        model="mock-model",
        provider="openrouter",
    )

    assert result["status"] == "completed"
    assert result["final_result"]["final_cell_type"] == "T cell"
    assert result["marker_query_rounds"] == 1
    assert result["llm_calls"] == 2
    assert result["usage"]["requests"] == 0  # mocked calls do not enter the provider usage log
    assert result["reported_cost_per_cluster"] is None
    assert len(result["checked_genes"]) == 3
    assert Path(result["summary_report_path"]).exists()
    assert Path(result["final_json_path"]).exists()
    report_html = Path(result["summary_report_path"]).read_text(encoding="utf-8")
    assert "CASSIA Fused Boost v2" in report_html
    assert "DIRECT ACTIVE-EVIDENCE ANNOTATION" in report_html
    assert "PRIMARY CALL" in report_html
    assert "Evidence round 1" in report_html
    assert "Original annotation" not in report_html
    assert "Changed from original" not in report_html
    assert "Annotation quality assessment" not in report_html
    assert "CASSIA ACTIVE-EVIDENCE EXTENSION" in prompts[0]
    assert "No prior annotation is available or trusted" in prompts[0]
    assert "There is no numerical gene cap" in prompts[0]
    assert "Latest CASSIA marker query results" in prompts[1]
    assert "avg_log2FC" in prompts[1]


def test_fused_boost_is_a_runCASSIA_mode_not_a_long_public_name():
    assert not hasattr(CASSIA, "runCASSIA_fused_annotationboost")
    assert not hasattr(CASSIA, "runCASSIA_annotationboost_fused")


def test_fused_annotationboost_rejects_final_without_marker_query(tmp_path, monkeypatch):
    marker = pd.DataFrame(
        [
            {"cluster": "0", "gene": "CD3D", "avg_log2FC": 3.2, "pct.1": 0.91, "pct.2": 0.04, "p_val_adj": 1e-20},
            {"cluster": "0", "gene": "TRAC", "avg_log2FC": 2.8, "pct.1": 0.88, "pct.2": 0.05, "p_val_adj": 1e-18},
        ]
    )
    premature_final = json.dumps({"final_cell_type": "T cell", "confidence": "high"})
    monkeypatch.setattr(fused, "call_llm", lambda **kwargs: premature_final)

    result = CASSIA.runCASSIA(
        marker_list=marker,
        tissue="PBMC",
        species="human",
        mode="fused_boost",
        cluster_name="0",
        output_name=str(tmp_path / "premature"),
        boost_iterations=1,
        model="mock-model",
    )

    assert result["status"] == "failed"
    assert result["final_result"] is None
    assert result["marker_query_rounds"] == 0
    assert "cannot finalize without at least one marker-query round" in result["error_message"]


def test_runCASSIA_standard_mode_is_unchanged(monkeypatch):
    expected = ({"main_cell_type": "T cell"}, [("user", "prompt")], {"reference_used": False})
    captured = {}

    def fake_inner(**kwargs):
        captured.update(kwargs)
        return expected

    monkeypatch.setattr(tools_function, "_runCASSIA_inner", fake_inner)
    result = tools_function.runCASSIA(
        marker_list=["CD3D", "TRAC"],
        tissue="blood",
        species="human",
    )

    assert result == expected
    assert captured["marker_list"] == ["CD3D", "TRAC"]


def test_runCASSIA_fused_boost_requires_cluster_name():
    try:
        CASSIA.runCASSIA(
            marker_list="markers.csv",
            tissue="blood",
            species="human",
            mode="fused_boost",
        )
    except ValueError as exc:
        assert "cluster_name is required" in str(exc)
    else:
        raise AssertionError("mode='fused_boost' should require cluster_name")


def test_fused_report_can_render_optional_blind_quality_card(tmp_path):
    from CASSIA.reports.fused_boost_report import write_fused_boost_html_report

    output = write_fused_boost_html_report(
        output_path=tmp_path / "report.html",
        manifest={
            "cluster": "7",
            "status": "completed",
            "mode": "fused",
            "model": "mock-model",
            "checked_genes": ["MS4A1"],
            "quality_assessment": {"score": 42},
        },
        messages=[],
        result={
            "main_cell_type": "B cell",
            "final_cell_type": "B cell",
            "final_sub_cell_type": "memory B cell",
            "ranked_sub_cell_types": ["memory B cell", "naive B cell"],
            "confidence": "medium",
            "evidence": "MS4A1 supports B-cell identity.",
        },
        errors=[],
        query_frames=[],
        top_marker_rows=pd.DataFrame({"gene": ["MS4A1", "CD79A"]}),
        quality_assessment={
            "score": 42,
            "risk": "high",
            "reasoning": "The lineage is supported but the subtype is under-resolved.",
            "flags": ["subtype ambiguity"],
        },
    )

    report_html = output.read_text(encoding="utf-8")
    assert "Annotation quality assessment" in report_html
    assert "42" in report_html
    assert "High risk" in report_html
    assert "subtype ambiguity" in report_html
    assert "ground-truth accuracy guarantee" in report_html


def test_fused_report_formats_marker_statistics_for_display(tmp_path):
    from CASSIA.reports.fused_boost_report import write_fused_boost_html_report

    output = write_fused_boost_html_report(
        output_path=tmp_path / "formatted.html",
        manifest={"cluster": "0", "status": "completed", "mode": "fused"},
        messages=[{"role": "assistant", "content": "Check competing programs."}],
        result={"final_cell_type": "T cell", "final_sub_cell_type": "memory T cell"},
        errors=[],
        query_frames=[pd.DataFrame([{
            "gene": "TNNI2",
            "avg_log2FC": 2.2251337,
            "pct.1": 0.8666666666666667,
            "pct.2": 0.4447222222222222,
            "p_val_adj": 0.000000012345,
        }])],
        top_marker_rows=pd.DataFrame({"gene": ["TNNI2"]}),
    )
    report_html = output.read_text(encoding="utf-8")
    assert ">2.225<" in report_html
    assert ">0.867<" in report_html
    assert ">0.445<" in report_html
    assert ">1.23e-08<" in report_html
    assert "0.8666666666666667" not in report_html
