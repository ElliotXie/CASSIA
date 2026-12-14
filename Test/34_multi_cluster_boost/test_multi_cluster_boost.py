"""
CASSIA Test 34: Multi-cluster Annotation Boost (GitHub Issue #26)
=================================================================
`runCASSIA_annotationboost` and `runCASSIA_annotationboost_additional_task`
accept a list of clusters and boost them in parallel; `cassia boost auto`
accepts `--clusters` to boost an explicit list.

These tests replace the LLM calls with stubs, so they need no API key.

Usage:
    python test_multi_cluster_boost.py
    pytest test_multi_cluster_boost.py
"""

import json
import sys
import tempfile
import threading
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent.parent / "CASSIA_python"))

import CASSIA
from CASSIA.agents.annotation_boost import annotation_boost as ab
from CASSIA.cli import main as cli_main


MARKERS = pd.DataFrame({
    "cluster": ["0", "0", "3", "3", "7", "7"],
    "gene": ["CD3D", "CD3E", "LST1", "C1QA", "MS4A1", "CD79A"],
    "avg_log2FC": [3.0, 2.8, 2.9, 2.5, 3.1, 2.7],
    "pct.1": [0.9, 0.85, 0.9, 0.8, 0.88, 0.8],
    "pct.2": [0.05, 0.05, 0.05, 0.04, 0.03, 0.03],
    "p_val": [1e-30] * 6,
    "p_val_adj": [1e-25] * 6,
})


def _write_results(tmp: Path) -> Path:
    path = tmp / "run_summary.csv"
    pd.DataFrame({
        "Cluster ID": [0, 3, 7],
        "Predicted General Cell Type": ["T cell", "Macrophage", "B cell"],
        "Predicted Detailed Cell Type": ["CD4 T", "TAM", "Naive B"],
        "Marker List": ["CD3D, CD3E", "LST1, C1QA", "MS4A1, CD79A"],
    }).to_csv(path, index=False)
    return path


@pytest.fixture
def stub_llm(monkeypatch):
    """Replace the LLM loop and summary writer with fast, thread-safe stubs."""
    calls = []
    lock = threading.Lock()

    def fake_iterative(**kwargs):
        with lock:
            calls.append(kwargs["comma_separated_genes"])
        messages = [
            {"role": "user", "content": "prompt"},
            {"role": "assistant", "content": "FINAL ANNOTATION COMPLETED"},
        ]
        return "FINAL ANNOTATION COMPLETED", messages

    def fake_summary(conversation, path, *args, **kwargs):
        Path(path).write_text("<html>stub</html>", encoding="utf-8")
        return path

    monkeypatch.setattr(ab, "iterative_marker_analysis", fake_iterative)
    monkeypatch.setattr(ab, "generate_summary_report", fake_summary)
    return calls


def test_list_of_clusters_runs_each_and_writes_summary(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    out = tmp_path / "boost" / "pbmc"

    result = CASSIA.runCASSIA_annotationboost(
        full_result_path=str(results_path),
        marker=MARKERS,
        cluster_name=["3", "7"],
        major_cluster_info="Human PBMC",
        output_name=str(out),
        num_iterations=1,
        provider="openrouter",
        conversations_json_path=None,
        auto_convert_ids=False,
        max_workers=2,
    )

    assert result["status"] == "success"
    assert result["clusters"] == [3, 7]  # resolved to the IDs used in the CSV
    assert list(result["results"]) == ["3", "7"]
    assert len(stub_llm) == 2
    for cluster in ("3", "7"):
        assert Path(result["results"][cluster]["summary_report_path"]).exists()
        assert Path(f"{out}_{cluster}_summary.html").exists()

    summary = pd.read_csv(result["summary_csv"])
    assert summary["Cluster ID"].tolist() == [3, 7]
    assert summary["status"].tolist() == ["success", "success"]


def test_single_cluster_still_returns_single_result(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    result = CASSIA.runCASSIA_annotationboost(
        full_result_path=str(results_path),
        marker=MARKERS,
        cluster_name=3,
        major_cluster_info="Human PBMC",
        output_name=str(tmp_path / "single"),
        num_iterations=1,
        conversations_json_path=None,
        auto_convert_ids=False,
    )
    assert result["status"] == "success"
    assert "results" not in result
    assert Path(result["summary_report_path"]).exists()


def test_single_string_id_matches_integer_cluster_column(tmp_path, stub_llm):
    # R users often pass "0" while pandas reads the Cluster ID column as integers.
    results_path = _write_results(tmp_path)
    result = CASSIA.runCASSIA_annotationboost(
        full_result_path=str(results_path),
        marker=MARKERS,
        cluster_name="0",
        major_cluster_info="Human PBMC",
        output_name=str(tmp_path / "string_id"),
        num_iterations=1,
        conversations_json_path=None,
        auto_convert_ids=False,
    )
    assert result["status"] == "success"


def test_missing_cluster_fails_before_any_llm_call(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    with pytest.raises(ValueError) as excinfo:
        CASSIA.runCASSIA_annotationboost(
            full_result_path=str(results_path),
            marker=MARKERS,
            cluster_name=["3", "99", "missing"],
            major_cluster_info="Human PBMC",
            output_name=str(tmp_path / "x"),
            conversations_json_path=None,
        )
    message = str(excinfo.value)
    assert "99" in message and "missing" in message
    assert stub_llm == []


def test_r_style_numeric_ids_and_duplicates_resolve(tmp_path):
    results_path = _write_results(tmp_path)
    # R passes c(3, 7, 3) as floats; duplicates are dropped, order kept.
    assert ab._resolve_cluster_names(str(results_path), [3.0, 7.0, 3.0]) == [3, 7]


def test_partial_failure_reports_each_cluster(tmp_path):
    results_path = _write_results(tmp_path)

    def flaky_boost(full_result_path, cluster_name, output_name, **kwargs):
        if str(cluster_name) == "7":
            raise RuntimeError("boom")
        return {"status": "success", "summary_report_path": output_name + "_summary.html",
                "raw_text_path": None, "execution_time": 0.1}

    result = ab._run_boost_multi(
        flaky_boost,
        full_result_path=str(results_path),
        cluster_names=["0", "7"],
        output_name=str(tmp_path / "flaky.html"),
        max_workers=4,
    )
    assert result["status"] == "partial"
    assert result["results"]["0"]["status"] == "success"
    assert result["results"]["7"]["status"] == "error"
    assert "boom" in result["results"]["7"]["error_message"]
    assert result["summary_csv"].endswith("flaky_boost_summary.csv")


def test_additional_task_variant_accepts_list(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    result = CASSIA.runCASSIA_annotationboost_additional_task(
        full_result_path=str(results_path),
        marker=MARKERS,
        cluster_name=["0", "3"],
        major_cluster_info="Human PBMC",
        output_name=str(tmp_path / "task"),
        num_iterations=1,
        additional_task="check for doublets",
        conversations_json_path=None,
        auto_convert_ids=False,
    )
    assert result["status"] == "success"
    assert list(result["results"]) == ["0", "3"]


def _write_scored(tmp: Path, scores=(92, 60, 70)) -> Path:
    """Mimic runCASSIA_score_batch output: summary columns plus Score."""
    summary = pd.read_csv(tmp / "run_summary.csv")
    summary["Score"] = list(scores)
    path = tmp / "run_scored.csv"
    summary.to_csv(path, index=False)
    return path


def _boost_by_score(tmp_path, **kwargs):
    return CASSIA.runCASSIA_annotationboost(
        marker=MARKERS,
        major_cluster_info="Human PBMC",
        output_name=str(tmp_path / "low"),
        num_iterations=1,
        conversations_json_path=None,
        auto_convert_ids=False,
        **kwargs,
    )


def test_score_threshold_finds_sibling_scored_csv(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    _write_scored(tmp_path)  # run_summary.csv -> run_scored.csv
    result = _boost_by_score(tmp_path, full_result_path=str(results_path), score_threshold=75)
    assert result["clusters"] == [3, 7]
    assert result["status"] == "success"
    assert len(stub_llm) == 2


def test_score_threshold_with_explicit_scored_path(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    scored = _write_scored(tmp_path)
    renamed = tmp_path / "my_scores.csv"
    scored.rename(renamed)
    result = _boost_by_score(
        tmp_path, full_result_path=str(results_path),
        score_threshold=65, scored_result_path=str(renamed),
    )
    assert result["clusters"] == [3]


def test_score_threshold_accepts_scored_csv_as_full_result(tmp_path, stub_llm):
    _write_results(tmp_path)
    scored = _write_scored(tmp_path)
    result = _boost_by_score(tmp_path, full_result_path=str(scored), score_threshold=75)
    assert result["clusters"] == [3, 7]


def test_score_threshold_no_low_clusters_skips_llm(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    _write_scored(tmp_path, scores=(90, 95, 99))
    result = _boost_by_score(tmp_path, full_result_path=str(results_path), score_threshold=75)
    assert result == {"status": "success", "clusters": [], "results": {},
                      "summary_csv": None, "execution_time": 0}
    assert stub_llm == []


def test_score_threshold_without_scores_explains_fix(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    with pytest.raises(ValueError, match="runCASSIA_score_batch"):
        _boost_by_score(tmp_path, full_result_path=str(results_path), score_threshold=75)


def test_cluster_name_and_score_threshold_are_exclusive(tmp_path, stub_llm):
    results_path = _write_results(tmp_path)
    _write_scored(tmp_path)
    with pytest.raises(ValueError, match="either cluster_name or score_threshold"):
        _boost_by_score(tmp_path, full_result_path=str(results_path),
                        cluster_name="3", score_threshold=75)
    with pytest.raises(ValueError, match="cluster_name is required"):
        _boost_by_score(tmp_path, full_result_path=str(results_path))
    with pytest.raises(ValueError, match="between 0 and 100"):
        _boost_by_score(tmp_path, full_result_path=str(results_path), score_threshold=150)


def test_conversations_json_autodetected_from_scored_csv(tmp_path, stub_llm, monkeypatch):
    _write_results(tmp_path)
    scored = _write_scored(tmp_path)
    (tmp_path / "run_conversations.json").write_text(
        json.dumps({"3": {"annotations": ["Cluster 3 looks like macrophages."]}}), encoding="utf-8"
    )
    seen = {}
    real_prepare = ab.prepare_analysis_data

    def spy_prepare(*args, **kwargs):
        seen["json"] = args[6] if len(args) > 6 else kwargs.get("conversations_json_path")
        return real_prepare(*args, **kwargs)

    monkeypatch.setattr(ab, "prepare_analysis_data", spy_prepare)
    CASSIA.runCASSIA_annotationboost(
        full_result_path=str(scored), marker=MARKERS, cluster_name="3",
        major_cluster_info="Human PBMC", output_name=str(tmp_path / "conv"),
        num_iterations=1, auto_convert_ids=False,
    )
    assert seen["json"].endswith("run_conversations.json")


def _write_cli_run(tmp: Path) -> Path:
    run_dir = tmp / "cli_run"
    run_dir.mkdir()
    (run_dir / "results.json").write_text(json.dumps({
        "0": {"analysis_result": {"main_cell_type": "T cell", "confidence": "high"}},
        "3": {"analysis_result": {"main_cell_type": "Macrophage", "confidence": "low"}},
        "7": {"analysis_result": {"main_cell_type": "B cell", "confidence": "high"}},
    }), encoding="utf-8")
    return run_dir


def test_cli_boost_auto_clusters_overrides_selection(tmp_path):
    run_dir = _write_cli_run(tmp_path)
    marker_path = tmp_path / "markers.csv"
    MARKERS.to_csv(marker_path, index=False)

    code = cli_main([
        "boost", "auto", "--run", str(run_dir), "--markers", str(marker_path),
        "--backend", "shell", "--plan-only",
        "--clusters", "7,0", "--clusters", "0",  # high-confidence clusters, duplicate dropped
    ])
    assert code == 0
    manifest = json.loads((run_dir / "boost" / "_auto" / "boost_auto_manifest.json").read_text(encoding="utf-8"))
    selected = [c["cluster"] for c in manifest["selected_candidates"]]
    assert selected == ["7", "0"]
    assert all(c["reasons"] == ["selected by --clusters"] for c in manifest["selected_candidates"])


def test_cli_boost_auto_unknown_cluster_errors(tmp_path):
    run_dir = _write_cli_run(tmp_path)
    marker_path = tmp_path / "markers.csv"
    MARKERS.to_csv(marker_path, index=False)
    with pytest.raises(ValueError, match="42"):
        cli_main([
            "boost", "auto", "--run", str(run_dir), "--markers", str(marker_path),
            "--backend", "shell", "--plan-only", "--clusters", "3,42",
        ])


def test_user_selected_prompt_does_not_claim_auto_selection():
    from CASSIA.cli.boost import _auto_additional_task
    text = _auto_additional_task({"user_selected": True, "reasons": ["selected by --clusters"]}, "focus on TAMs")
    assert "user selected this cluster" in text
    assert "auto-selected" not in text
    assert "focus on TAMs" in text


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v"]))
