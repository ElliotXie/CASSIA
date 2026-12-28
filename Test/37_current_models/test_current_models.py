"""Request rules for current models, and fixes found while checking the docs.

All LLM calls are stubbed.
"""

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "CASSIA_python"))

import CASSIA.core.llm_utils as llm_utils  # noqa: E402
from CASSIA.core.model_settings import get_model_settings  # noqa: E402

THINKING = [
    "openai/gpt-6.3-astra", "gpt-6.1-terra", "gpt-6-luna",
    "claude-opus-5-6", "anthropic/claude-sonnet-5.6", "claude-haiku-5-5",
    "google/gemini-helium", "google/gemini-4-carbon", "google/gemini-4-neon",
    "deepseek/deepseek-v4.1-flash-1214", "deepseek-flash",
    "x-ai/grok-4.7", "moonshotai/kimi-k3.2-flash", "qwen/qwen4-max", "z-ai/glm-5.4",
]


@pytest.mark.parametrize("model", THINKING)
def test_thinking_models_get_room_for_the_answer(model):
    assert llm_utils.output_token_budget(model, 4096) == 16384
    assert llm_utils.output_token_budget(model, 32) == 32


@pytest.mark.parametrize("model", ["gpt-4o", "meta-llama/llama-4-maverick", "gpt-oss:20b", None])
def test_other_models_keep_their_budget(model):
    assert llm_utils.output_token_budget(model, 4096) == 4096


def _capture_openrouter(monkeypatch, **kwargs):
    captured = {}

    class Response:
        def raise_for_status(self):
            return None

        def json(self):
            return {"choices": [{"message": {"content": "OK"}}]}

    def post(url, headers, data, timeout):
        captured.update(json.loads(data), timeout=timeout)
        return Response()

    monkeypatch.setattr(llm_utils.requests, "post", post)
    llm_utils.call_llm(prompt="hi", provider="openrouter", api_key="test", **kwargs)
    return captured


def test_claude_56_on_openrouter(monkeypatch):
    sent = _capture_openrouter(monkeypatch, model="anthropic/claude-sonnet-5.6",
                               temperature=0, reasoning={"effort": "none"})
    assert "temperature" not in sent
    assert sent["reasoning"] == {"effort": "low"}  # thinking cannot be switched off
    assert sent["max_tokens"] == 16384 and sent["timeout"] == 600


def test_deepseek_flash_uses_native_thinking(monkeypatch):
    openai = pytest.importorskip("openai")
    from types import SimpleNamespace as NS

    sent = {}

    def create(**kwargs):
        sent.update(kwargs)
        return NS(choices=[NS(message=NS(content="OK"))])

    monkeypatch.setattr(openai, "OpenAI",
                        lambda **_: NS(chat=NS(completions=NS(create=create))))
    llm_utils.call_llm(prompt="hi", provider="https://api.deepseek.com", api_key="test",
                       model="deepseek-flash", reasoning={"effort": "high"})
    assert sent["max_tokens"] == 16384
    assert sent["extra_body"]["reasoning_effort"] == "high"


def test_aliases_point_to_current_models():
    settings = get_model_settings()
    expected = {"sonnet": "anthropic/claude-sonnet-5.6", "opus": "anthropic/claude-opus-5.6",
                "gemini": "google/gemini-helium", "deepseek": "deepseek/deepseek-v4.1-flash-1214"}
    for alias, model in expected.items():
        assert settings.resolve_model_name(alias, "openrouter", verbose=False)[0] == model


def test_merging_respects_temperature(monkeypatch, tmp_path):
    from CASSIA.agents.merging import merging_annotation as merging

    seen = []

    def fake(**kwargs):
        seen.append(kwargs["temperature"])
        return '{"1": "T cell"}'

    monkeypatch.setattr(merging, "call_llm", fake)
    csv = tmp_path / "s.csv"
    pd.DataFrame({"Cluster ID": ["1"], "Predicted General Cell Type": ["T cell"],
                  "Predicted Detailed Cell Type": ["CD4"]}).to_csv(csv, index=False)
    merging.merge_annotations(str(csv), provider="openrouter", temperature=0.7)
    merging.merge_annotations(str(csv), provider="openrouter")
    assert seen == [0.7, 0]


def test_subclusters_accept_a_csv_path(monkeypatch, tmp_path):
    from CASSIA.agents.subclustering import subclustering

    answer = ('<cluster id="a"><celltype1>T cell</celltype1><celltype2>NK</celltype2>'
              "<reason>CD3D</reason></cluster>")
    monkeypatch.setattr(subclustering, "call_llm", lambda **_: answer)
    markers = tmp_path / "m.csv"
    pd.DataFrame({"cluster": ["a"], "markers": ["CD3D, CD4"]}).to_csv(markers, index=False)
    subclustering.runCASSIA_subclusters(str(markers), "T cells", str(tmp_path / "out"))
    assert (pd.read_csv(tmp_path / "out.csv").iloc[:, 1] == "T cell").all()


def test_n_times_passes_reasoning(monkeypatch):
    from CASSIA.agents.uncertainty import Uncertainty_quantification as uq

    seen = []
    monkeypatch.setattr(uq, "_get_runCASSIA", lambda: lambda **kw: seen.append(kw["reasoning"]) or ({}, [], {}))
    uq.runCASSIA_n_times(2, "blood", "human", None, 0, ["CD3D", "CD4", "CD8A"], "m", reasoning="low")
    assert seen == ["low", "low"]


def test_score_report_reads_the_conversations_json(tmp_path):
    from CASSIA.reports.generate_reports import runCASSIA_generate_score_report

    scored = tmp_path / "run_scored.csv"
    pd.DataFrame({"Cluster ID": ["mono"], "Score": [90], "Scoring_Reasoning": ["solid"]}).to_csv(scored, index=False)
    with pytest.raises(KeyError, match="_conversations.json"):
        runCASSIA_generate_score_report(str(scored), str(tmp_path / "index"))

    (tmp_path / "run_conversations.json").write_text(json.dumps({"mono": {
        "annotations": ["ANNOTATION TEXT"], "validations": ["VALIDATION PASSED"],
        "formatting": '{"main_cell_type": "Monocyte"}', "scoring": ""}}), encoding="utf-8")
    runCASSIA_generate_score_report(str(scored), str(tmp_path / "index"))
    html = (tmp_path / "report_mono.html").read_text(encoding="utf-8")
    for text in ("ANNOTATION TEXT", "VALIDATION PASSED", "Monocyte", "solid", "90"):
        assert text in html


def test_similarity_score_compares_cell_types(monkeypatch, tmp_path):
    from CASSIA.agents.uncertainty import Uncertainty_quantification as uq

    runs = iter([("T cell", "Naive CD4"), ("T cell", "Memory CD4"), ("T cell", "Naive CD4"), ("B cell", "Naive B")])
    names = {i: r for i, r in enumerate(runs)}
    monkeypatch.setattr(uq, "runCASSIA_n_times", lambda n, *a, **k: {
        i: ({"main_cell_type": names[i][0], "sub_cell_types": [names[i][1]]}, [], {}) for i in range(n)})
    monkeypatch.setattr(uq, "get_cell_type_info_single", lambda name: (None, None))
    monkeypatch.setattr(uq, "agent_judgement_single", lambda **k: (
        '{"final_results": ["T cell", "Naive CD4"], "possible_mixed_celltypes": [], "consensus_score": 80}'))
    result = uq.runCASSIA_n_times_similarity_score(
        "blood", "human", None, 0, ["CD3D"], model="m", n=4, generate_report=True,
        report_output_path=str(tmp_path / "uq.html"))
    assert result["consensus_types"] == ("T cell", "Naive CD4")
    assert result["similarity_score"] == pytest.approx((3 * 0.5 + 2 * 0.5) / 4)
    assert (tmp_path / "uq.html").exists()


@pytest.mark.parametrize("name,docs,expected", [
    ("NK cell", [{"label": "mature NK T cell", "obo_id": "1"},
                 {"label": "natural killer cell", "synonym": ["NK cell"], "obo_id": "2"}], "natural killer cell"),
    ("Monocyte", [{"label": "CD14-positive monocyte", "synonym": ["monocyte"], "obo_id": "1"},
                  {"label": "monocyte", "obo_id": "2"}], "monocyte"),
    ("CD4+ T cell", [{"label": "x", "synonym": ["CD4- T cell"], "obo_id": "1"}], None),
    ("CD4+ T cell", [], None),
])
def test_ontology_names_need_an_exact_match(monkeypatch, name, docs, expected):
    from types import SimpleNamespace as NS
    from CASSIA.agents.uncertainty import Uncertainty_quantification as uq

    monkeypatch.setattr(uq.requests, "get", lambda *a, **k: NS(
        raise_for_status=lambda: None, json=lambda: {"response": {"docs": docs}}))
    assert uq.get_cell_type_info(name)[1] == expected
    assert uq.get_cell_type_info_single(name)[1] == expected


def test_split_labels_keeps_brackets_together():
    from CASSIA.cli.consensus import _primary_label
    from CASSIA.core.label_utils import split_labels

    text = "Enteric glia (mature, PLP1+/SOX10+), Schwann cell"
    assert split_labels(text) == ["Enteric glia (mature, PLP1+/SOX10+)", "Schwann cell"]
    assert split_labels("A; B (x; y) | C", ",;|") == ["A", "B (x; y)", "C"]
    assert split_labels("A (x, B, C") == ["A (x", "B", "C"]
    assert split_labels("") == [""]
    assert _primary_label(text) == "Enteric glia (mature, PLP1+/SOX10+)"


def test_importing_cassia_does_not_load_scanpy():
    import subprocess

    code = "import sys, CASSIA; print([m for m in ('scanpy', 'torch', 'sklearn') if m in sys.modules])"
    done = subprocess.run([sys.executable, "-c", code], cwd=REPO / "CASSIA_python", text=True, capture_output=True)
    assert done.stdout.strip().endswith("[]"), done.stdout + done.stderr
