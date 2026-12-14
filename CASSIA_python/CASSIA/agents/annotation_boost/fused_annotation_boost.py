"""Direct Fused Boost annotation using the shared CLI prompt and marker tools."""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any, Optional

import pandas as pd

from CASSIA.cli.boost import (
    build_boost_followup_prompt,
    build_fused_boost_prompt,
    extract_check_genes,
    get_cluster_top_markers,
    normalize_boost_result,
    query_marker_genes,
)
from CASSIA.cli.runner import extract_json_object
from CASSIA.core.llm_utils import call_llm, get_llm_usage_log
from CASSIA.reports.fused_boost_report import write_fused_boost_html_report


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _usage_since(start: int) -> dict[str, Any]:
    entries = get_llm_usage_log()[start:]
    usage = {"requests": len(entries), "prompt_tokens": 0, "completion_tokens": 0,
             "total_tokens": 0, "cost": 0.0}
    for entry in entries:
        for key in ("prompt_tokens", "completion_tokens", "total_tokens"):
            usage[key] += entry.get(key) or 0
        usage["cost"] += entry.get("cost") or 0.0
    return usage


def run_fused_boost(
    marker: Any,
    cluster_name: str,
    major_cluster_info: str,
    output_name: str,
    num_iterations: int = 5,
    model: Optional[str] = None,
    provider: str = "openrouter",
    temperature: float = 0,
    species: str = "human",
    reasoning: Any = None,
) -> dict[str, Any]:
    """Annotate one cluster after querying its raw marker table at least once."""
    if num_iterations < 1:
        raise ValueError("boost_iterations must be at least 1")
    marker_table = pd.read_csv(marker) if isinstance(marker, (str, Path)) else marker
    if not isinstance(marker_table, pd.DataFrame):
        raise TypeError("marker must be a DataFrame or CSV path")

    cluster = str(cluster_name)
    top_markers, top_rows = get_cluster_top_markers(marker_table, cluster, n_genes=50)
    output_dir = Path(f"{output_name}_fused_boost")
    prompts_dir = output_dir / "prompts"
    raw_dir = output_dir / "raw"
    queries_dir = output_dir / "queries"
    for directory in (prompts_dir, raw_dir, queries_dir):
        directory.mkdir(parents=True, exist_ok=True)
    top_rows.to_csv(output_dir / "top_markers.csv", index=False)

    prompt = build_fused_boost_prompt(cluster, major_cluster_info, top_markers)
    messages: list[dict[str, str]] = []
    query_frames: list[pd.DataFrame] = []
    checked_genes: list[str] = []
    seen_genes: set[str] = set()
    errors: list[str] = []
    final_result: Optional[dict[str, Any]] = None
    latest_query_text: Optional[str] = None
    calls = 0
    usage_start = len(get_llm_usage_log())
    started = time.monotonic()

    def request(current_prompt: str, name: str) -> str:
        nonlocal calls
        (prompts_dir / f"{name}.md").write_text(current_prompt, encoding="utf-8")
        messages.append({"role": "user", "content": current_prompt})
        response = call_llm(
            prompt=current_prompt, provider=provider, model=model,
            temperature=temperature, reasoning=reasoning,
        )
        calls += 1
        (raw_dir / f"{name}.txt").write_text(response, encoding="utf-8")
        messages.append({"role": "assistant", "content": response})
        return response

    def handle_response(raw: str, round_index: int) -> bool:
        nonlocal final_result, latest_query_text
        genes = [gene for gene in extract_check_genes(raw)
                 if gene.upper() not in seen_genes]
        if genes:
            for gene in genes:
                seen_genes.add(gene.upper())
                checked_genes.append(gene)
            query = query_marker_genes(marker_table, genes, cluster=cluster)
            query_frames.append(query)
            query.to_csv(queries_dir / f"round_{round_index:03d}.csv", index=False)
            latest_query_text = query.to_string(index=False)
            return False
        if not query_frames:
            errors.append("Fused mode cannot finalize without at least one marker-query round")
            return True
        final_result = normalize_boost_result(extract_json_object(raw))
        final_result["cluster_id"] = cluster
        final_result["checked_genes"] = list(dict.fromkeys(
            checked_genes + final_result.get("checked_genes", [])
        ))
        return True

    try:
        for round_index in range(1, num_iterations + 1):
            if round_index > 1:
                transcript = "\n\n".join(
                    f"## {message['role'].upper()}\n{message['content']}" for message in messages
                )
                prompt = build_boost_followup_prompt(
                    transcript, latest_query_text, round_index == num_iterations
                )
            raw = request(prompt, f"round_{round_index:03d}")
            if handle_response(raw, round_index):
                break
        if not final_result and not errors and query_frames:
            transcript = "\n\n".join(
                f"## {message['role'].upper()}\n{message['content']}" for message in messages
            )
            prompt = build_boost_followup_prompt(transcript, latest_query_text, True)
            raw = request(prompt, "final")
            if extract_check_genes(raw):
                errors.append("Agent requested additional genes after the final query round")
            else:
                handle_response(raw, num_iterations + 1)
    except Exception as exc:
        errors.append(str(exc))

    usage = _usage_since(usage_start)
    status = "completed" if final_result and not errors else "failed"
    manifest = {
        "cluster": cluster, "mode": "fused", "status": status,
        "provider": provider, "model": model, "species": species,
        "checked_genes": checked_genes, "llm_calls": calls,
        "usage": usage, "execution_time": round(time.monotonic() - started, 3),
        "errors": errors,
    }
    output_dir.joinpath("transcript.md").write_text(
        "\n\n".join(f"## {m['role'].upper()}\n{m['content']}" for m in messages) + "\n",
        encoding="utf-8",
    )
    final_path = output_dir / "final.json"
    if final_result:
        _write_json(final_path, final_result)
    summary_path = write_fused_boost_html_report(
        output_path=output_dir / "summary.html", manifest=manifest,
        messages=messages, result=final_result, errors=errors,
        query_frames=query_frames, top_marker_rows=top_rows,
    )
    _write_json(output_dir / "boost_manifest.json", manifest)
    return {
        "status": status, "final_result": final_result,
        "marker_query_rounds": len(query_frames), "llm_calls": calls,
        "checked_genes": checked_genes, "usage": usage,
        "reported_cost_per_cluster": usage["cost"] if usage["cost"] else None,
        "summary_report_path": str(summary_path),
        "final_json_path": str(final_path) if final_result else None,
        "error_message": "; ".join(errors) if errors else None,
        "output_dir": str(output_dir),
    }


__all__ = ["run_fused_boost"]
