"""Reproducible literature position-recovery benchmark."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import pandas as pd
import plotly.express as px

from . import __version__
from .pipeline import RunConfig, run_pipeline
from .scoring import SPECIAL_STRUCTURAL, add_structure_v2_scores


DEFAULT_MANIFEST = (
    Path(__file__).resolve().parents[1] / "benchmarks" / "literature_panel.json"
)


@dataclass
class BenchmarkConfig:
    manifest: str = str(DEFAULT_MANIFEST)
    out_dir: str = "outputs/benchmark"
    data_dir: str = "data/benchmark"
    dssp: str = "auto"


@dataclass
class BenchmarkResult:
    out_dir: str
    paths: dict[str, str]
    rows: list[dict[str, Any]]
    summary: dict[str, Any]


def load_manifest(path: str) -> dict[str, Any]:
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if payload.get("schema_version") != "0.3.0":
        raise ValueError("Benchmark manifest schema_version must be 0.3.0.")
    if not isinstance(payload.get("targets"), list) or not payload["targets"]:
        raise ValueError("Benchmark manifest must contain at least one target.")
    target_ids: set[str] = set()
    for target in payload["targets"]:
        required = {
            "target_id",
            "enzyme",
            "group",
            "pdb",
            "chain",
            "active_site",
            "sources",
            "evidence",
        }
        missing = required - set(target)
        if missing:
            raise ValueError(
                f"Benchmark target missing fields: {sorted(missing)}"
            )
        if target["target_id"] in target_ids:
            raise ValueError(f"Duplicate target_id: {target['target_id']}")
        target_ids.add(target["target_id"])
        source_dois = {source.get("doi") for source in target["sources"]}
        for item in target["evidence"]:
            evidence_required = {
                "mutation",
                "position",
                "experimental_direction",
                "evidence_grade",
                "source_doi",
                "include_primary_metric",
                "numbering_mapping",
                "exclusion_reason",
            }
            evidence_missing = evidence_required - set(item)
            if evidence_missing:
                raise ValueError(
                    f"Evidence for {target['target_id']} missing fields: "
                    f"{sorted(evidence_missing)}"
                )
            if item["source_doi"] not in source_dois:
                raise ValueError(
                    f"Evidence DOI {item['source_doi']!r} is not listed in "
                    f"sources for {target['target_id']}."
                )
            if item["include_primary_metric"] and item["position"] is None:
                raise ValueError(
                    "Primary benchmark evidence must have a mapped position."
                )
    return payload


def _labels(target: dict[str, Any]) -> list[int]:
    return sorted(
        {
            int(item["position"])
            for item in target.get("evidence", [])
            if item.get("include_primary_metric") and item.get("position") is not None
        }
    )


def ranking_metrics(
    ranked_positions: list[int],
    labels: list[int],
    all_rows: list[dict[str, Any]],
) -> dict[str, float | int | None]:
    label_set = set(labels)
    n_candidates = len(ranked_positions)
    ranks = {
        position: index + 1
        for index, position in enumerate(ranked_positions)
        if position in label_set
    }
    metrics: dict[str, float | int | None] = {
        "n_labels": len(labels),
        "n_candidates": n_candidates,
    }
    for cutoff in (5, 10, 20):
        recovered = len(label_set.intersection(ranked_positions[:cutoff]))
        recall = recovered / len(labels) if labels else None
        random_recall = min(cutoff / n_candidates, 1.0) if n_candidates else 0.0
        metrics[f"recall_at_{cutoff}"] = recall
        metrics[f"enrichment_at_{cutoff}"] = (
            recall / random_recall
            if recall is not None and random_recall > 0
            else None
        )

    reciprocal = [1.0 / ranks[position] if position in ranks else 0.0 for position in labels]
    percentiles = [
        ranks[position] / n_candidates
        for position in labels
        if position in ranks and n_candidates
    ]
    metrics["mrr"] = sum(reciprocal) / len(reciprocal) if reciprocal else None
    metrics["mean_rank_percentile"] = (
        sum(percentiles) / len(percentiles) if percentiles else None
    )

    row_by_position = {int(row["residue_number"]): row for row in all_rows}
    protected = sum(
        1
        for position in labels
        if position in row_by_position and not bool(row_by_position[position]["editable"])
    )
    metrics["protection_exclusion_rate"] = (
        protected / len(labels) if labels else None
    )
    return metrics


def _ranked_positions(
    rows: list[dict[str, Any]],
    *,
    eligible_only: bool,
) -> list[int]:
    """Return a deterministic score ranking before or after safety filters."""
    frame = pd.DataFrame(rows)
    if frame.empty:
        return []
    if eligible_only:
        frame = frame[
            frame["editable"].astype(bool)
            & ~frame["residue_name"].str.upper().isin(SPECIAL_STRUCTURAL)
        ]
    ranked = frame.sort_values(
        by=["candidate_score", "min_distance_to_active_site", "residue_number"],
        ascending=[False, False, True],
    )
    return ranked["residue_number"].astype(int).tolist()


def _eligible_labels(
    labels: list[int],
    rows: list[dict[str, Any]],
) -> list[int]:
    row_by_position = {int(row["residue_number"]): row for row in rows}
    return [
        position
        for position in labels
        if position in row_by_position
        and bool(row_by_position[position]["editable"])
        and str(row_by_position[position]["residue_name"]).upper()
        not in SPECIAL_STRUCTURAL
    ]


def _prefixed_metrics(prefix: str, metrics: dict[str, Any]) -> dict[str, Any]:
    names = (
        "recall_at_5",
        "recall_at_10",
        "recall_at_20",
        "mrr",
        "mean_rank_percentile",
    )
    return {f"{prefix}{name}": metrics.get(name) for name in names}


def _layered_metrics(
    labels: list[int],
    rows: list[dict[str, Any]],
) -> dict[str, Any]:
    """Separate scorer quality from the effect of conservative filters."""
    raw_positions = _ranked_positions(rows, eligible_only=False)
    filtered_positions = _ranked_positions(rows, eligible_only=True)
    eligible_labels = _eligible_labels(labels, rows)

    filtered = ranking_metrics(filtered_positions, labels, rows)
    raw = ranking_metrics(raw_positions, labels, rows)
    conditional = ranking_metrics(filtered_positions, eligible_labels, rows)
    eligible_rate = len(eligible_labels) / len(labels) if labels else None
    return {
        **filtered,
        **_prefixed_metrics("raw_", raw),
        **_prefixed_metrics("conditional_", conditional),
        "n_eligible_labels": len(eligible_labels),
        "eligible_label_rate": eligible_rate,
        "safety_conflict_rate": (
            1.0 - eligible_rate if eligible_rate is not None else None
        ),
    }


def _ablation_rows(
    target_id: str,
    labels: list[int],
    all_rows: list[dict[str, Any]],
    objective: str,
) -> list[dict[str, Any]]:
    frame = pd.DataFrame(all_rows)
    if frame.empty:
        return []
    output: list[dict[str, Any]] = []
    for feature in ("distance", "exposure", "rigidity", "safety"):
        rescored = add_structure_v2_scores(
            frame,
            objective=objective,
            disabled_features={feature},
        )
        metrics = _layered_metrics(labels, rescored.to_dict(orient="records"))
        output.append(
            {
                "target_id": target_id,
                "disabled_feature": feature,
                **metrics,
            }
        )
    return output


def _mean_or_none(values: pd.Series) -> float | None:
    available = values.dropna()
    return float(available.mean()) if not available.empty else None


def _report_markdown(
    manifest: dict[str, Any],
    rows: list[dict[str, Any]],
    summary: dict[str, Any],
) -> str:
    lines = [
        "# EnzyPilot Literature Benchmark",
        "",
        "This benchmark measures recovery of literature-reported residue positions.",
        "It does not estimate experimental effect sizes and does not treat unreported",
        "positions as negative labels.",
        "",
        "## Summary",
        "",
        f"- Targets attempted: {summary['targets_attempted']}",
        f"- Successful scoring runs: {summary['successful_runs']}",
        f"- Failed scoring runs: {summary['failed_runs']}",
        f"- Complete run: {summary['complete']}",
        f"- PET-hydrolase macro recall@20: {summary.get('pet_macro_recall_at_20')}",
        f"- PET-hydrolase macro raw recall@20: {summary.get('pet_macro_raw_recall_at_20')}",
        f"- PET-hydrolase macro conditional recall@20: {summary.get('pet_macro_conditional_recall_at_20')}",
        (
            "- PET targets contributing to conditional macro: "
            f"{summary.get('pet_conditional_targets')} / "
            f"{summary.get('pet_targets_scored')}"
        ),
        "- The external RML case is reported separately and is not pooled.",
        "",
        "## Per-target results",
        "",
    ]
    if rows:
        frame = pd.DataFrame(rows)
        columns = [
            "target_id",
            "group",
            "scoring_version",
            "n_labels",
            "raw_recall_at_20",
            "recall_at_5",
            "recall_at_10",
            "recall_at_20",
            "conditional_recall_at_20",
            "safety_conflict_rate",
            "mrr",
            "protection_exclusion_rate",
            "status",
        ]
        table = frame[columns].fillna("")
        lines.append("| " + " | ".join(columns) + " |")
        lines.append("| " + " | ".join("---" for _ in columns) + " |")
        for values in table.itertuples(index=False, name=None):
            lines.append("| " + " | ".join(str(value) for value in values) + " |")
    lines.extend(
        [
            "",
            "## Evidence policy",
            "",
            "- Only records marked `include_primary_metric=true` contribute labels.",
            "- Combination designs and unresolved numbering are retained with exclusion reasons.",
            "- Metrics from different enzymes are not interpreted as a common effect size.",
            "- Raw metrics evaluate the scorer before safety filters.",
            "- Conditional metrics evaluate only literature labels eligible under the configured safeguards.",
            "",
            "## Sources",
            "",
        ]
    )
    for target in manifest["targets"]:
        for source in target.get("sources", []):
            lines.append(
                f"- {target['target_id']}: [{source['title']}]({source['url']}) "
                f"(DOI: {source['doi']})"
            )
    return "\n".join(lines) + "\n"


def run_benchmark(config: BenchmarkConfig) -> BenchmarkResult:
    manifest = load_manifest(config.manifest)
    out_dir = Path(config.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    ablations: list[dict[str, Any]] = []
    for target in manifest["targets"]:
        labels = _labels(target)
        for scoring_version in ("baseline", "structure_v2"):
            run_out = out_dir / "runs" / target["target_id"] / scoring_version
            try:
                result = run_pipeline(
                    RunConfig(
                        pdb=str(target["pdb"]),
                        active_site=str(target["active_site"]),
                        objective=str(target.get("objective", "thermostability")),
                        chain=str(target.get("chain", "A")),
                        enzyme_name=str(target["enzyme"]),
                        max_candidates=10000,
                        out_dir=str(run_out),
                        data_dir=config.data_dir,
                        scoring_version=scoring_version,
                        dssp=config.dssp,
                    )
                )
                metrics = _layered_metrics(labels, result.residues)
                row = {
                    "target_id": target["target_id"],
                    "enzyme": target["enzyme"],
                    "group": target["group"],
                    "scoring_version": scoring_version,
                    "status": "ok" if labels else "no_primary_labels",
                    "error": None,
                    **metrics,
                }
                if scoring_version == "structure_v2" and labels:
                    ablations.extend(
                        _ablation_rows(
                            target_id=target["target_id"],
                            labels=labels,
                            all_rows=result.residues,
                            objective=str(target.get("objective", "thermostability")),
                        )
                    )
            except Exception as exc:
                row = {
                    "target_id": target["target_id"],
                    "enzyme": target["enzyme"],
                    "group": target["group"],
                    "scoring_version": scoring_version,
                    "status": "error",
                    "error": str(exc),
                    "n_labels": len(labels),
                    "n_candidates": 0,
                    **{
                        name: None
                        for name in (
                            "recall_at_5",
                            "recall_at_10",
                            "recall_at_20",
                            "enrichment_at_5",
                            "enrichment_at_10",
                            "enrichment_at_20",
                            "mrr",
                            "mean_rank_percentile",
                            "protection_exclusion_rate",
                            "raw_recall_at_5",
                            "raw_recall_at_10",
                            "raw_recall_at_20",
                            "raw_mrr",
                            "raw_mean_rank_percentile",
                            "conditional_recall_at_5",
                            "conditional_recall_at_10",
                            "conditional_recall_at_20",
                            "conditional_mrr",
                            "conditional_mean_rank_percentile",
                            "n_eligible_labels",
                            "eligible_label_rate",
                            "safety_conflict_rate",
                        )
                    },
                }
            rows.append(row)

    results_frame = pd.DataFrame(rows)
    pet_v2 = results_frame[
        (results_frame["group"] == "pet_hydrolase")
        & (results_frame["scoring_version"] == "structure_v2")
        & (results_frame["status"] == "ok")
    ]
    macro = _mean_or_none(pet_v2["recall_at_20"])
    pet_raw_macro = _mean_or_none(pet_v2["raw_recall_at_20"])
    pet_conditional_macro = _mean_or_none(
        pet_v2["conditional_recall_at_20"]
    )
    failed_runs = int((results_frame["status"] == "error").sum())
    summary = {
        "targets_attempted": len(manifest["targets"]),
        "runs_attempted": len(rows),
        "successful_runs": int((results_frame["status"] != "error").sum()),
        "failed_runs": failed_runs,
        "complete": failed_runs == 0,
        "pet_macro_recall_at_20": macro,
        "pet_macro_raw_recall_at_20": pet_raw_macro,
        "pet_macro_conditional_recall_at_20": pet_conditional_macro,
        "pet_targets_scored": int(len(pet_v2)),
        "pet_conditional_targets": int(
            pet_v2["conditional_recall_at_20"].notna().sum()
        ),
        "external_lipase_pooled": False,
    }

    results_path = out_dir / "benchmark_results.csv"
    ablation_path = out_dir / "ablation_results.csv"
    trace_path = out_dir / "benchmark_trace.json"
    report_path = out_dir / "benchmark_report.md"
    chart_path = out_dir / "baseline_v2_comparison.html"

    results_frame.to_csv(results_path, index=False)
    pd.DataFrame(ablations).to_csv(ablation_path, index=False)
    trace_path.write_text(
        json.dumps(
            {
                "benchmark_version": __version__,
                "config": asdict(config),
                "manifest": manifest,
                "summary": summary,
                "rows": rows,
                "ablations": ablations,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    report_path.write_text(
        _report_markdown(manifest, rows, summary),
        encoding="utf-8",
    )

    chart_frame = results_frame[
        (results_frame["status"] == "ok")
        & results_frame["recall_at_20"].notna()
    ]
    figure = px.bar(
        chart_frame,
        x="target_id",
        y="recall_at_20",
        color="scoring_version",
        barmode="group",
        title="Literature position recovery at top 20",
    )
    figure.write_html(chart_path, include_plotlyjs=True)

    return BenchmarkResult(
        out_dir=str(out_dir),
        paths={
            "results_csv": str(results_path),
            "ablation_csv": str(ablation_path),
            "trace_json": str(trace_path),
            "report": str(report_path),
            "comparison_chart": str(chart_path),
        },
        rows=rows,
        summary=summary,
    )
