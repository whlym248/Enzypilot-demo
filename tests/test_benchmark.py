import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from enzypilot.benchmark import (
    BenchmarkConfig,
    _mean_or_none,
    load_manifest,
    ranking_metrics,
    run_benchmark,
)
from enzypilot.cli import main


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"
REFERENCE_RESULTS = PROJECT_ROOT / "benchmarks" / "reference_results.json"


def test_ranking_metrics_are_deterministic():
    rows = [
        {"residue_number": 10, "editable": True},
        {"residue_number": 20, "editable": False},
    ]
    metrics = ranking_metrics([10, 30, 40], [10, 20], rows)
    assert metrics["recall_at_5"] == 0.5
    assert metrics["mrr"] == 0.5
    assert metrics["protection_exclusion_rate"] == 0.5


def test_manifest_requires_current_schema(tmp_path):
    path = tmp_path / "bad.json"
    path.write_text('{"schema_version":"old","targets":[]}', encoding="utf-8")
    try:
        load_manifest(str(path))
    except ValueError as exc:
        assert "0.3.0" in str(exc)
    else:
        raise AssertionError("old schema should fail")


def test_reference_snapshot_covers_manifest_and_both_models():
    manifest = load_manifest(str(PROJECT_ROOT / "benchmarks" / "literature_panel.json"))
    reference = json.loads(REFERENCE_RESULTS.read_text(encoding="utf-8"))
    expected = {target["target_id"] for target in manifest["targets"]}
    assert reference["summary"]["complete"] is True
    assert reference["summary"]["failed_runs"] == 0
    assert len(reference["rows"]) == len(expected) * 2
    assert {row["target_id"] for row in reference["rows"]} == expected
    assert {row["scoring_version"] for row in reference["rows"]} == {
        "baseline",
        "structure_v2",
    }


def test_small_benchmark_writes_all_artifacts(tmp_path):
    manifest = {
        "schema_version": "0.3.0",
        "targets": [
            {
                "target_id": "petase_local",
                "enzyme": "PETase",
                "group": "pet_hydrolase",
                "pdb": str(DEMO_PDB),
                "chain": "A",
                "active_site": "SER160,ASP206,HIS237",
                "objective": "thermostability",
                "sources": [
                    {
                        "doi": "test",
                        "url": "https://example.invalid",
                        "title": "Test fixture"
                    }
                ],
                "evidence": [
                    {
                        "mutation": "S175X",
                        "position": 175,
                        "experimental_direction": "fixture",
                        "evidence_grade": "test",
                        "source_doi": "test",
                        "include_primary_metric": True,
                        "numbering_mapping": "local",
                        "exclusion_reason": None
                    }
                ]
            }
        ]
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    result = run_benchmark(
        BenchmarkConfig(
            manifest=str(manifest_path),
            out_dir=str(tmp_path / "benchmark"),
            data_dir=str(tmp_path / "data"),
            dssp="off",
        )
    )
    assert len(result.rows) == 2
    assert all(row["status"] == "ok" for row in result.rows)
    assert result.summary["failed_runs"] == 0
    assert result.summary["complete"] is True
    assert result.summary["pet_targets_scored"] == 1
    assert result.summary["pet_conditional_targets"] == 1
    assert all(Path(path).exists() for path in result.paths.values())
    assert result.summary["external_lipase_pooled"] is False


def test_layered_metrics_separate_raw_rank_and_safety_filter():
    rows = [
        {
            "residue_number": 10,
            "residue_name": "ALA",
            "editable": False,
            "candidate_score": 0.9,
            "min_distance_to_active_site": 2.0,
        },
        {
            "residue_number": 20,
            "residue_name": "SER",
            "editable": True,
            "candidate_score": 0.8,
            "min_distance_to_active_site": 20.0,
        },
    ]
    from enzypilot.benchmark import _layered_metrics

    metrics = _layered_metrics([10, 20], rows)
    assert metrics["raw_recall_at_5"] == 1.0
    assert metrics["recall_at_5"] == 0.5
    assert metrics["conditional_recall_at_5"] == 1.0
    assert metrics["safety_conflict_rate"] == 0.5


def test_macro_mean_returns_none_when_every_value_is_missing():
    assert _mean_or_none(pd.Series([None, float("nan")])) is None


def test_benchmark_cli_returns_nonzero_for_partial_failure(monkeypatch, capsys):
    failed = SimpleNamespace(
        out_dir="benchmark-output",
        paths={"results_csv": "benchmark_results.csv"},
        summary={
            "pet_macro_recall_at_20": None,
            "failed_runs": 1,
        },
    )
    monkeypatch.setattr("enzypilot.cli.run_benchmark", lambda _: failed)
    assert main(["benchmark", "--dssp", "off"]) == 1
    assert "1 benchmark run(s) failed" in capsys.readouterr().err
