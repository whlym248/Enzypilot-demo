import json
from pathlib import Path

from enzypilot.benchmark import (
    BenchmarkConfig,
    load_manifest,
    ranking_metrics,
    run_benchmark,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"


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
    assert all(Path(path).exists() for path in result.paths.values())
    assert result.summary["external_lipase_pooled"] is False
