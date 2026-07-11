import json
from pathlib import Path

import pytest

from enzypilot.cli import main
from enzypilot.pipeline import RunConfig, run_pipeline


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"


pytestmark = pytest.mark.skipif(
    not DEMO_PDB.exists(),
    reason="Local 5xjh.pdb required for CLI/pipeline smoke tests.",
)


def test_pipeline_run_creates_all_artifacts(tmp_path):
    out_dir = tmp_path / "pipeline_run"
    config = RunConfig(
        pdb=str(DEMO_PDB),
        active_site="SER160,ASP206,HIS237",
        objective="thermostability",
        enzyme_name="PETase",
        out_dir=str(out_dir),
        data_dir=str(tmp_path / "data"),
        max_candidates=5,
    )
    result = run_pipeline(config)

    for label in ("candidate_csv", "design_report", "trace_json", "limitations"):
        assert Path(result.paths[label]).exists(), f"missing artefact: {label}"

    candidate_labels = [
        row["residue_label"] for row in result.candidates
    ]
    assert "SER160" not in candidate_labels
    assert "ASP206" not in candidate_labels
    assert "HIS237" not in candidate_labels


def test_pipeline_general_objective_works(tmp_path):
    out_dir = tmp_path / "general_run"
    config = RunConfig(
        pdb=str(DEMO_PDB),
        active_site="160,206,237",
        objective="general",
        enzyme_name="example",
        out_dir=str(out_dir),
        data_dir=str(tmp_path / "data"),
        max_candidates=3,
    )
    result = run_pipeline(config)
    assert Path(result.paths["trace_json"]).exists()
    assert result.summary["objective"] == "general"


def test_run_config_rejects_unknown_objective():
    with pytest.raises(ValueError, match="objective must be one of"):
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            objective="thermostabilty",
        )


def test_baseline_pipeline_writes_report_with_missing_v2_features(tmp_path):
    result = run_pipeline(
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            scoring_version="baseline",
            dssp="off",
            out_dir=str(tmp_path / "baseline"),
        )
    )
    report = Path(result.paths["design_report"]).read_text(encoding="utf-8")
    assert result.candidates
    assert "Candidate Regions for Further Validation" in report
    assert "Required Validation Plan" in report
    assert "Only wet-lab evidence" in report
    assert Path(result.paths["candidate_csv"]).exists()


def test_pipeline_writes_limitations_with_honest_language(tmp_path):
    out_dir = tmp_path / "limit_run"
    config = RunConfig(
        pdb=str(DEMO_PDB),
        active_site="SER160,ASP206,HIS237",
        objective="thermostability",
        enzyme_name="PETase",
        out_dir=str(out_dir),
        data_dir=str(tmp_path / "data"),
        max_candidates=4,
    )
    result = run_pipeline(config)
    text = Path(result.paths["limitations"]).read_text(encoding="utf-8")
    lower = text.lower()
    assert "validated thermostability" in lower
    assert "wet-lab" in lower
    assert "rfdiffusion" in lower
    assert "proteinmpnn" in lower


def test_pipeline_trace_records_thresholds(tmp_path):
    out_dir = tmp_path / "trace_run"
    config = RunConfig(
        pdb=str(DEMO_PDB),
        active_site="SER160,ASP206,HIS237",
        objective="activity_preservation",
        enzyme_name="PETase",
        out_dir=str(out_dir),
        data_dir=str(tmp_path / "data"),
        max_candidates=4,
    )
    result = run_pipeline(config)
    trace = json.loads(Path(result.paths["trace_json"]).read_text(encoding="utf-8"))
    assert "thresholds" in trace
    assert trace["thresholds"]["protect_radius"] > 0
    assert trace["objective_profile"]["name"] == "activity_preservation"


def test_cli_smoke(tmp_path, capsys):
    out_dir = tmp_path / "cli_run"
    exit_code = main(
        [
            "run",
            "--pdb", str(DEMO_PDB),
            "--active-site", "SER160,ASP206,HIS237",
            "--objective", "thermostability",
            "--enzyme-name", "PETase",
            "--out-dir", str(out_dir),
            "--max-candidates", "3",
            "--data-dir", str(tmp_path / "data"),
        ]
    )
    assert exit_code == 0
    captured = capsys.readouterr().out
    assert "EnzyPilot run complete" in captured
    assert (out_dir / "candidate_mutations.csv").exists()
    assert (out_dir / "design_report.md").exists()
    assert (out_dir / "trace.json").exists()
    assert (out_dir / "limitations.md").exists()


def test_cli_unknown_objective_exits_nonzero(tmp_path):
    with pytest.raises(SystemExit):
        main(
            [
                "run",
                "--pdb", str(DEMO_PDB),
                "--active-site", "SER160,ASP206,HIS237",
                "--objective", "foobar",
                "--out-dir", str(tmp_path / "x"),
            ]
        )


def test_pipeline_rejects_empty_active_site(tmp_path):
    with pytest.raises(ValueError):
        run_pipeline(
            RunConfig(
                pdb=str(DEMO_PDB),
                active_site="",
                objective="thermostability",
                out_dir=str(tmp_path / "x"),
                data_dir=str(tmp_path / "data"),
            )
        )


def test_pipeline_rejects_bad_pdb_id_format(tmp_path):
    with pytest.raises(ValueError):
        run_pipeline(
            RunConfig(
                pdb="XYZ",  # 3 chars, not a local file, not a 4-char ID
                active_site="SER160",
                objective="thermostability",
                out_dir=str(tmp_path / "x"),
                data_dir=str(tmp_path / "data"),
            )
        )


def test_pipeline_missing_chain_raises(tmp_path):
    with pytest.raises(ValueError):
        run_pipeline(
            RunConfig(
                pdb=str(DEMO_PDB),
                active_site="SER160,ASP206,HIS237",
                objective="thermostability",
                chain="Z",
                out_dir=str(tmp_path / "x"),
                data_dir=str(tmp_path / "data"),
            )
        )


def test_pipeline_missing_active_site_residue_raises(tmp_path):
    with pytest.raises(ValueError) as exc:
        run_pipeline(
            RunConfig(
                pdb=str(DEMO_PDB),
                active_site="SER160,ASP206,HIS237,VAL9999",
                objective="thermostability",
                out_dir=str(tmp_path / "x"),
                data_dir=str(tmp_path / "data"),
            )
        )
    assert "9999" in str(exc.value)


def test_pipeline_is_deterministic(tmp_path):
    args = dict(
        pdb=str(DEMO_PDB),
        active_site="SER160,ASP206,HIS237",
        objective="thermostability",
        enzyme_name="PETase",
        data_dir=str(tmp_path / "data"),
        max_candidates=6,
    )
    a = run_pipeline(RunConfig(out_dir=str(tmp_path / "a"), **args))
    b = run_pipeline(RunConfig(out_dir=str(tmp_path / "b"), **args))
    labels_a = [c["residue_label"] for c in a.candidates]
    labels_b = [c["residue_label"] for c in b.candidates]
    assert labels_a == labels_b
    scores_a = [c["candidate_score"] for c in a.candidates]
    scores_b = [c["candidate_score"] for c in b.candidates]
    assert scores_a == scores_b


def test_cli_protect_and_caution_radius_overrides_applied(tmp_path):
    out_dir = tmp_path / "override_run"
    main(
        [
            "run",
            "--pdb", str(DEMO_PDB),
            "--active-site", "SER160,ASP206,HIS237",
            "--objective", "thermostability",
            "--protect-radius", "12.0",
            "--caution-radius", "20.0",
            "--out-dir", str(out_dir),
            "--max-candidates", "3",
            "--data-dir", str(tmp_path / "data"),
        ]
    )
    trace = json.loads((out_dir / "trace.json").read_text(encoding="utf-8"))
    assert trace["thresholds"]["protect_radius"] == 12.0
    assert trace["thresholds"]["caution_radius"] == 20.0


def test_pipeline_candidates_use_native_python_types(tmp_path):
    result = run_pipeline(
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            objective="thermostability",
            out_dir=str(tmp_path / "x"),
            data_dir=str(tmp_path / "data"),
            max_candidates=3,
        )
    )
    rec = result.candidates[0]
    assert type(rec["residue_number"]) is int
    assert type(rec["candidate_score"]) is float
    assert type(rec["editable"]) is bool


def test_max_candidates_zero_yields_empty_list(tmp_path):
    result = run_pipeline(
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            objective="thermostability",
            out_dir=str(tmp_path / "x"),
            data_dir=str(tmp_path / "data"),
            max_candidates=0,
        )
    )
    assert result.candidates == []
    assert (Path(result.paths["candidate_csv"]).exists())


def test_trace_json_round_trips_full_schema(tmp_path):
    result = run_pipeline(
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            objective="thermostability",
            out_dir=str(tmp_path / "x"),
            data_dir=str(tmp_path / "data"),
            max_candidates=3,
        )
    )
    trace = json.loads(Path(result.paths["trace_json"]).read_text(encoding="utf-8"))
    for key in ("pipeline_version", "config", "thresholds", "candidate_residue_labels", "warnings", "summary"):
        assert key in trace, f"missing trace key: {key}"


def test_run_config_validation_rejects_bad_inputs():
    with pytest.raises(ValueError):
        RunConfig(pdb="x", active_site="SER1", max_candidates=-1)
    with pytest.raises(ValueError):
        RunConfig(pdb="x", active_site="SER1", protect_radius=5, caution_radius=3)
    with pytest.raises(ValueError):
        RunConfig(pdb="x", active_site="SER1", distance_scale=0)
