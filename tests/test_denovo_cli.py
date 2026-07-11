import json
from pathlib import Path

import pytest

from enzypilot.cli import main
from enzypilot.denovo import DenovoConfig, run_denovo


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"


pytestmark = pytest.mark.skipif(
    not DEMO_PDB.exists(),
    reason="Local 5xjh.pdb required for de novo CLI smoke tests.",
)


def test_denovo_run_creates_all_artifacts(tmp_path):
    out_dir = tmp_path / "denovo_run"
    result = run_denovo(
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160,ASP206,HIS237",
            objective="enzyme_scaffold",
            enzyme_name="PETase",
            out_dir=str(out_dir),
            num_designs=4,
            num_seq_per_backbone=2,
        )
    )
    for label in (
        "protocol",
        "rfdiffusion_config",
        "proteinmpnn_plan",
        "validation_plan",
        "trace",
        "limitations",
    ):
        assert Path(result.paths[label]).exists(), f"missing artefact: {label}"


def test_denovo_dry_run_never_marks_executed(tmp_path):
    out_dir = tmp_path / "denovo_exec"
    result = run_denovo(
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160,ASP206,HIS237",
            objective="enzyme_scaffold",
            out_dir=str(out_dir),
            num_designs=2,
            num_seq_per_backbone=1,
        )
    )
    assert result.rfdiffusion["executed"] is False
    assert result.proteinmpnn["executed"] is False
    assert result.validation["executed"] is False


def test_denovo_limitations_text_is_honest(tmp_path):
    out_dir = tmp_path / "denovo_limits"
    result = run_denovo(
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160,ASP206,HIS237",
            objective="enzyme_scaffold",
            out_dir=str(out_dir),
            num_designs=2,
            num_seq_per_backbone=1,
        )
    )
    text = Path(result.paths["limitations"]).read_text(encoding="utf-8")
    lower = text.lower()
    assert "trained protein-design model" in lower
    assert "rfdiffusion" in lower and "proteinmpnn" in lower
    assert "no external tool was invoked" in lower or "dry-run" in lower
    for banned in (
        "successful design",
        "designed protein",
        "validated structure",
        "predicted kcat",
    ):
        assert banned not in lower


def test_denovo_protocol_md_marks_steps_unexecuted(tmp_path):
    out_dir = tmp_path / "denovo_protocol"
    result = run_denovo(
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160,ASP206,HIS237",
            objective="enzyme_scaffold",
            out_dir=str(out_dir),
            num_designs=2,
            num_seq_per_backbone=1,
        )
    )
    text = Path(result.paths["protocol"]).read_text(encoding="utf-8")
    assert "Executed by this run: **NO**" in text
    assert "planned protocol" in text.lower()


def test_denovo_trace_records_dry_run_and_tool_availability(tmp_path):
    out_dir = tmp_path / "denovo_trace"
    result = run_denovo(
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160,ASP206,HIS237",
            objective="enzyme_scaffold",
            out_dir=str(out_dir),
            num_designs=2,
            num_seq_per_backbone=1,
        )
    )
    trace = json.loads(Path(result.paths["trace"]).read_text(encoding="utf-8"))
    assert trace["config"]["dry_run"] is True
    assert "rfdiffusion" in trace and trace["rfdiffusion"]["executed"] is False
    assert "proteinmpnn" in trace and trace["proteinmpnn"]["executed"] is False
    assert "validation" in trace and trace["validation"]["executed"] is False


def test_denovo_rejects_missing_motif_pdb(tmp_path):
    with pytest.raises(FileNotFoundError):
        run_denovo(
            DenovoConfig(
                motif_pdb=str(tmp_path / "missing.pdb"),
                motif_residues="SER160",
                objective="enzyme_scaffold",
                out_dir=str(tmp_path / "x"),
            )
        )


def test_denovo_rejects_unknown_objective(tmp_path):
    with pytest.raises(ValueError):
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160",
            objective="not-a-real-objective",
            out_dir=str(tmp_path / "x"),
        )


def test_denovo_rejects_execute_mode(tmp_path):
    with pytest.raises(ValueError, match="dry_run must remain true"):
        DenovoConfig(
            motif_pdb=str(DEMO_PDB),
            motif_residues="SER160",
            dry_run=False,
            out_dir=str(tmp_path / "x"),
        )


def test_denovo_rejects_empty_motif_residues(tmp_path):
    out_dir = tmp_path / "empty_motif"
    with pytest.raises(ValueError):
        run_denovo(
            DenovoConfig(
                motif_pdb=str(DEMO_PDB),
                motif_residues="",
                objective="enzyme_scaffold",
                out_dir=str(out_dir),
            )
        )


def test_denovo_rejects_missing_or_mismatched_motif_before_output(tmp_path):
    for motif in ("SER999", "ALA160"):
        out_dir = tmp_path / motif
        with pytest.raises(ValueError):
            run_denovo(
                DenovoConfig(
                    motif_pdb=str(DEMO_PDB),
                    motif_residues=motif,
                    out_dir=str(out_dir),
                )
            )
        assert not out_dir.exists()


def test_denovo_cli_smoke(tmp_path, capsys):
    out_dir = tmp_path / "denovo_cli"
    exit_code = main(
        [
            "run-denovo",
            "--motif-pdb", str(DEMO_PDB),
            "--motif-residues", "SER160,ASP206,HIS237",
            "--objective", "enzyme_scaffold",
            "--enzyme-name", "PETase",
            "--num-designs", "2",
            "--num-seq-per-backbone", "1",
            "--out-dir", str(out_dir),
            "--dry-run",
        ]
    )
    assert exit_code == 0
    captured = capsys.readouterr().out
    assert "EnzyPilot-DeNovo dry-run complete" in captured
    for fname in (
        "denovo_protocol.md",
        "rfdiffusion_config.yaml",
        "proteinmpnn_plan.json",
        "validation_plan.md",
        "trace.json",
        "limitations.md",
    ):
        assert (out_dir / fname).exists(), f"missing {fname}"


def test_denovo_trace_is_deterministic(tmp_path):
    out_a = tmp_path / "a"
    out_b = tmp_path / "b"
    args = dict(
        motif_pdb=str(DEMO_PDB),
        motif_residues="SER160,ASP206,HIS237",
        objective="enzyme_scaffold",
        enzyme_name="PETase",
        num_designs=2,
        num_seq_per_backbone=1,
    )
    ra = run_denovo(DenovoConfig(out_dir=str(out_a), **args))
    rb = run_denovo(DenovoConfig(out_dir=str(out_b), **args))
    a_text = Path(ra.paths["rfdiffusion_config"]).read_text(encoding="utf-8")
    b_text = Path(rb.paths["rfdiffusion_config"]).read_text(encoding="utf-8")
    assert a_text == b_text
