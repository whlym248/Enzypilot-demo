from pathlib import Path

from enzypilot.denovo.adapters import (
    AdapterPlan,
    ProteinMPNNAdapter,
    RFdiffusionAdapter,
    ValidationAdapter,
)
from enzypilot.denovo.configs import ScaffoldLengthRange
from enzypilot.residue_input import parse_residue_list


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"


def _motif():
    return parse_residue_list("SER160,ASP206,HIS237")


def test_rfdiffusion_adapter_plan_writes_yaml(tmp_path):
    plan = RFdiffusionAdapter().plan(
        motif_pdb_path=str(DEMO_PDB),
        motif_residues=_motif(),
        chain="A",
        scaffold_length=ScaffoldLengthRange(120, 180),
        num_designs=4,
        objective="enzyme_scaffold",
        out_dir=tmp_path,
        dry_run=True,
    )
    assert isinstance(plan, AdapterPlan)
    assert plan.adapter == "rfdiffusion"
    assert plan.executed is False, "dry-run must never report executed=True"
    assert plan.execution_skipped_reason
    assert Path(plan.config_path).exists()
    text = Path(plan.config_path).read_text(encoding="utf-8")
    assert "input_pdb" in text and "num_designs" in text


def test_rfdiffusion_adapter_command_plan_uses_hydra_overrides(tmp_path):
    plan = RFdiffusionAdapter().plan(
        motif_pdb_path=str(DEMO_PDB),
        motif_residues=_motif(),
        chain="A",
        scaffold_length=ScaffoldLengthRange(120, 180),
        num_designs=4,
        objective="enzyme_scaffold",
        out_dir=tmp_path,
        dry_run=True,
    )
    joined = " ".join(plan.command)
    assert "inference.input_pdb=" in joined
    assert "inference.output_prefix=" in joined
    assert "num_designs=4" in joined
    assert "--config-name=base" in joined
    assert "contigmap.contigs=[" in joined
    assert "inference.ckpt_override_path=models/ActiveSite_ckpt.pt" in joined


def test_proteinmpnn_adapter_writes_json_and_marks_unexecuted(tmp_path):
    plan = ProteinMPNNAdapter().plan(
        motif_residues=_motif(),
        chain="A",
        num_seq_per_backbone=2,
        objective="enzyme_scaffold",
        out_dir=tmp_path,
        dry_run=True,
    )
    assert plan.executed is False
    assert Path(plan.config_path).exists()
    text = Path(plan.config_path).read_text(encoding="utf-8")
    assert "source_motif" in text
    assert "160" in text and "206" in text and "237" in text
    assert plan.contract_status == "blocked_on_rfdiffusion_residue_mapping"
    joined = " ".join(plan.command)
    assert "--jsonl_path=" in joined
    assert "--chain_id_jsonl=" in joined
    assert "--fixed_positions_jsonl=" in joined


def test_validation_adapter_writes_markdown(tmp_path):
    plan = ValidationAdapter().plan(out_dir=tmp_path, dry_run=True)
    assert plan.executed is False
    assert Path(plan.config_path).exists()
    text = Path(plan.config_path).read_text(encoding="utf-8")
    assert "ColabFold" in text
    assert "Wet-lab" in text


def test_adapter_status_when_tool_not_installed_does_not_lie(monkeypatch):
    monkeypatch.setattr(
        "enzypilot.denovo.adapters._which",
        lambda _: None,
    )
    status = RFdiffusionAdapter().detect()
    assert status.available is False
    assert status.notes


def test_adapter_status_when_tool_found_records_path(monkeypatch):
    monkeypatch.setattr(
        "enzypilot.denovo.adapters._which",
        lambda name: "/fake/path/" + name,
    )
    status = RFdiffusionAdapter().detect()
    assert status.available is True
    assert status.executable in RFdiffusionAdapter.executable_candidates


def test_adapter_plan_to_dict_round_trip(tmp_path):
    plan = ProteinMPNNAdapter().plan(
        motif_residues=_motif(),
        chain="A",
        num_seq_per_backbone=1,
        objective="enzyme_scaffold",
        out_dir=tmp_path,
        dry_run=True,
    )
    d = plan.to_dict()
    assert d["executed"] is False
    assert d["adapter"] == "proteinmpnn"
    assert "status" in d
    assert "command_plan" in d


def test_dry_run_refuses_execution_even_when_tool_found_on_path(monkeypatch, tmp_path):
    """The honesty contract: dry-run never lies, even if RFdiffusion is installed."""
    monkeypatch.setattr(
        "enzypilot.denovo.adapters._which",
        lambda name: "/fake/bin/" + name,
    )
    plan = RFdiffusionAdapter().plan(
        motif_pdb_path=str(DEMO_PDB),
        motif_residues=_motif(),
        chain="A",
        scaffold_length=ScaffoldLengthRange(120, 180),
        num_designs=2,
        objective="enzyme_scaffold",
        out_dir=tmp_path,
        dry_run=True,
    )
    assert plan.status.available is True
    assert plan.executed is False
    assert plan.execution_skipped_reason
    assert "dry-run" in plan.execution_skipped_reason.lower()


def test_status_executable_is_none_when_tool_missing(monkeypatch):
    monkeypatch.setattr("enzypilot.denovo.adapters._which", lambda _: None)
    status = ProteinMPNNAdapter().detect()
    assert status.available is False
    assert status.executable is None
