"""End-to-end de novo protocol generation.

A run produces only planning artefacts. External execution is deliberately
rejected until the generated-backbone residue-mapping step is implemented and
the adapter contracts are validated against pinned upstream tool releases.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any

from .. import __version__
from ..residue_input import parse_residue_list
from ..structure import validate_residue_references
from src.pdb_analyzer import load_structure
from .adapters import (
    AdapterPlan,
    ProteinMPNNAdapter,
    RFdiffusionAdapter,
    ValidationAdapter,
    render_command,
)
from .configs import ScaffoldLengthRange
from .validation import build_denovo_limitations


VALID_DENOVO_OBJECTIVES = (
    "enzyme_scaffold",
    "binder_scaffold",
    "stable_scaffold",
    "general",
)


@dataclass
class DenovoConfig:
    motif_pdb: str
    motif_residues: str
    objective: str = "enzyme_scaffold"
    chain: str = "A"
    enzyme_name: str = "user motif"
    scaffold_length: str = "120-180"
    num_designs: int = 8
    num_seq_per_backbone: int = 4
    flank_residues: int = 20
    temperature: float = 0.1
    dry_run: bool = True
    out_dir: str | None = None

    def __post_init__(self) -> None:
        if self.num_designs <= 0:
            raise ValueError(f"num_designs must be > 0, got {self.num_designs}")
        if self.num_seq_per_backbone <= 0:
            raise ValueError(
                f"num_seq_per_backbone must be > 0, got {self.num_seq_per_backbone}"
            )
        if self.flank_residues <= 0:
            raise ValueError(f"flank_residues must be > 0, got {self.flank_residues}")
        if not (0 < self.temperature <= 1.0):
            raise ValueError(
                f"temperature must be in (0, 1], got {self.temperature}"
            )
        if self.objective.strip().lower() not in VALID_DENOVO_OBJECTIVES:
            raise ValueError(
                f"objective must be one of {VALID_DENOVO_OBJECTIVES}, "
                f"got {self.objective!r}"
            )
        # validate scaffold length string early
        ScaffoldLengthRange.from_string(self.scaffold_length)
        if not self.dry_run:
            raise ValueError(
                "External execution is not implemented; dry_run must remain true."
            )


@dataclass
class DenovoResult:
    out_dir: str
    paths: dict[str, str]
    rfdiffusion: dict[str, Any]
    proteinmpnn: dict[str, Any]
    validation: dict[str, Any]
    summary: dict[str, Any]
    warnings: list[str] = field(default_factory=list)


def _build_protocol_markdown(
    config: DenovoConfig,
    motif_residue_labels: list[str],
    pdb_source: str,
    rfd_plan: AdapterPlan,
    mpnn_plan: AdapterPlan,
    val_plan: AdapterPlan,
) -> str:
    rfd_command = render_command(rfd_plan.command)
    mpnn_command = render_command(mpnn_plan.command)

    rfd_state = "available on PATH" if rfd_plan.status.available else "NOT found on PATH"
    mpnn_state = "available on PATH" if mpnn_plan.status.available else "NOT found on PATH"

    lines = [
        "# EnzyPilot-DeNovo Protocol",
        "",
        "_This document is a **planned protocol**. No external de novo tool was",
        "executed by this run._",
        "",
        "## Inputs",
        "",
        f"- Motif PDB: `{config.motif_pdb}` ({pdb_source})",
        f"- Chain analysed: `{config.chain}`",
        f"- Motif residues: {', '.join(motif_residue_labels) if motif_residue_labels else '_none_'}",
        f"- Objective: **{config.objective}**",
        f"- Scaffold length: **{config.scaffold_length}** residues",
        f"- Number of backbones requested: **{config.num_designs}**",
        f"- Sequences per backbone: **{config.num_seq_per_backbone}**",
        f"- Run mode: **{'dry-run' if config.dry_run else 'execute'}**",
        "",
        "## Step 1 — Motif-scaffold backbone generation (RFdiffusion-style)",
        "",
        f"- Tool: `{rfd_plan.status.executable or 'run_inference.py'}` — {rfd_state}",
        f"- Config file: `{rfd_plan.config_path}`",
        "- Planned command:",
        "",
        "  ```bash",
        f"  {rfd_command}",
        "  ```",
        "",
        f"- Executed by this run: **{'YES' if rfd_plan.executed else 'NO'}**",
        f"- Contract status: `{rfd_plan.contract_status}`",
        f"- Skipped because: {rfd_plan.execution_skipped_reason or 'n/a'}",
        "",
        "## Step 2 — Sequence design over motif-fixed backbones (ProteinMPNN-style)",
        "",
        f"- Tool: `{mpnn_plan.status.executable or 'protein_mpnn_run.py'}` — {mpnn_state}",
        f"- Plan file: `{mpnn_plan.config_path}`",
        "- Command template (blocked until residue mapping is complete):",
        "",
        "  ```bash",
        f"  {mpnn_command}",
        "  ```",
        "",
        f"- Executed by this run: **{'YES' if mpnn_plan.executed else 'NO'}**",
        f"- Contract status: `{mpnn_plan.contract_status}`",
        f"- Skipped because: {mpnn_plan.execution_skipped_reason or 'n/a'}",
        "",
        "## Step 3 — Validation plan",
        "",
        f"- Plan file: `{val_plan.config_path}`",
        "- See `validation_plan.md` for the recommended order (ColabFold / FoldX / Rosetta / docking / MD / wet-lab).",
        f"- Executed by this run: **{'YES' if val_plan.executed else 'NO'}**",
        f"- Skipped because: {val_plan.execution_skipped_reason or 'n/a'}",
        "",
        "## Honest framing",
        "",
        "- No protein backbone, sequence, structure, or wet-lab outcome is produced by this run.",
        "- The commands above are **plans**, not records of execution.",
        "- See `limitations.md` for the full statement.",
    ]
    return "\n".join(lines) + "\n"


def _resolve_motif_pdb(motif_pdb_arg: str) -> tuple[str, str]:
    """Return (resolved_path, source_label).

    A local file is preferred. We do NOT auto-download here because de novo
    runs deserve an explicit motif file the user has inspected. If only a
    PDB ID is given, the user should run the mutation pipeline first or
    provide a local file.
    """
    candidate = Path(motif_pdb_arg)
    if candidate.exists() and candidate.is_file():
        return str(candidate), f"local file: {candidate.name}"
    raise FileNotFoundError(
        f"--motif-pdb must be an existing local .pdb file (got {motif_pdb_arg!r}). "
        "Provide a local file you have inspected; the de novo mode does not auto-download."
    )


def run_denovo(config: DenovoConfig) -> DenovoResult:
    """Generate a deterministic de novo protocol from a motif + residue list.

    No external tool is invoked in dry-run mode. The function writes a set
    of planning artefacts into the output directory and returns a
    structured result describing each step.
    """
    motif_pdb_path, pdb_source = _resolve_motif_pdb(config.motif_pdb)
    motif_residues = parse_residue_list(config.motif_residues)
    if not motif_residues:
        raise ValueError(
            "No motif residues parsed from --motif-residues input."
        )
    scaffold_range = ScaffoldLengthRange.from_string(config.scaffold_length)
    structure = load_structure(motif_pdb_path)
    _, resolved_motif = validate_residue_references(
        structure=structure,
        chain_id=config.chain,
        requested=motif_residues,
    )
    motif_residues = [
        {
            "name": item.name,
            "number": item.number,
            "insertion_code": item.insertion_code,
            "label": item.label,
        }
        for item in resolved_motif
    ]
    if any(str(item["insertion_code"]) for item in motif_residues):
        raise ValueError(
            "De novo planning does not yet support motif insertion codes because "
            "RFdiffusion-to-ProteinMPNN residue mapping would be ambiguous."
        )

    if config.out_dir:
        out_dir = Path(config.out_dir)
    else:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        out_dir = Path("outputs") / f"denovo_{timestamp}"
    out_dir.mkdir(parents=True, exist_ok=True)

    rfd_adapter = RFdiffusionAdapter()
    mpnn_adapter = ProteinMPNNAdapter()
    val_adapter = ValidationAdapter()

    rfd_plan = rfd_adapter.plan(
        motif_pdb_path=motif_pdb_path,
        motif_residues=motif_residues,
        chain=config.chain,
        scaffold_length=scaffold_range,
        num_designs=config.num_designs,
        objective=config.objective,
        out_dir=out_dir,
        dry_run=config.dry_run,
        flank_residues=config.flank_residues,
    )
    mpnn_plan = mpnn_adapter.plan(
        motif_residues=motif_residues,
        chain=config.chain,
        num_seq_per_backbone=config.num_seq_per_backbone,
        objective=config.objective,
        out_dir=out_dir,
        dry_run=config.dry_run,
        temperature=config.temperature,
    )
    val_plan = val_adapter.plan(
        out_dir=out_dir,
        dry_run=config.dry_run,
    )

    motif_residue_labels = [
        f"{(r['name'] or 'RES')}{int(r['number'])}"
        for r in motif_residues
    ]

    protocol_md_path = out_dir / "denovo_protocol.md"
    protocol_md_path.write_text(
        _build_protocol_markdown(
            config=config,
            motif_residue_labels=motif_residue_labels,
            pdb_source=pdb_source,
            rfd_plan=rfd_plan,
            mpnn_plan=mpnn_plan,
            val_plan=val_plan,
        ),
        encoding="utf-8",
    )

    limitations_path = out_dir / "limitations.md"
    limitations_path.write_text(
        build_denovo_limitations(
            enzyme_name=config.enzyme_name,
            objective=config.objective,
            motif_pdb_source=pdb_source,
            n_motif_residues=len(motif_residues),
            dry_run=config.dry_run,
            rfdiffusion_available=rfd_plan.status.available,
            proteinmpnn_available=mpnn_plan.status.available,
        ),
        encoding="utf-8",
    )

    summary = {
        "enzyme": config.enzyme_name,
        "objective": config.objective,
        "motif_pdb_source": pdb_source,
        "motif_residue_labels": motif_residue_labels,
        "scaffold_length": config.scaffold_length,
        "num_designs": config.num_designs,
        "num_seq_per_backbone": config.num_seq_per_backbone,
        "dry_run": config.dry_run,
        "rfdiffusion_available": rfd_plan.status.available,
        "proteinmpnn_available": mpnn_plan.status.available,
        "proteinmpnn_contract_status": mpnn_plan.contract_status,
    }

    warnings = [
        "Dry-run mode: no external tool was invoked.",
        "Generated YAML/JSON configs are planning artefacts; adapt to your installed tool versions.",
        "ProteinMPNN remains blocked until RFdiffusion output residue mappings are parsed.",
        "No protein backbone, sequence, structure, or wet-lab outcome is produced by this run.",
    ]
    if not rfd_plan.status.available:
        warnings.append(
            "RFdiffusion was NOT detected on PATH. The YAML config is still written for record."
        )
    if not mpnn_plan.status.available:
        warnings.append(
            "ProteinMPNN was NOT detected on PATH. The JSON plan is still written for record."
        )

    trace = {
        "pipeline_version": f"enzypilot-denovo-{__version__}",
        "config": asdict(config),
        "motif_residues": motif_residues,
        "summary": summary,
        "warnings": warnings,
        "rfdiffusion": rfd_plan.to_dict(),
        "proteinmpnn": mpnn_plan.to_dict(),
        "validation": val_plan.to_dict(),
    }
    trace_path = out_dir / "trace.json"
    trace_path.write_text(
        json.dumps(trace, indent=2, default=str),
        encoding="utf-8",
    )

    return DenovoResult(
        out_dir=str(out_dir),
        paths={
            "protocol": str(protocol_md_path),
            "rfdiffusion_config": rfd_plan.config_path or "",
            "proteinmpnn_plan": mpnn_plan.config_path or "",
            "validation_plan": val_plan.config_path or "",
            "trace": str(trace_path),
            "limitations": str(limitations_path),
        },
        rfdiffusion=rfd_plan.to_dict(),
        proteinmpnn=mpnn_plan.to_dict(),
        validation=val_plan.to_dict(),
        summary=summary,
        warnings=warnings,
    )
