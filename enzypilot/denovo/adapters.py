"""External-tool adapters for the de novo workflow.

Each adapter is a *protocol generator*. It detects whether the external
tool is available, builds a deterministic command plan and config, and
returns a structured `AdapterPlan`. Adapters NEVER claim a step was
executed unless `execute=True` AND the tool was successfully detected
AND a real subprocess returned a zero exit code.

The default mode is dry-run (no subprocess is ever launched). The
`execute` parameter is wired through but the current pipeline only
exposes dry-run on the CLI; "real" execution is gated for future work.
"""

from __future__ import annotations

import json
import shlex
import shutil
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from .configs import (
    ScaffoldLengthRange,
    build_proteinmpnn_plan,
    build_rfdiffusion_config,
    render_yaml,
)


@dataclass
class AdapterStatus:
    available: bool
    executable: str | None
    version: str | None
    notes: list[str] = field(default_factory=list)


@dataclass
class AdapterPlan:
    adapter: str
    status: AdapterStatus
    command: list[str]
    config_path: str | None
    config_kind: str | None
    executed: bool
    execution_skipped_reason: str | None
    contract_status: str = "planned"
    artifacts: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "adapter": self.adapter,
            "status": asdict(self.status),
            "command_plan": self.command,
            "config_path": self.config_path,
            "config_kind": self.config_kind,
            "executed": self.executed,
            "execution_skipped_reason": self.execution_skipped_reason,
            "contract_status": self.contract_status,
            "artifacts": dict(self.artifacts),
        }


def _which(executable: str) -> str | None:
    return shutil.which(executable)


def _no_execute_reason(dry_run: bool, status: AdapterStatus) -> str:
    if dry_run:
        return "dry-run mode: external tool was deliberately not invoked"
    if not status.available:
        return (
            f"external tool not found on PATH "
            f"(searched for {status.executable!r}); refusing to fabricate results"
        )
    return "execution is not yet wired in this build; planning only"


class _AdapterBase:
    name = "adapter"
    executable_candidates: tuple[str, ...] = ()

    def detect(self) -> AdapterStatus:
        for candidate in self.executable_candidates:
            path = _which(candidate)
            if path is not None:
                return AdapterStatus(
                    available=True,
                    executable=candidate,
                    version=None,
                    notes=[
                        f"Found {candidate!r} on PATH at {path}.",
                        "Version detection is intentionally skipped to avoid invoking subprocesses in dry-run.",
                    ],
                )
        searched = ", ".join(repr(c) for c in self.executable_candidates) or "(none)"
        return AdapterStatus(
            available=False,
            executable=None,
            version=None,
            notes=[
                f"None of the candidate executables were found on PATH: {searched}.",
                "Install the tool and re-run with --execute (not currently exposed) to attempt a real run.",
            ],
        )


class RFdiffusionAdapter(_AdapterBase):
    name = "rfdiffusion"
    executable_candidates = (
        "run_inference.py",
        "rfdiffusion",
        "RFdiffusion",
    )

    def plan(
        self,
        motif_pdb_path: str,
        motif_residues: list[dict[str, object]],
        chain: str,
        scaffold_length: ScaffoldLengthRange,
        num_designs: int,
        objective: str,
        out_dir: Path,
        dry_run: bool = True,
        flank_residues: int = 20,
    ) -> AdapterPlan:
        status = self.detect()

        backbones_dir = out_dir / "planned_rfdiffusion_backbones"
        output_prefix = f"{backbones_dir.as_posix()}/design"
        config = build_rfdiffusion_config(
            motif_pdb_path=motif_pdb_path,
            motif_residues=motif_residues,
            chain=chain,
            scaffold_length=scaffold_length,
            num_designs=num_designs,
            objective=objective,
            flank_residues=flank_residues,
            output_prefix="planned_rfdiffusion_backbones/design",
        )
        config_path = out_dir / "rfdiffusion_config.yaml"
        config_path.write_text(render_yaml(config), encoding="utf-8")

        contig = config["contigmap"]["contigs"][0]
        command = [
            status.executable or "run_inference.py",
            "--config-name=base",
            f"inference.input_pdb={motif_pdb_path}",
            f"inference.output_prefix={output_prefix}",
            f"inference.num_designs={num_designs}",
            f"contigmap.contigs=[{contig}]",
            f"contigmap.length={scaffold_length.as_string()}",
        ]
        checkpoint = config["inference"].get("ckpt_override_path")
        if checkpoint:
            command.append(f"inference.ckpt_override_path={checkpoint}")

        return AdapterPlan(
            adapter=self.name,
            status=status,
            command=command,
            config_path=str(config_path),
            config_kind="yaml",
            executed=False,
            execution_skipped_reason=_no_execute_reason(dry_run, status),
            contract_status="ready_after_upstream_install_validation",
            artifacts={
                "config": str(config_path),
                "planned_output_dir": str(backbones_dir),
            },
        )


class ProteinMPNNAdapter(_AdapterBase):
    name = "proteinmpnn"
    executable_candidates = (
        "protein_mpnn_run.py",
        "proteinmpnn",
        "ProteinMPNN",
    )

    def plan(
        self,
        motif_residues: list[dict[str, object]],
        chain: str,
        num_seq_per_backbone: int,
        objective: str,
        out_dir: Path,
        dry_run: bool = True,
        backbone_input_dir: str | None = None,
        temperature: float = 0.1,
    ) -> AdapterPlan:
        status = self.detect()

        backbones_dir = backbone_input_dir or str(
            out_dir / "planned_rfdiffusion_backbones"
        )
        plan = build_proteinmpnn_plan(
            backbone_input_dir=backbones_dir,
            motif_residues=motif_residues,
            chain=chain,
            num_seq_per_backbone=num_seq_per_backbone,
            objective=objective,
            temperature=temperature,
        )
        plan_path = out_dir / "proteinmpnn_plan.json"
        plan_path.write_text(
            json.dumps(plan, indent=2),
            encoding="utf-8",
        )

        sequences_dir = out_dir / "planned_proteinmpnn_sequences"
        parsed_path = out_dir / "parsed_backbones.jsonl"
        assigned_path = out_dir / "assigned_chains.jsonl"
        fixed_path = out_dir / "fixed_positions.jsonl"
        command = [
            status.executable or "protein_mpnn_run.py",
            f"--jsonl_path={parsed_path.as_posix()}",
            f"--chain_id_jsonl={assigned_path.as_posix()}",
            f"--fixed_positions_jsonl={fixed_path.as_posix()}",
            f"--num_seq_per_target={num_seq_per_backbone}",
            f"--sampling_temp={temperature}",
            f"--out_folder={sequences_dir.as_posix()}",
        ]

        return AdapterPlan(
            adapter=self.name,
            status=status,
            command=command,
            config_path=str(plan_path),
            config_kind="json",
            executed=False,
            execution_skipped_reason=(
                "requires RFdiffusion backbone and .trb residue mappings before "
                "fixed-position JSONL can be generated"
            ),
            contract_status="blocked_on_rfdiffusion_residue_mapping",
            artifacts={
                "plan": str(plan_path),
                "planned_output_dir": str(sequences_dir),
                "parsed_backbones_jsonl": str(parsed_path),
                "assigned_chains_jsonl": str(assigned_path),
                "fixed_positions_jsonl": str(fixed_path),
            },
        )


class ValidationAdapter(_AdapterBase):
    """Adapter for downstream validation tools (ColabFold, FoldX, Rosetta).

    This adapter does not attempt to run anything. It produces a structured
    plan that an experienced user can map onto their preferred validation
    stack. Detection is "best-effort" and only checks PATH.
    """

    name = "validation"
    executable_candidates = (
        "colabfold_batch",
        "foldx",
        "rosetta_scripts.default.linuxgccrelease",
    )

    def plan(
        self,
        out_dir: Path,
        dry_run: bool = True,
    ) -> AdapterPlan:
        status_per_tool: dict[str, dict[str, Any]] = {}
        any_available = False
        for tool in self.executable_candidates:
            path = _which(tool)
            status_per_tool[tool] = {
                "available": path is not None,
                "path": path,
            }
            if path is not None:
                any_available = True

        status = AdapterStatus(
            available=any_available,
            executable=next(
                (t for t, info in status_per_tool.items() if info["available"]),
                None,
            ),
            version=None,
            notes=[
                "Validation adapter checks ColabFold, FoldX, and Rosetta_scripts on PATH.",
                "Per-tool availability is recorded in trace.json.",
            ],
        )

        plan_doc_path = out_dir / "validation_plan.md"
        plan_doc_path.write_text(_validation_markdown(status_per_tool), encoding="utf-8")

        return AdapterPlan(
            adapter=self.name,
            status=status,
            command=[],
            config_path=str(plan_doc_path),
            config_kind="markdown",
            executed=False,
            execution_skipped_reason=_no_execute_reason(dry_run, status),
            contract_status="informational_checklist",
            artifacts={
                "validation_plan": str(plan_doc_path),
                "tool_availability": _json_string(status_per_tool),
            },
        )


def _validation_markdown(status_per_tool: dict[str, dict[str, Any]]) -> str:
    rows = ["# Validation Plan", "", "## Detected tools", ""]
    for tool, info in status_per_tool.items():
        mark = "available" if info["available"] else "not found"
        path = info["path"] or "—"
        rows.append(f"- `{tool}`: **{mark}** (path: {path})")
    rows += [
        "",
        "## Recommended validation order",
        "",
        "1. **Structure prediction (ColabFold / AlphaFold).** Predict the structure of each ProteinMPNN sequence; confirm pLDDT and the motif RMSD against the source PDB. Reject any design whose motif RMSD exceeds a reviewer-chosen threshold (e.g. > 1.5 Å backbone).",
        "2. **Stability scoring (FoldX / Rosetta).** Estimate ΔG for the predicted structures relative to a reference. Use only as a ranking aid; never as a wet-lab claim.",
        "3. **Active-site geometry / docking.** Verify the catalytic geometry is intact and (if substrate-relevant) check docking pose plausibility. EnzyPilot does NOT do this for you.",
        "4. **Molecular dynamics (optional).** Short MD to flag unstable variants before any wet-lab work.",
        "5. **Wet-lab expression and assay.** Only step that produces real performance evidence.",
        "",
        "## Honest caveats",
        "",
        "- This plan is a checklist, not an automated runner.",
        "- The thresholds above are placeholders; calibrate against your own benchmark.",
        "- Predicted structures are not experimental evidence.",
        "- Stability scores from FoldX/Rosetta disagree with each other and with experiments.",
    ]
    return "\n".join(rows) + "\n"


def _json_string(value: Any) -> str:
    import json

    return json.dumps(value, sort_keys=True, default=str)


def render_command(command: list[str]) -> str:
    """Render an upstream Linux command without losing path or contig quoting."""
    return shlex.join(command)
