"""Build deterministic config files and command plans for de novo tools.

These functions produce the *inputs* an external tool would consume. They
do NOT call the external tool. The motif (active site of the source PDB)
is encoded as a fixed contig / fixed-position list so the design step
preserves the catalytic geometry.

Outputs are intentionally minimal and human-readable.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil
from typing import Any

from ..residue_input import residue_numbers


@dataclass
class ScaffoldLengthRange:
    minimum: int
    maximum: int

    def as_string(self) -> str:
        return f"{self.minimum}-{self.maximum}"

    @classmethod
    def from_string(cls, text: str) -> "ScaffoldLengthRange":
        if "-" not in text:
            n = int(text)
            if n <= 0:
                raise ValueError(
                    f"scaffold length must be positive, got {text!r}"
                )
            return cls(minimum=n, maximum=n)
        lo, hi = text.split("-", 1)
        lo_i, hi_i = int(lo.strip()), int(hi.strip())
        if lo_i <= 0 or hi_i <= 0 or hi_i < lo_i:
            raise ValueError(
                f"scaffold length range must satisfy 0 < lo <= hi, got {text!r}"
            )
        return cls(minimum=lo_i, maximum=hi_i)


def build_contig_string(
    motif_residues: list[dict[str, object]],
    chain: str,
    flank_residues: int = 20,
    scaffold_length: ScaffoldLengthRange | None = None,
) -> str:
    """Build an RFdiffusion-style contig descriptor for the motif.

    Example output (chain A, motif 160,206,237, flank 20):
        '20-40/A160-160/20-40/A206-206/20-40/A237-237/20-40'

    Motif residues remain on one generated chain. RFdiffusion's ``/0 `` chain
    break syntax is deliberately absent.
    """
    if not motif_residues:
        raise ValueError("motif_residues is empty; cannot build contig.")
    if flank_residues <= 0:
        raise ValueError("flank_residues must be > 0 for motif scaffolding")
    if any(str(item.get("insertion_code") or "") for item in motif_residues):
        raise ValueError(
            "RFdiffusion planning does not yet support PDB insertion codes."
        )

    numbers = sorted(set(residue_numbers(motif_residues)))
    ranges: list[tuple[int, int]] = []
    for number in numbers:
        if ranges and number == ranges[-1][1] + 1:
            ranges[-1] = (ranges[-1][0], number)
        else:
            ranges.append((number, number))

    motif_length = sum(end - start + 1 for start, end in ranges)
    flexible_segments = len(ranges) + 1
    minimum = flexible_segments * flank_residues + motif_length
    if scaffold_length and scaffold_length.minimum < minimum:
        raise ValueError(
            "scaffold minimum is shorter than the motif plus required flanks "
            f"({minimum} residues); adjust --scaffold-length or "
            "--flank-residues"
        )

    flexible_maximum = flank_residues * 2
    if scaffold_length:
        required_maximum = ceil(
            (scaffold_length.maximum - motif_length) / flexible_segments
        )
        flexible_maximum = max(flexible_maximum, required_maximum)

    flexible = f"{flank_residues}-{flexible_maximum}"
    parts = [flexible]
    for start, end in ranges:
        parts.extend([f"{chain}{start}-{end}", flexible])
    return "/".join(parts)


def build_rfdiffusion_config(
    motif_pdb_path: str,
    motif_residues: list[dict[str, object]],
    chain: str,
    scaffold_length: ScaffoldLengthRange,
    num_designs: int,
    objective: str,
    flank_residues: int = 20,
    output_prefix: str = "design",
) -> dict[str, Any]:
    """Build a config dict mirroring RFdiffusion-style YAML inputs."""
    inference: dict[str, Any] = {
        "input_pdb": motif_pdb_path,
        "output_prefix": output_prefix,
        "num_designs": int(num_designs),
    }
    if len(set(residue_numbers(motif_residues))) <= 4:
        inference["ckpt_override_path"] = "models/ActiveSite_ckpt.pt"

    return {
        "_comment": (
            "RFdiffusion motif-scaffolding overrides produced by EnzyPilot. "
            "Pin and verify an upstream RFdiffusion release before execution."
        ),
        "inference": inference,
        "contigmap": {
            "contigs": [
                build_contig_string(
                    motif_residues,
                    chain,
                    flank_residues,
                    scaffold_length,
                )
            ],
            "length": scaffold_length.as_string(),
        },
        "enzypilot": {"objective": objective, "objective_is_informational": True},
    }


def build_proteinmpnn_plan(
    backbone_input_dir: str,
    motif_residues: list[dict[str, object]],
    chain: str,
    num_seq_per_backbone: int,
    objective: str,
    temperature: float = 0.1,
) -> dict[str, Any]:
    """Build a ProteinMPNN-style JSON plan.

    The plan records the source motif and the mapping artefacts required to
    fix its generated-backbone positions during downstream sequence design.
    """
    if temperature <= 0 or temperature > 1.0:
        raise ValueError(f"temperature must be in (0, 1], got {temperature}")

    return {
        "schema_version": "0.4.0",
        "_comment": (
            "Post-RFdiffusion ProteinMPNN plan. It is intentionally blocked "
            "until generated-backbone residue mappings are available."
        ),
        "stage": "blocked_on_rfdiffusion_residue_mapping",
        "backbone_input_dir": backbone_input_dir,
        "source_motif": [
            {
                "chain": chain,
                "name": item.get("name"),
                "number": int(item["number"]),
                "insertion_code": str(item.get("insertion_code") or ""),
            }
            for item in motif_residues
        ],
        "num_seq_per_backbone": int(num_seq_per_backbone),
        "sampling_temperature": float(temperature),
        "objective": objective,
        "required_steps": [
            "Read each RFdiffusion .trb mapping file.",
            "Map source motif ResidueKeys to generated backbone chain indices.",
            "Parse generated PDBs with parse_multiple_chains.py.",
            "Create chain assignment and fixed-position JSONL dictionaries.",
            "Run protein_mpnn_run.py only after every motif residue is mapped.",
        ],
        "fixed_positions_jsonl_schema": {
            "<backbone_name>": {"<generated_chain>": ["<mapped_sequence_index>"]}
        },
    }


def render_yaml(config: dict[str, Any]) -> str:
    """Render a config dict as YAML without adding a yaml dependency.

    The renderer handles the subset we generate: nested dicts, lists of
    strings/numbers, and scalars. Strings with special characters get
    double-quoted.
    """
    lines: list[str] = []

    def emit(value: Any, indent: int) -> None:
        prefix = "  " * indent
        if isinstance(value, dict):
            for key, sub in value.items():
                if isinstance(sub, (dict, list)):
                    lines.append(f"{prefix}{key}:")
                    emit(sub, indent + 1)
                else:
                    lines.append(f"{prefix}{key}: {_scalar(sub)}")
        elif isinstance(value, list):
            for item in value:
                if isinstance(item, (dict, list)):
                    lines.append(f"{prefix}-")
                    emit(item, indent + 1)
                else:
                    lines.append(f"{prefix}- {_scalar(item)}")
        else:
            lines.append(f"{prefix}{_scalar(value)}")

    emit(config, 0)
    return "\n".join(lines) + "\n"


def _scalar(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if value is None:
        return "null"
    if isinstance(value, (int, float)):
        return str(value)
    text = str(value)
    if any(ch in text for ch in (":", "#", "\n", "\"", "'")) or text.strip() != text:
        escaped = text.replace("\\", "\\\\").replace("\"", "\\\"")
        return f"\"{escaped}\""
    return text
