"""Build deterministic config files and command plans for de novo tools.

These functions produce the *inputs* an external tool would consume. They
do NOT call the external tool. The motif (active site of the source PDB)
is encoded as a fixed contig / fixed-position list so the design step
preserves the catalytic geometry.

Outputs are intentionally minimal and human-readable.
"""

from __future__ import annotations

from dataclasses import dataclass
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
) -> str:
    """Build an RFdiffusion-style contig descriptor for the motif.

    Example output (chain A, motif 160,206,237, flank 20):
        '20/A160-160/0 20/A206-206/0 20/A237-237/0 20-40'

    The flank format mirrors how motif scaffolding is typically requested:
    fixed motif residues separated by flexible linkers of `flank_residues`
    plus a trailing variable region. We deliberately keep the format simple
    and document it as "RFdiffusion-style" because real RFdiffusion
    contig syntax has evolved; users must adapt the string to whichever
    RFdiffusion build they have installed.
    """
    if not motif_residues:
        raise ValueError("motif_residues is empty; cannot build contig.")

    numbers = residue_numbers(motif_residues)
    parts: list[str] = []
    for number in numbers:
        parts.append(f"{flank_residues}/{chain}{number}-{number}/0")
    parts.append(f"{flank_residues}-{flank_residues * 2}")
    return " ".join(parts)


def build_rfdiffusion_config(
    motif_pdb_path: str,
    motif_residues: list[dict[str, object]],
    chain: str,
    scaffold_length: ScaffoldLengthRange,
    num_designs: int,
    objective: str,
    flank_residues: int = 20,
) -> dict[str, Any]:
    """Build a config dict mirroring RFdiffusion-style YAML inputs."""
    return {
        "_comment": (
            "Heuristic RFdiffusion-style config produced by EnzyPilot-DeNovo. "
            "Adapt syntax to your local RFdiffusion build. This file has NOT "
            "been executed; see denovo_protocol.md for the planned command."
        ),
        "inference": {
            "input_pdb": motif_pdb_path,
            "output_prefix": "design",
            "num_designs": int(num_designs),
        },
        "contigmap": {
            "contigs": [build_contig_string(motif_residues, chain, flank_residues)],
            "length": scaffold_length.as_string(),
        },
        "potentials": {
            "objective": objective,
            "notes": [
                "Objective string is informational; map it to RFdiffusion "
                "potentials supported by your install.",
            ],
        },
        "diffuser": {
            "T": 50,
        },
        "denoiser": {
            "noise_scale_ca": 1.0,
            "noise_scale_frame": 1.0,
        },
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

    The plan fixes the motif residues so downstream sequence design must
    preserve them.
    """
    if temperature <= 0 or temperature > 1.0:
        raise ValueError(f"temperature must be in (0, 1], got {temperature}")

    fixed_positions = sorted({int(r["number"]) for r in motif_residues})
    return {
        "_comment": (
            "Heuristic ProteinMPNN-style plan produced by EnzyPilot-DeNovo. "
            "This file has NOT been executed; it is a reproducible plan."
        ),
        "backbone_input_dir": backbone_input_dir,
        "chain": chain,
        "num_seq_per_backbone": int(num_seq_per_backbone),
        "sampling_temperature": float(temperature),
        "fixed_positions": fixed_positions,
        "objective": objective,
        "notes": [
            "fixed_positions lists 1-indexed residue numbers from the motif PDB.",
            "Verify that your ProteinMPNN build uses the same residue numbering convention.",
        ],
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
