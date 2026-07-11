"""Validation-plan helpers for the de novo protocol.

Most of the validation plan text lives next to the validation adapter
(`adapters.py::_validation_markdown`) because it depends on tool
detection. This module holds the protocol-wide "limitations" body
specific to de novo runs.
"""

from __future__ import annotations


def build_denovo_limitations(
    enzyme_name: str,
    objective: str,
    motif_pdb_source: str,
    n_motif_residues: int,
    dry_run: bool,
    rfdiffusion_available: bool,
    proteinmpnn_available: bool,
) -> str:
    """Build the limitations Markdown for a de novo run.

    The wording must remain blunt: nothing here is a designed protein.
    """
    mode = "DRY-RUN (no external tools were invoked)" if dry_run else "EXECUTE"
    rfd_state = "available on PATH" if rfdiffusion_available else "NOT found on PATH"
    mpnn_state = "available on PATH" if proteinmpnn_available else "NOT found on PATH"

    lines = [
        "# EnzyPilot-DeNovo Limitations",
        "",
        f"- Enzyme / motif source: **{enzyme_name}** ({motif_pdb_source})",
        f"- Motif residues provided: **{n_motif_residues}**",
        f"- Objective: **{objective}**",
        f"- Run mode: **{mode}**",
        f"- RFdiffusion: {rfd_state}",
        f"- ProteinMPNN: {mpnn_state}",
        "",
        "## What this run IS",
        "",
        "- A reproducible **protocol generator** for motif-scaffold de novo design.",
        "- A set of deterministic configuration files and command plans.",
        "- A record of which user-specified motif residues downstream mapping must protect.",
        "",
        "## What this run IS NOT",
        "",
        "- It is **not** a trained protein-design model.",
        "- It does **not** generate protein backbones, sequences, or structures.",
        "- It does **not** call RFdiffusion or ProteinMPNN at runtime.",
        "- It does **not** estimate ΔΔG, Tm, kcat, Km, KD, binding affinity, expression, or solubility.",
        "- The generated YAML and JSON are **planned inputs**, not validated configs for any specific RFdiffusion / ProteinMPNN release. Adapt syntax to your installed build.",
        "- ProteinMPNN fixed-position input cannot be finalized until RFdiffusion output mappings are parsed.",
        "- Tool detection only confirms an executable is on `PATH`; it does NOT verify the installation is functional, the weights are downloaded, or the version is supported.",
        "",
        "## Required follow-up to produce a real candidate",
        "",
        "1. Install RFdiffusion (with weights) and run the generated YAML through `run_inference.py`.",
        "2. Install ProteinMPNN and run the generated JSON plan to design sequences for each backbone.",
        "3. Predict structures with AlphaFold / ColabFold and check motif RMSD.",
        "4. Score stability with FoldX or Rosetta as a ranking aid only.",
        "5. Manually inspect active-site geometry (no automated check replaces this).",
        "6. Wet-lab: clone, express, purify, assay. Only this step produces evidence.",
        "",
        "## Honest framing",
        "",
        "EnzyPilot-DeNovo is a **portfolio / educational protocol generator**. It is",
        "explicitly designed to never overclaim. Any user-facing message that",
        "implies a structure, sequence, ΔΔG, Tm, or wet-lab outcome was produced",
        "by this run is a bug — please file an issue.",
    ]
    return "\n".join(lines) + "\n"
