"""Limitations and supporting reports for EnzyPilot."""

from __future__ import annotations

from typing import Any


def build_limitations_text(
    enzyme_name: str,
    objective: str,
    pdb_source: str,
    n_active_site: int,
    scoring_version: str = "structure_v2",
    structure_kind: str = "unknown",
    bfactor_semantics: str = "unknown",
) -> str:
    """Build a Markdown `limitations.md` body for one EnzyPilot run.

    The text is deliberately blunt about what the pipeline does not do, so
    that reviewers and future readers cannot mistake heuristic outputs for
    validated predictions.
    """
    lines = [
        "# EnzyPilot Limitations",
        "",
        f"- Enzyme analysed: **{enzyme_name}**",
        f"- Objective requested: **{objective}**",
        f"- Structure source: **{pdb_source}**",
        f"- Active-site residues provided: **{n_active_site}**",
        f"- Scoring version: **{scoring_version}**",
        f"- Structure kind: **{structure_kind}**",
        f"- B-factor semantics: **{bfactor_semantics}**",
        "",
        "## What this run IS",
        "",
        "- A deterministic, interpretable planning workflow.",
        (
            "- A CPU-compatible structural feature workflow over one selected "
            "PDB chain."
        ),
        "- A short list of candidate residues for expert structural review.",
        "",
        "## What this run IS NOT",
        "",
        "- It is **not** a validated thermostability, activity or solubility predictor.",
        "- It does **not** estimate ΔΔG, kcat, Km, KD, Tm, or expression yield.",
        (
            "- It records geometric proximity to other chains and hetero atoms, "
            "but does **not** infer biological assemblies, ligand relevance, "
            "cofactor chemistry, or catalytic-water roles."
        ),
        "- It does **not** replace RFdiffusion, ProteinMPNN, AlphaFold/ColabFold, FoldX, Rosetta, docking, MD, or wet-lab assays.",
        "- It does **not** suggest specific amino-acid substitutions; only candidate residue positions are listed.",
        "",
        "## Important scientific caveats specific to this heuristic",
        "",
        "- **Active site = the residues you passed in.** Substrate-binding pocket, oxyanion-hole, lid-loop, allosteric, glycosylation, and oligomeric-interface residues are NOT auto-protected. If you want them protected, list them in `--active-site`.",
        (
            "- **Baseline exposure is CA density; structure_v2 exposure is "
            "Shrake-Rupley relative SASA.** Neither is an experimental "
            "solubility measurement."
        ),
        (
            "- **One chain is scored.** Other protein chains contribute only a "
            "geometric interface-distance check. Nearby positions are excluded "
            "by default in structure_v2, but this does not validate the "
            "biological assembly or interface function."
        ),
        "- **Single-residue scoring.** Real thermostability / activity engineering is typically combinatorial; the score does not consider epistasis.",
        "- **PRO / CYS asymmetry.** The pipeline filters GLY/PRO/CYS out of candidate *positions*. Strategies that *introduce* PRO (loop rigidification) or *introduce* CYS pairs (engineered disulfides) — both common thermostability levers — are out of scope.",
        (
            "- **Distance scores saturate.** Baseline saturates at 20 Angstrom; "
            "structure_v2 heavy-atom distance saturates at 15 Angstrom."
        ),
        (
            "- **B-factor semantics are source-dependent.** Experimental "
            "B-factors are only a coarse rigidity proxy. Predicted-structure "
            "pLDDT values are confidence scores and are excluded from rigidity "
            "scoring. Unknown structure types also disable rigidity scoring."
        ),
        (
            "- **Interface and hetero-atom checks are geometric warnings.** "
            "They do not identify biological assemblies, ligand relevance, "
            "metal coordination chemistry, or catalytic waters."
        ),
        "- **Residue numbering.** EnzyPilot trusts the `auth_seq_id` numbering in the PDB you pass. PDB renumbering, signal-peptide truncation, and UniProt / literature offsets can all silently misalign your `--active-site` numbers. Verify against your PDB.",
        "",
        "## How to use these outputs responsibly",
        "",
        "1. Treat every candidate residue as a *hypothesis* that requires structural review.",
        "2. Cross-check that active-site, ligand-binding, disulfide, glycosylation, and interface residues you care about are protected before designing mutations.",
        "3. Use established tools (RFdiffusion / ProteinMPNN / FoldX / Rosetta / ColabFold / docking) before any wet-lab work.",
        "4. Do not present these outputs as designs, predictions, or recommendations in scientific or engineering contexts.",
        "",
        "EnzyPilot is a research-planning prototype, not a production scientific tool.",
    ]
    return "\n".join(lines)


def build_run_summary(
    parsed_goal: dict[str, Any],
    profile: dict[str, Any],
    pdb_source: str,
    chain_id: str,
    active_site_labels: list[str],
    n_residues_analysed: int,
    n_candidates: int,
    structure_kind: str = "unknown",
) -> dict[str, Any]:
    """Compact run-summary block embedded into the main design report."""
    return {
        "enzyme": parsed_goal.get("enzyme", "unknown"),
        "objective": profile.get("name", "general"),
        "objective_description": profile.get("description", ""),
        "pdb_source": pdb_source,
        "chain_id": chain_id,
        "active_site_labels": active_site_labels,
        "n_residues_analysed": n_residues_analysed,
        "n_candidates": n_candidates,
        "structure_kind": structure_kind,
    }
