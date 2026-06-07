"""Limitations and supporting reports for EnzyPilot."""

from __future__ import annotations

from typing import Any


def build_limitations_text(
    enzyme_name: str,
    objective: str,
    pdb_source: str,
    n_active_site: int,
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
        "",
        "## What this run IS",
        "",
        "- A deterministic, interpretable planning workflow.",
        "- A CA-distance and neighbour-count heuristic over a single PDB chain.",
        "- A short list of candidate residues for expert structural review.",
        "",
        "## What this run IS NOT",
        "",
        "- It is **not** a validated thermostability, activity or solubility predictor.",
        "- It does **not** estimate ΔΔG, kcat, Km, KD, Tm, or expression yield.",
        "- It does **not** account for ligands, cofactors, water, or quaternary structure.",
        "- It does **not** replace RFdiffusion, ProteinMPNN, AlphaFold/ColabFold, FoldX, Rosetta, docking, MD, or wet-lab assays.",
        "- It does **not** suggest specific amino-acid substitutions; only candidate residue positions are listed.",
        "",
        "## Important scientific caveats specific to this heuristic",
        "",
        "- **Active site = the residues you passed in.** Substrate-binding pocket, oxyanion-hole, lid-loop, allosteric, glycosylation, and oligomeric-interface residues are NOT auto-protected. If you want them protected, list them in `--active-site`.",
        "- **`exposure_score` is per-chain CA density, not SASA.** It is normalised to this run's maximum neighbour count, so scores from different runs / different proteins are not comparable.",
        "- **Single chain only.** Only the chain you selected is analysed. Interface residues for homo- or hetero-oligomeric enzymes are not protected by this run.",
        "- **Single-residue scoring.** Real thermostability / activity engineering is typically combinatorial; the score does not consider epistasis.",
        "- **PRO / CYS asymmetry.** The pipeline filters GLY/PRO/CYS out of candidate *positions*. Strategies that *introduce* PRO (loop rigidification) or *introduce* CYS pairs (engineered disulfides) — both common thermostability levers — are out of scope.",
        "- **Distance saturates at 20 Å.** Residues farther than 20 Å are indistinguishable in `distance_score`; ranking among them is driven entirely by `exposure_score`.",
        "- **Residue numbering.** EnzyPilot trusts the `auth_seq_id` numbering in the PDB you pass. PDB renumbering, signal-peptide truncation, and UniProt / literature offsets can all silently misalign your `--active-site` numbers. Verify against your PDB.",
        "",
        "## How to use these outputs responsibly",
        "",
        "1. Treat every candidate residue as a *hypothesis* that requires structural review.",
        "2. Cross-check that active-site, ligand-binding, disulfide, glycosylation, and interface residues you care about are protected before designing mutations.",
        "3. Use established tools (RFdiffusion / ProteinMPNN / FoldX / Rosetta / ColabFold / docking) before any wet-lab work.",
        "4. Do not present these outputs as designs, predictions, or recommendations in scientific or engineering contexts.",
        "",
        "EnzyPilot is a portfolio / educational planning demo, not a production scientific tool.",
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
    }
