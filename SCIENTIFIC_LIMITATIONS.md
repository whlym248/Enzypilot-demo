# Scientific Limitations — EnzyPilot 2.0 (mutation + de novo modes)

This document collects, in one place, every limitation a reviewer or
collaborator needs to be aware of. It is intentionally blunt.

## 1. EnzyPilot is a planning tool, not a predictor

EnzyPilot does **not** estimate any of the following quantities:

- ΔΔG (folding stability change on mutation or design)
- Tm (melting temperature)
- kcat, KM, kcat/KM (enzyme kinetics)
- KD (binding affinity)
- Expression yield, solubility, aggregation propensity
- SASA (real solvent-accessible surface area)
- Conservation, coevolution, MSA-derived signals
- Any wet-lab outcome

When EnzyPilot prints a *candidate score*, that score is a deterministic
weighted blend of three heuristic features and nothing more.

## 2. Mutation mode (`python -m enzypilot run ...`) limitations

### What the score actually measures

`candidate_score` = w_d · distance_score + w_e · exposure_score + w_s · safety_score

- `distance_score` — CA-min-distance to user-listed active-site residues, normalised to a 20 Å scale. **Saturates at 20 Å**, so residues further than 20 Å are indistinguishable in this feature.
- `exposure_score` — `1 − neighbor_count / max(neighbor_count_in_this_chain)`. This is a **per-chain CA-density inverse**. It is **not** SASA. Scores from different runs / different proteins are **not** comparable on the same scale.
- `safety_score` — `0` for GLY/PRO/CYS, `1` otherwise. The pipeline also hard-filters GLY/PRO/CYS out of candidate positions.

### Heuristic-specific caveats

- **Active site = only the residues you list.** Substrate-binding pocket, oxyanion-hole, lid loops, allosteric residues, glycosylation sites, oligomeric-interface residues are *not* auto-protected. If you want them protected, pass them in `--active-site`.
- **Single chain only.** Pass another chain via `--chain`. Interface residues for homo- or hetero-oligomers are not protected unless you analyse the relevant chain.
- **Single-residue scoring.** No epistasis. Real engineering is usually combinatorial.
- **PRO / CYS asymmetry.** Filtering GLY/PRO/CYS *out* of candidate positions means strategies that *introduce* PRO (loop rigidification) or *introduce* CYS pairs (engineered disulfides) — both common thermostability levers — are out of scope.
- **PDB numbering.** EnzyPilot uses Biopython's `auth_seq_id`. PDB renumbering, signal-peptide truncation, and UniProt / literature offsets can all silently misalign your `--active-site` numbers. Cross-check against your PDB.
- **Ligands, cofactors, water, metals.** Not modelled. For metalloenzymes, P450s, etc., silently treating them as bare polypeptides is dangerous.
- **B-factor / dynamics.** Not used. Flexible/disordered regions are scored like rigid ones.
- **Objective profile descriptions are honest, not exhaustive.** `thermostability` is one narrow surface-charge-tuning screen — it does not cover hydrophobic-core repacking, salt-bridge networks, helix capping, proline introduction, or engineered disulfides.

### What mitigation EnzyPilot does provide

- It raises `ValueError` if any `--active-site` residue number is missing from the chain (no silent misalignment).
- It rejects illegal `RunConfig` values (`max_candidates < 0`, `protect_radius > caution_radius`, etc.).
- It refuses to claim execution of anything it did not execute.

## 3. De novo mode (`python -m enzypilot run-denovo ...`) limitations

### What this mode IS

- A **reproducible protocol generator** for motif-scaffold de novo design.
- A set of deterministic config files (`rfdiffusion_config.yaml`, `proteinmpnn_plan.json`), command plans, and a validation checklist.
- A check that the planned workflow encodes the motif residues you supplied.

### What this mode IS NOT

- It is **not** a trained protein-design model.
- It does **not** generate protein backbones, sequences, or structures.
- It does **not** call RFdiffusion or ProteinMPNN at runtime.
- The generated YAML and JSON are **planning artefacts**. Real RFdiffusion / ProteinMPNN syntax has evolved across releases — you MUST adapt the configs to your installed build.
- Tool detection is `shutil.which(...)` only. Detecting an executable on `PATH` does NOT verify the installation is functional, the weights are downloaded, or the version is supported.
- Dry-run is the default. `--execute` is intentionally not wired in this build so a user cannot accidentally launch a multi-hour design job from a portfolio demo.

### To produce a real design candidate from this dry-run

1. Install RFdiffusion + weights; adapt and run the generated YAML.
2. Install ProteinMPNN; adapt and run the generated JSON plan.
3. Predict each design with AlphaFold / ColabFold; check motif RMSD.
4. Score with FoldX / Rosetta as a *ranking aid*, not a wet-lab claim.
5. Manually inspect catalytic geometry (no automated check replaces this).
6. Wet-lab: clone, express, purify, assay. Only this step produces evidence.

## 4. Honest framing

EnzyPilot is a **portfolio / educational** project from a first-year
pharmacy / life-science student working toward AIDD and Protein AI.

It is unusually cautious about overclaiming. If any text produced by
EnzyPilot suggests that a structure, sequence, ΔΔG, Tm, or wet-lab
outcome was actually produced by the tool, **that is a bug**.

## 5. When NOT to use EnzyPilot

- When you need a real ΔΔG, Tm, KD, or kcat estimate.
- For multi-domain enzymes where a single chain misses critical
  interfaces.
- For ligand-pose-critical work without an explicit ligand handling step.
- For backbone redesign decisions (use RFdiffusion proper).
- For any deliverable that will be presented as a scientific or
  engineering claim without independent computational and wet-lab
  validation.
