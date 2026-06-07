# Future Research — From EnzyPilot Workflow to a Real Protein-Design Model

EnzyPilot 2.0 is a deterministic **planning workflow**. The next steps
sketch what it would take to grow it into a research artefact that
actually contributes a model or a calibration result. Each step has an
honest "what would I have to build / fund / wait for" entry.

This document is aspirational. None of the items below are claimed,
implemented, or evidenced by the current code.

## Stage 1 — Calibrate the planning heuristic

**Goal.** Quantify how often EnzyPilot's candidate residues overlap
with positions reported as beneficial in published thermostability /
solubility engineering work.

- Build a small benchmark from public PETase / cutinase / lipase
  variants in the literature.
- Compute the EnzyPilot candidate set with default profiles.
- Report precision / recall against literature "beneficial" positions
  per profile, with confidence intervals.
- Output: a calibration report and a `bench/` directory in this repo,
  not a publication claim.

## Stage 2 — Replace heuristics with light learned signals

**Goal.** Swap each heuristic feature for a small, supervised, or
pre-trained signal where it materially improves Stage 1 metrics.

- `exposure_score` → real SASA (e.g. via DSSP / FreeSASA).
- Distance heuristic → CB-CB or any-heavy-atom minimum to the active
  site (better proxy for side-chain reach).
- Residue-type encoding → ESM-2 embeddings (frozen; no training).
- Add an MSA-based conservation score (HHblits / JackHMMER outputs).

Each addition is gated by a Stage 1 re-evaluation. If it does not
improve precision/recall, it is removed.

## Stage 3 — Wire real adapters

**Goal.** Promote the de novo adapters from "dry-run only" to actually
executing the planned commands on a workstation with the tools
installed.

- Add `--execute` to `run-denovo` (currently intentionally unwired).
- Add subprocess-level capture, timeouts, and per-step logs.
- Detect tool versions and fail loud on mismatches.
- Add a `compose` mode that chains RFdiffusion → ProteinMPNN →
  ColabFold validation with motif-RMSD gating.
- Re-publish the dry-run mode as the default for portfolio reviewers.

## Stage 4 — Small benchmark study

**Goal.** Run a small calibration on a single enzyme family (PETase or
cutinase), with explicit caveats and a public protocol.

- Pick 3–5 backbones, design ~64 sequences per backbone, score with
  FoldX/Rosetta, predict structures with ColabFold, gate on motif RMSD.
- Do NOT do any wet-lab work in this stage.
- Report: a fully reproducible bench protocol, the metrics, and the
  caveats. Publish as a write-up; do not claim biological discovery.

## Stage 5 — Optional collaboration with a wet-lab

**Goal.** Test the top 4–8 designs from Stage 4 in a real assay, with a
collaborator who owns the wet-lab work.

- The student does not own the wet lab outcome; this is a partnership.
- Treat any positive result as preliminary; require independent
  replication.
- Use the outcome to calibrate Stage 4 metrics, not to train a model
  end-to-end.

## What is intentionally NOT on this roadmap

- Training a new deep generative model from scratch. Out of scope for a
  student portfolio without compute and labelled data.
- Claiming a working engineered enzyme. That requires sustained
  wet-lab effort and is not what EnzyPilot is for.
- Marketing the project as "AI for enzyme engineering" in any sense
  beyond *workflow + protocol planning + cautious heuristics*.

## A note to reviewers

If this roadmap excites you, please remember: nothing here has been
done. EnzyPilot is, today, a planning and protocol-generation demo with
an explicit scientific-limitations document. The interesting question
is whether the planning + calibration + dry-run pattern can become a
genuinely useful piece of the AIDD / protein-design tooling stack — not
whether the demo itself is a discovery.
