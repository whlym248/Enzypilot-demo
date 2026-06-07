# Reviewer Guide — EnzyPilot-DeNovo

This guide lets a reviewer reproduce both modes end-to-end in about
five minutes and check the outputs.

## 1. What you are reviewing

- A deterministic enzyme **mutation planning** workflow (`enzypilot run`).
- A deterministic **de novo protocol generator** in dry-run mode (`enzypilot run-denovo`).
- It is **not** a validated enzyme-design platform and **not** a trained protein-design model.
- It does **not** call RFdiffusion or ProteinMPNN. De novo mode emits configs and command plans only.

## 2. Setup

```bash
conda create -n enzypilot python=3.11 -y
conda activate enzypilot
pip install -r requirements.txt
python -m enzypilot --help            # 30-second smoke test
pytest                                # all tests should pass
```

## 3. Run the mutation demo (PETase, thermostability)

```bash
python -m enzypilot run \
    --pdb data/5xjh.pdb \
    --active-site SER160,ASP206,HIS237 \
    --objective thermostability \
    --enzyme-name PETase \
    --goal-text "Improve thermostability while preserving catalytic activity" \
    --out-dir outputs/demo_thermostability
```

You can also fetch the structure by PDB ID:

```bash
python -m enzypilot run --pdb 5XJH --active-site SER160,ASP206,HIS237 --objective thermostability
```

### Expected values (mutation mode)

Against the committed `outputs/demo_thermostability/` artefacts:

- 263 residues analysed.
- 12 candidates returned (default `--max-candidates 12`).
- Highest-ranked heuristic candidate: `ASN277`, `candidate_score ≈ 0.91`, `distance ≈ 21.7 Å`, risk `lower`. (This is a ranking by the deterministic score, not a prediction of stability or activity.)
- SER160 / ASP206 / HIS237 must NOT appear in the candidate CSV.
- No GLY / PRO / CYS in the candidate CSV.

## 4. Run the de novo demo (dry-run; no external tools required)

```bash
python -m enzypilot run-denovo \
    --motif-pdb data/5xjh.pdb \
    --motif-residues SER160,ASP206,HIS237 \
    --objective enzyme_scaffold \
    --num-designs 8 \
    --scaffold-length 120-180 \
    --dry-run \
    --enzyme-name PETase \
    --out-dir outputs/denovo_petase_motif
```

### Expected behaviour (de novo mode)

- Six artefacts written: `denovo_protocol.md`, `rfdiffusion_config.yaml`, `proteinmpnn_plan.json`, `validation_plan.md`, `trace.json`, `limitations.md`.
- In `trace.json`, every `executed` field is `false`.
- In `trace.json`, `rfdiffusion.status.available` and `proteinmpnn.status.available` are `false` on a machine without those tools — the run still succeeds and writes the planning files.
- `denovo_protocol.md` shows `Executed by this run: **NO**` for every step.
- `limitations.md` explicitly states this is not a trained model and that no external tool was invoked.

## 5. Scientific safeguards to verify

- (Mutation) Active-site residues passed via `--active-site` are absent from `candidate_mutations.csv`.
- (Mutation) Residues inside the protect radius are absent.
- (Mutation) GLY / PRO / CYS are absent.
- (Mutation) `design_report.md` contains no claim that a mutation **will** improve thermostability / activity / solubility.
- (Mutation) `limitations.md` lists the active-site / oligomeric / PRO-CYS / numbering / 20 Å saturation caveats.
- (De novo) `denovo_protocol.md` and `trace.json` mark every step `executed=NO` in dry-run.
- (De novo) When the external tools are NOT installed, `limitations.md` says so and the run still produces all artefacts (the project never lies about execution).

## 6. Troubleshooting

- **`biopython` import error.** `pip install biopython`. The dependency is listed in `requirements.txt` but conda environments occasionally lag.
- **RCSB download failure.** Use `--pdb data/5xjh.pdb` directly; the file is committed under `data/`.
- **`pytest` count drift.** Run `pytest -v` and check whether the local `data/5xjh.pdb` exists (some tests skip without it). The number of tests grows as the project does.
- **De novo mode reports `available=False` for RFdiffusion / ProteinMPNN.** Expected — those tools are not installed on most reviewer machines. The dry-run still succeeds.

## 7. Code map

- `enzypilot/cli.py` — `python -m enzypilot {run | run-denovo}`.
- `enzypilot/pipeline.py` — mutation-mode orchestration.
- `enzypilot/residue_input.py` — `SER160` / `S160` / `160` parsing.
- `enzypilot/objectives.py` — mutation objective profiles and weights.
- `enzypilot/scoring.py` — interpretable per-residue features.
- `enzypilot/reports.py` — mutation-mode `limitations.md` body.
- `enzypilot/denovo/protocol.py` — de novo orchestration.
- `enzypilot/denovo/adapters.py` — RFdiffusion / ProteinMPNN / Validation adapters.
- `enzypilot/denovo/configs.py` — YAML / JSON / contig builders.
- `enzypilot/denovo/validation.py` — de novo `limitations.md` body.
- `src/goal_parser.py` — multi-objective deterministic goal parsing.
- `src/pdb_analyzer.py` — Biopython structure loading and CA distance.
- `src/mutation_planner.py`, `src/report_writer.py` — legacy core (kept for app.py + tests).
- `tests/` — 79 pytest tests.
