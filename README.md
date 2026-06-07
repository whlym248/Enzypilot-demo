# EnzyPilot-DeNovo: Interpretable Enzyme Mutation Planning + De Novo Protocol Generator

EnzyPilot is a small AI-for-Science / AI Drug Discovery (AIDD) portfolio
demo. It runs locally, does NOT call a hosted model, and ships two
deterministic modes:

- `enzypilot run` — interpretable per-residue mutation planning over a PDB chain.
- `enzypilot run-denovo` — reproducible **dry-run** protocol generator for motif-scaffold de novo design (RFdiffusion- and ProteinMPNN-style configs and command plans).

> **EnzyPilot is a planning + protocol-generation demo, not a validated enzyme design platform or a trained protein-design model.**
> All outputs are heuristic plans for further structural, computational, and experimental validation.

## What's new in 2.0 / DeNovo

- `python -m enzypilot` CLI with two subcommands (`run`, `run-denovo`).
- Any local PDB or 4-letter PDB ID for mutation mode (auto-downloaded + cached).
- Four mutation objectives: `thermostability`, `activity_preservation`, `solubility`, `general`.
- Interpretable per-residue features and an objective-weighted candidate score.
- Per-run `limitations.md` artefact.
- New `enzypilot/denovo/` package: RFdiffusion / ProteinMPNN / Validation adapters.
- Dry-run de novo mode generates `denovo_protocol.md`, `rfdiffusion_config.yaml`, `proteinmpnn_plan.json`, `validation_plan.md`, `trace.json`, `limitations.md`.
- Adapters detect external tools via `shutil.which`; they **refuse** to claim a step was executed when the tool is absent. They also refuse to claim execution in dry-run mode even when the tool is present (locked by a regression test).
- Active-site residue numbers are validated against the PDB — missing numbers raise `ValueError` instead of silently misaligning.
- Test count grew from 8 → ~80.
- New `SCIENTIFIC_LIMITATIONS.md` and `FUTURE_RESEARCH.md`.

## Architecture (data flow)

```
                ┌────────────────┐
                │  PDB / PDB-ID  │
                └───────┬────────┘
                        │
                ┌───────▼────────┐
                │ residue parse  │  enzypilot/residue_input.py
                └───────┬────────┘
                        │
                ┌───────▼────────┐
                │ Biopython load │  src/pdb_analyzer.py
                │ + CA distance  │
                └───────┬────────┘
                        │
              ┌─────────▼─────────┐
              │   feature engine  │  enzypilot/scoring.py
              │  (5 interpretable │   distance / exposure / safety /
              │     features)     │   residue_class / distance_score
              └─────────┬─────────┘
                        │
                  ┌─────▼─────┐
                  │ objective │  enzypilot/objectives.py
                  │  profile  │
                  └─────┬─────┘
                        │
        ┌───────────────▼───────────────┐
        │   filter + candidate score    │   enzypilot/pipeline.py
        │   (active-site, protect       │
        │    radius, GLY/PRO/CYS)       │
        └───────────────┬───────────────┘
                        │
   ┌────────────────────▼──────────────────────┐
   │ candidate_mutations.csv / design_report.md │
   │ trace.json / limitations.md                │
   └────────────────────────────────────────────┘
```

De novo mode runs an analogous pipeline that ends in YAML / JSON / Markdown plans:

```
motif PDB + motif residues  →  contig string + ProteinMPNN-fixed positions
                            →  RFdiffusion-style YAML
                            →  ProteinMPNN-style JSON plan
                            →  validation_plan.md (ColabFold/FoldX/Rosetta…)
                            →  denovo_protocol.md (planned commands; nothing executed)
                            →  trace.json + limitations.md
```

## How the scoring works (mutation mode)

```
candidate_score  =  w_d · distance_score
                  +  w_e · exposure_score
                  +  w_s · safety_score
```

| Objective                | w_d  | w_e  | w_s  | protect Å | caution Å |
| ------------------------ | ---- | ---- | ---- | --------- | --------- |
| thermostability          | 0.35 | 0.40 | 0.25 | 8.0       | 14.0      |
| activity_preservation    | 0.60 | 0.20 | 0.20 | 10.0      | 16.0      |
| solubility               | 0.20 | 0.60 | 0.20 | 8.0       | 14.0      |
| general                  | 0.40 | 0.30 | 0.30 | 8.0       | 14.0      |

Per-feature notes:

- `distance_score` — CA-min distance to user-listed active-site residues, normalised to a 20 Å scale. **Saturates** at 20 Å.
- `exposure_score` — `1 − neighbor_count / max(neighbor_count_in_this_chain)`. Per-chain CA-density inverse; **not** SASA; not comparable across runs.
- `safety_score` — `0` for GLY/PRO/CYS, `1` otherwise. (See limitations: this is asymmetric — strategies that *introduce* PRO/CYS are out of scope.)

Filters before ranking:

1. Active-site residues (user-listed) → `protected`.
2. Within `protect_radius` of active site → `high`, excluded.
3. Within `caution_radius` of active site → `medium`, excluded.
4. GLY / PRO / CYS positions → excluded.
5. Remaining residues are ranked by `candidate_score` and truncated to `--max-candidates`.

## Quickstart

```bash
conda create -n enzypilot python=3.11 -y
conda activate enzypilot
pip install -r requirements.txt
pytest   # all tests should pass
```

### Mutation mode (PETase / thermostability)

```bash
python -m enzypilot run \
    --pdb data/5xjh.pdb \
    --active-site SER160,ASP206,HIS237 \
    --objective thermostability \
    --enzyme-name PETase \
    --goal-text "Improve thermostability while preserving catalytic activity" \
    --out-dir outputs/demo_thermostability
```

Or fetch a structure directly by PDB ID:

```bash
python -m enzypilot run --pdb 5XJH --active-site SER160,ASP206,HIS237 --objective thermostability
```

### De novo mode (dry-run, never invokes external tools)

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

## Example outputs

### Mutation mode — top of `outputs/demo_thermostability/candidate_mutations.csv`

_These are heuristic rankings of where to look first, not predictions of stability or activity._

| residue | distance Å | exposure | candidate_score | risk  |
| ------- | ---------- | -------- | --------------- | ----- |
| ASN277  | 21.66      | 0.77     | 0.91            | lower |
| SER142  | 34.87      | 0.74     | 0.90            | lower |
| ASN37   | 32.60      | 0.74     | 0.90            | lower |
| GLU292  | 31.78      | 0.74     | 0.90            | lower |

Catalytic triad SER160 / ASP206 / HIS237 is excluded.

### De novo mode — `outputs/denovo_petase_motif/`

```
denovo_protocol.md       # planned commands + tool detection status
rfdiffusion_config.yaml  # planning artefact, NOT a validated config
proteinmpnn_plan.json    # planning artefact, NOT a validated plan
validation_plan.md       # ColabFold / FoldX / Rosetta / wet-lab checklist
trace.json               # full structured trace
limitations.md           # explicit "no tool was run" framing
```

## CLI options (summary)

`run`: `--pdb`, `--active-site`, `--objective`, `--chain`, `--enzyme-name`, `--goal-text`, `--protect-radius`, `--caution-radius`, `--max-candidates`, `--out-dir`, `--data-dir`.

`run-denovo`: `--motif-pdb`, `--motif-residues`, `--objective` (`enzyme_scaffold` / `binder_scaffold` / `stable_scaffold` / `general`), `--chain`, `--enzyme-name`, `--scaffold-length`, `--num-designs`, `--num-seq-per-backbone`, `--flank-residues`, `--temperature`, `--dry-run`, `--out-dir`.

## When NOT to use this

- When you need a real ΔΔG, Tm, KD, or kcat estimate.
- For multi-domain enzymes where a single chain misses critical interfaces.
- For ligand-pose-critical work without an explicit ligand handling step.
- For backbone redesign decisions (use RFdiffusion proper).
- For any deliverable that will be presented as a scientific or engineering claim without independent computational and wet-lab validation.

## Scientific limitations (read this)

See `SCIENTIFIC_LIMITATIONS.md` for the full statement. In short:

- EnzyPilot does **not** estimate ΔΔG, Tm, kcat, Km, KD, expression, or solubility.
- `exposure_score` is **not** SASA; it is per-chain CA density.
- `distance_score` saturates at 20 Å.
- Active-site protection covers only the residues you list. Substrate-binding pocket, lid loops, allosteric residues, and oligomeric interfaces must be added explicitly.
- The pipeline filters GLY/PRO/CYS out as candidate *positions*; engineering strategies that *introduce* PRO/CYS are out of scope.
- PDB / UniProt / literature numbering can differ. Verify your numbers.
- De novo mode does NOT execute RFdiffusion or ProteinMPNN. Detecting an executable on PATH is not a guarantee that the install is functional.

## Project layout

```text
Enzypilot-demo/
├── enzypilot/
│   ├── __init__.py, __main__.py, cli.py, pipeline.py
│   ├── residue_input.py, objectives.py, scoring.py, reports.py
│   └── denovo/
│       ├── __init__.py
│       ├── protocol.py     # end-to-end de novo orchestration
│       ├── adapters.py     # RFdiffusion / ProteinMPNN / Validation adapters
│       ├── configs.py      # YAML / JSON config + contig builders
│       └── validation.py   # de novo limitations text
├── src/                    # shared utilities + legacy core (used by app.py and the goal parser)
├── app.py                  # legacy Streamlit walkthrough (mutation mode only)
├── data/                   # sample PDB and metadata
├── outputs/                # run artefacts (demo runs committed)
├── tests/                  # pytest suite (79 tests)
├── examples/
├── DEVELOPMENT_LOG.md
├── REVIEWER_GUIDE.md
├── SCIENTIFIC_LIMITATIONS.md
├── FUTURE_RESEARCH.md
└── README.md
```

## About this project

EnzyPilot is written by a first-year pharmacy / life-science student
working toward AIDD and Protein-AI. The portfolio skill being
demonstrated is deliberately narrow:

- Build a deterministic, interpretable pipeline.
- Be honest about limitations rather than overclaiming.
- Cover the work with tests (79).
- Document the architecture and the scientific caveats together.
- Ship a CLI with a dry-run mode that refuses to fake external-tool calls.

## Roadmap

See `FUTURE_RESEARCH.md` for the staged plan from "planning workflow" to
"calibrated benchmark" to "real adapter execution". Nothing in that
roadmap has been done — it is aspirational.
