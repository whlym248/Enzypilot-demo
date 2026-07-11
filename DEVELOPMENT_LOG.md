# Development Log — EnzyPilot 2.0 Upgrade

## EnzyPilot 0.4 audit release

Version 0.4 closes the main correctness and product-design findings from a
full repository and UI audit:

- fixed baseline candidate rendering when optional structure fields are null
- made benchmark failures explicit and split raw, safety-filtered, and
  eligible-only metrics
- added input SHA-256, structure-source semantics, software versions, and
  feature degradation to mutation traces
- stopped interpreting predicted pLDDT values as experimental B-factor
  rigidity
- replaced invalid RFdiffusion chain-break contigs with motif-scaffolding
  overrides and blocked ProteinMPNN until `.trb` mappings exist
- reorganised Streamlit into Plan / Evidence / Experimental maturity levels,
  with stale-result protection, a useful structure-context view, and an audit
  trail
- removed obsolete tracked runtime outputs and added a reproducible benchmark
  snapshot

The complete findings, product boundary, competitor map, and release gates are
in `AUDIT_0.4.md`.

## EnzyPilot 0.3 upgrade

Version 0.3 turns the earlier CLI prototype into an installable, tested
portfolio project:

- strict chain, residue-name, number, and insertion-code validation shared by
  mutation and de novo workflows
- default structure_v2 scoring with heavy-atom distance, Shrake-Rupley SASA,
  C-beta contacts, B-factor percentile, interface distance, hetero-atom
  warnings, and optional DSSP
- retained baseline scorer for controlled comparison
- `enzypilot doctor` and `enzypilot benchmark`
- curated evidence manifest with explicit single-point versus combination
  evidence policy
- unified Mutation / De Novo / Benchmark Streamlit interface
- `pyproject.toml`, MIT license, Ruff, coverage threshold, and Windows/Linux CI
- English primary documentation and Chinese quickstart

The scientific boundary remains unchanged: outputs are planning hypotheses,
not validated mutation or enzyme-design claims.

This log summarises the upgrade from the PETase-only EnzyPilot demo to a
general, deterministic enzyme mutation planning workflow.

## Goals

1. Remove PETase-only hardcoding from the entry point.
2. Add a CLI that accepts any local PDB file or 4-letter PDB ID.
3. Accept user-defined active-site residues in flexible formats.
4. Support multiple objective profiles (`thermostability`, `activity_preservation`, `solubility`, `general`).
5. Replace distance-only ranking with an **interpretable multi-feature** score, while remaining honest about its heuristic nature.
6. Produce a `limitations.md` artefact alongside the existing CSV / Markdown / JSON outputs.
7. Keep the existing test suite passing and add coverage for every new module.
8. Update documentation (README, REVIEWER_GUIDE) and add this DEVELOPMENT_LOG.

## What changed

### New package: `enzypilot/`

| File | Purpose |
| --- | --- |
| `enzypilot/__init__.py` | Package metadata. |
| `enzypilot/__main__.py` | Entry point: `python -m enzypilot ...`. |
| `enzypilot/cli.py` | `argparse` CLI with `run` subcommand. |
| `enzypilot/residue_input.py` | Parses `SER160` / `S160` / `Ser160` / `160` and comma- or space-separated lists. |
| `enzypilot/objectives.py` | Objective profiles with `(distance, exposure, safety)` weights and per-objective protect / caution radii. |
| `enzypilot/scoring.py` | Interpretable features: neighbour count, exposure score, residue class, safety score, distance score, candidate score. |
| `enzypilot/pipeline.py` | Orchestrates PDB resolution, residue parsing, feature engineering, scoring, candidate selection, and artefact writing. |
| `enzypilot/reports.py` | `limitations.md` body and run-summary block embedded into `design_report.md`. |

### Edited files

- `src/goal_parser.py` — generalised. Adds keyword detection for solubility and explicit `objective=` support while keeping the original PETase test passing.
- `tests/test_goal_parser.py` — extended with explicit-objective and solubility-keyword tests.

### Preserved files (intentionally untouched in Phase 1)

- `src/pdb_analyzer.py`, `src/utils.py`, `src/llm_client.py` — kept for backward compatibility and shared with the new pipeline.
- `src/mutation_planner.py`, `src/report_writer.py` — **legacy fixtures** for the `app.py` Streamlit walkthrough. They contain placeholder helpers that do NOT compute candidate regions from the structure. Do NOT extend them; new code paths should call `enzypilot.pipeline.run_pipeline` instead.
- `app.py` — the original PETase Streamlit demo is left intact as a reference UI. It still uses the legacy `src/` path.
- `data/petase_metadata.json`, `data/5xjh.pdb`, `examples/petase_5xjh_request.json` — sample data.

### New tests

- `tests/test_residue_input.py` — residue token / list parsing.
- `tests/test_objectives.py` — profile completeness and weight relationships.
- `tests/test_scoring.py` — feature columns, normalisation, and far-vs-near ordering.
- `tests/test_pipeline_cli.py` — end-to-end pipeline run, CLI smoke test, limitations content, trace content, active-site protection on real PETase coordinates.

## Test summary

```text
pytest -q
34 passed
```

(8 original tests + 26 new tests.)

## Verified runs

The following runs were executed locally and produced the expected artefacts:

```bash
python -m enzypilot run \
    --pdb data/5xjh.pdb \
    --active-site SER160,ASP206,HIS237 \
    --objective thermostability \
    --enzyme-name PETase \
    --out-dir outputs/demo_thermostability
```

Output: `candidate_mutations.csv`, `design_report.md`, `trace.json`,
`limitations.md`. Active-site residues are excluded from candidates.

## Scientific honesty

Throughout the new code and documentation we keep the same posture as the
original demo:

- No claim of validated mutation recommendations.
- No estimate of ΔΔG, Tm, kcat, Km, KD, expression, or solubility.
- Heuristic features (CA distance, neighbour count) are clearly labelled
  as planning approximations.
- `limitations.md` explicitly names the tools EnzyPilot does **not** replace
  (RFdiffusion, ProteinMPNN, AlphaFold / ColabFold, FoldX, Rosetta,
  docking, MD, wet-lab assays).

## Known limitations of this upgrade

- Neighbour-count exposure is a coarse proxy, not a real SASA calculation.
- DSSP / secondary-structure features are not yet integrated.
- No real RFdiffusion / ProteinMPNN call is made — adapter stubs are
  intentionally not added until a justifying use case is on hand.
- Multi-chain analysis and multi-active-site batching are out of scope.

## Next improvements

- Add an optional DSSP feature for optional secondary-structure context.
- Add an optional ProteinMPNN scoring adapter (gated behind a flag and an
  explicit local-install check).
- Add a small evaluation harness that compares EnzyPilot candidate lists
  to published PETase / cutinase variants.
- Add a `compare` subcommand to run two objective profiles back-to-back
  and diff their candidate sets.

---

# Phase 2 — EnzyPilot-DeNovo (de novo protocol mode)

## Before / After delta

| Area                | v1 (PETase demo)          | v2 (CLI generalisation)             | v2 + DeNovo (this phase)                              |
| ------------------- | ------------------------- | ----------------------------------- | ----------------------------------------------------- |
| Entry point         | `streamlit run app.py`    | `python -m enzypilot run ...`       | `python -m enzypilot {run, run-denovo} ...`           |
| PDB input           | hardcoded `5XJH`          | local file or PDB ID                | same + de novo motif PDB                              |
| Objectives          | PETase / thermostability  | 4 mutation profiles                 | + 4 de novo profiles                                  |
| Scoring             | distance only             | multi-feature interpretable score   | same + adapter dry-run                                |
| Artefacts per run   | CSV / MD / JSON           | + `limitations.md`                  | + `denovo_protocol.md` / YAML / JSON / `validation_plan.md` (de novo) |
| External tools      | none                      | none                                | RFdiffusion / ProteinMPNN / Validation adapters (dry-run, never lie about execution) |
| Active-site safety  | filter only               | filter + protect / caution radii    | + coverage validation (`ValueError` on missing residue numbers) |
| Config validation   | none                      | none                                | `RunConfig.__post_init__` + `DenovoConfig.__post_init__` |
| Test count          | 8                         | 34                                  | **79**                                                |
| Docs                | README / REVIEWER_GUIDE   | + `DEVELOPMENT_LOG.md`              | + `SCIENTIFIC_LIMITATIONS.md` + `FUTURE_RESEARCH.md`  |

## Goals (Phase 2)

1. Add a scientifically honest de novo mode (`run-denovo`) that NEVER
   trains a model, NEVER claims a structure or sequence was produced,
   and NEVER fabricates external-tool execution.
2. Add `enzypilot/denovo/` package with `protocol`, `adapters`,
   `configs`, `validation` modules.
3. Generate `denovo_protocol.md`, `rfdiffusion_config.yaml`,
   `proteinmpnn_plan.json`, `validation_plan.md`, `trace.json`,
   `limitations.md`.
4. Fold P1 findings from architecture / scientific / test / docs reviews
   back into the mutation-mode code and docs.
5. Add tests that lock the de novo "no-fake-execution" contract.

## What changed (Phase 2)

### New subpackage `enzypilot/denovo/`

| File | Purpose |
| --- | --- |
| `denovo/__init__.py` | Public surface (`DenovoConfig`, `DenovoResult`, `run_denovo`, adapters). |
| `denovo/protocol.py` | End-to-end orchestrator. Writes 6 planning artefacts. |
| `denovo/adapters.py` | `RFdiffusionAdapter`, `ProteinMPNNAdapter`, `ValidationAdapter`. Detect tools via `shutil.which`, never claim `executed=True` in dry-run. |
| `denovo/configs.py` | `ScaffoldLengthRange`, contig builder, RFdiffusion YAML config, ProteinMPNN JSON plan, minimal YAML renderer (no extra dep). |
| `denovo/validation.py` | De novo `limitations.md` body. |

### CLI additions

- `python -m enzypilot run-denovo` subcommand with: `--motif-pdb`, `--motif-residues`, `--objective`, `--chain`, `--enzyme-name`, `--scaffold-length`, `--num-designs`, `--num-seq-per-backbone`, `--flank-residues`, `--temperature`, `--dry-run`, `--out-dir`.
- `--dry-run` is the only execution mode wired in this build. `--execute` is intentionally not exposed.

### P1 mutation-mode fixes (folded in from subagent reviews)

- `enzypilot/pipeline.py`: `RunConfig.__post_init__` validates `max_candidates`, `distance_scale`, `protect_radius <= caution_radius`.
- `enzypilot/pipeline.py`: active-site coverage validation — missing residue numbers raise `ValueError` instead of silently misaligning distance computation.
- `enzypilot/pipeline.py`: replaced mixed `editable: bool | str` column with two columns (`editable: bool` and `edit_recommendation: str`); removed the `== True` smell.
- `enzypilot/pipeline.py`: removed fabricated goal text (`f"Plan {objective} candidates"`); empty goal text is now recorded literally.
- `enzypilot/scoring.py`: docstring rewritten to call `exposure_score` what it really is (per-chain CA-density inverse, not SASA); HIS reclassed from `charged` to `polar`; removed dead `from math import sqrt`.
- `enzypilot/objectives.py`: all four profile descriptions rewritten to qualify exactly what they do and don't cover (thermostability is one narrow surface-charge screen; activity_preservation only protects the listed residues; solubility is blunt; etc.).
- `enzypilot/reports.py`: mutation-mode `limitations.md` extended with the active-site / single-chain / single-residue / PRO-CYS asymmetry / 20 Å saturation / PDB numbering caveats.
- `src/goal_parser.py`: removed brittle `"tm "` keyword.

### New documents

- `SCIENTIFIC_LIMITATIONS.md` — one-stop limitations document for both modes.
- `FUTURE_RESEARCH.md` — staged roadmap from "planning workflow" to "real adapters" / "calibration study".

### Updated documents

- `README.md` — added "What's new in 2.0 / DeNovo", ASCII pipeline diagram, scoring formula + weight table, example output values, "When NOT to use this", AIDD portfolio framing.
- `REVIEWER_GUIDE.md` — added 5-minute de novo demo, expected values block, troubleshooting block.

### New tests (Phase 2)

- `tests/test_denovo_configs.py` — `ScaffoldLengthRange`, contig string, RFdiffusion YAML config, ProteinMPNN JSON plan, minimal YAML renderer.
- `tests/test_denovo_adapters.py` — dry-run honesty, `_which` mocking, `to_dict` round-trip, plan artefact existence.
- `tests/test_denovo_cli.py` — end-to-end de novo run, CLI smoke, limitations honesty, determinism, error paths.
- `tests/test_pipeline_cli.py` — extended with CLI unknown-objective exit, empty-active-site rejection, bad PDB id rejection, missing-chain `KeyError`, missing-active-site `ValueError`, determinism, CLI radius overrides, native-Python-type guarantees, `--max-candidates 0`, full trace schema, `RunConfig` validation.
- `tests/test_residue_input.py` — extended with unknown 3-letter code, whitespace handling, mixed separators.
- `tests/test_scoring.py` — extended with `normalised_distance` boundaries and single-row no-div-by-zero.

## Test summary

```text
pytest -q
79 passed
```

(8 v1 + 26 v2 + 45 Phase 2.)

## Verified demo commands

```bash
python -m enzypilot run \
    --pdb data/5xjh.pdb \
    --active-site SER160,ASP206,HIS237 \
    --objective thermostability \
    --enzyme-name PETase \
    --out-dir outputs/demo_thermostability

python -m enzypilot run \
    --pdb data/5xjh.pdb \
    --active-site SER160,ASP206,HIS237 \
    --objective activity_preservation \
    --enzyme-name PETase \
    --out-dir outputs/demo_activity_preservation

python -m enzypilot run-denovo \
    --motif-pdb data/5xjh.pdb \
    --motif-residues SER160,ASP206,HIS237 \
    --objective enzyme_scaffold \
    --dry-run \
    --enzyme-name PETase \
    --out-dir outputs/denovo_petase_motif
```

## Scientific honesty (Phase 2)

- No protein backbone, sequence, or structure is generated.
- No external tool is invoked. `shutil.which` is the only "detection" performed.
- Adapters refuse to set `executed=True` in dry-run.
- The de novo `limitations.md` and `denovo_protocol.md` explicitly state "No external tool was invoked" and "Executed by this run: **NO**" for every step.
- Every objective profile description in `enzypilot/objectives.py` now says what the profile does NOT cover, not just what it does.
- Test `test_denovo_dry_run_never_marks_executed` locks the no-fake-execution contract.

## Known limitations of this phase

- The generated RFdiffusion YAML and ProteinMPNN JSON follow common conventions; real tool syntax has changed across releases and may need user adjustment.
- "Tool detection" only checks `PATH`. We do not invoke the tools to confirm they actually work.
- The de novo "execute" path is intentionally not exposed. Promoting it from dry-run to real subprocess execution is a Stage 3 item in `FUTURE_RESEARCH.md`.
- The mutation-mode and de novo modes share residue-input parsing but otherwise have separate pipelines.
- `src/mutation_planner.py` and `src/report_writer.py` are still used by `app.py` (Streamlit) and by legacy tests; they are not deleted, but they should not be extended (treat as legacy).

## Suggested next tasks

- Port `app.py` Streamlit walkthrough to call `enzypilot.pipeline.run_pipeline` so the Streamlit and CLI paths share one code path.
- Vectorise `enzypilot/scoring.compute_neighbor_counts` and `src/pdb_analyzer.compute_distance_to_active_site` (both currently O(N²) Python loops).
- Add optional DSSP secondary-structure feature behind a flag.
- Add Stage 1 calibration harness from `FUTURE_RESEARCH.md`.
