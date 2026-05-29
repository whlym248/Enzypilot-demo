# EnzyPilot: Traceable Enzyme Redesign Planning Agent

A lightweight AI4S workflow demo that turns an enzyme redesign goal into structural constraints, candidate mutation regions, risk analysis, and validation plan.

## Motivation

Enzyme redesign requires connecting natural-language goals, protein structure, active-site constraints, and validation tools. EnzyPilot demonstrates a small, traceable workflow for that handoff: from a user goal to protected residues, residue-distance analysis, cautious candidate regions, and exportable review artifacts.

The demo case is PETase from *Ideonella sakaiensis* (`5XJH`), with the goal of exploring thermostability-oriented redesign while preserving catalytic activity.

## What This Demo Does

- Parses a user redesign goal into structured objectives and constraints.
- Loads the PETase PDB structure.
- Protects active-site residues from mutation suggestions.
- Computes each residue's CA-distance to the active site.
- Suggests candidate mutation regions for further validation.
- Generates CSV, Markdown, and JSON trace outputs.

## What This Demo Does Not Do

- Does not experimentally validate mutations.
- Does not predict true catalytic activity.
- Does not replace RFdiffusion, Rosetta, FoldX, docking, or wet-lab experiments.
- Does not claim final enzyme designs.

Candidate residues are hypotheses for review and validation only.

## Quickstart

From Windows PowerShell or Anaconda Prompt:

```powershell
conda create -n enzypilot python=3.11 -y
conda activate enzypilot
pip install -r requirements.txt
python -m src.utils
streamlit run app.py
```

`python -m src.utils` downloads `data/5xjh.pdb` from RCSB if it is not already present.

To run tests:

```powershell
pytest
```

For submission and review notes, see `SUBMISSION_CHECKLIST.md`, `DEMO_WALKTHROUGH.md`, and `REVIEWER_GUIDE.md`.

## Reproducibility Notes

- Recommended runtime: Python 3.11 in a conda environment.
- The deterministic workflow does not require an LLM API key.
- The PETase case metadata is stored in `data/petase_metadata.json`.
- The PDB input is `data/5xjh.pdb`; if the file already exists, the downloader reuses it.
- Candidate selection uses fixed thresholds in `app.py`: 8.0 A protected radius, 14.0 A caution radius, and 12 maximum candidates.
- The JSON trace records the input goal, metadata, active-site residues, thresholds, candidate labels, warnings, and limitations.

## Example Input and Output

Example input goal:

```text
Improve thermostability while preserving catalytic activity
```

Protected catalytic triad:

```text
Ser160, Asp206, His237
```

Example output artifacts:

- `outputs/candidate_mutations.csv`: candidate regions with distance, risk level, rationale, and validation flag.
- `outputs/design_report.md`: cautious redesign planning report.
- `outputs/trace.json`: structured trace of inputs, metadata, thresholds, candidate labels, warnings, and limitations.

The app describes outputs as candidate regions for further validation, not validated mutations.

## Project Structure

```text
Enzypilot-demo/
|-- app.py
|-- README.md
|-- requirements.txt
|-- .env.example
|-- PROJECT_SPEC.md
|-- data/
|   |-- petase_metadata.json
|   `-- 5xjh.pdb
|-- src/
|   |-- goal_parser.py
|   |-- pdb_analyzer.py
|   |-- mutation_planner.py
|   |-- report_writer.py
|   |-- llm_client.py
|   `-- utils.py
|-- outputs/
|-- tests/
`-- examples/
```

## Scientific Assumptions

- Uses CA-distance to the active site as a simple structural approximation.
- Uses PETase `5XJH` as the demonstration structure.
- Protects the PETase catalytic triad: Ser160, Asp206, His237.
- Treats residues near the active site as higher risk for catalytic disruption.
- Treats farther residues as candidate regions only, not final mutation recommendations.

## Future Work

- Add FoldX/Rosetta stability scoring.
- Add ColabFold mutant structure prediction.
- Add docking-based substrate-binding risk checks.
- Extend beyond PETase to other enzyme targets.

## Limitations

EnzyPilot is a planning demo, not a validated enzyme design platform. It does not estimate true enzyme kinetics, substrate binding, expression, solubility, or experimental thermostability. The current distance model is intentionally simple and should be used only to make the workflow traceable.

Any candidate region produced by this demo requires expert structural review, computational follow-up, and wet-lab validation before making scientific or engineering claims.
