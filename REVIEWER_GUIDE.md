# Reviewer Guide

## What The Demo Does

EnzyPilot is a small AI for Science workflow demo for enzyme redesign planning. It connects a natural-language goal, PETase metadata, PDB structure analysis, active-site protection, residue-distance risk labels, candidate regions, and exported trace artifacts.

The core case is PETase from *Ideonella sakaiensis* using PDB `5XJH`. The goal is thermostability-oriented exploration while preserving catalytic activity.

## What The Demo Does Not Do

- It does not experimentally validate mutations.
- It does not predict true catalytic activity.
- It does not calculate binding affinity or enzyme kinetics.
- It does not replace RFdiffusion, Rosetta, FoldX, docking, ColabFold, or wet-lab experiments.
- It does not claim final enzyme designs.

Candidate residues are shown as hypotheses and candidate regions for further validation only.

## How To Run It

From Windows PowerShell or Anaconda Prompt:

```powershell
conda create -n enzypilot python=3.11 -y
conda activate enzypilot
pip install -r requirements.txt
python -m src.utils
pytest
streamlit run app.py
```

Then open the local Streamlit URL printed in the terminal.

## How To Inspect Outputs

After clicking **Run EnzyPilot Demo**, the app writes files to `outputs/` and provides download buttons.

- `outputs/candidate_mutations.csv`: candidate regions, distances, risk levels, rationale, and validation flags.
- `outputs/design_report.md`: cautious Markdown report with scientific rationale, risk analysis, limitations, and validation plan.
- `outputs/trace.json`: structured trace of input goal, metadata, thresholds, candidate labels, warnings, and limitations.

## Code Map

- `src/goal_parser.py`: deterministic goal parsing.
- `src/utils.py`: JSON loading and RCSB PDB download helper.
- `src/pdb_analyzer.py`: Biopython PDB parsing and CA-distance calculation.
- `src/mutation_planner.py`: risk classification and candidate-region selection.
- `src/report_writer.py`: Markdown report, JSON trace, and CSV export.
- `app.py`: Streamlit user interface.

## Review Notes

The key scientific safeguard is active-site protection. Ser160, Asp206, and His237 are protected and should not appear as candidate regions. The report and trace should state that outputs require validation and should not be interpreted as experimentally validated mutations.
