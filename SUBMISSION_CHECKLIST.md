# Submission Checklist

Use this checklist before uploading or sharing the EnzyPilot demo.

## Files To Submit

- `app.py`
- `README.md`
- `PROJECT_SPEC.md`
- `proposal_500_words.md`
- `SUBMISSION_CHECKLIST.md`
- `DEMO_WALKTHROUGH.md`
- `REVIEWER_GUIDE.md`
- `requirements.txt`
- `.env.example`
- `data/petase_metadata.json`
- `data/5xjh.pdb` if allowed by the submission format, or note that it can be downloaded with `python -m src.utils`
- `src/`
- `tests/`
- `examples/`
- `outputs/candidate_mutations.csv`
- `outputs/design_report.md`
- `outputs/trace.json`

## Files Not To Submit

- `.env`
- API keys or secrets
- `.streamlit/secrets.toml`
- `__pycache__/`
- `.pytest_cache/`
- `.venv/`
- `env/`
- `*.pyc`
- local logs such as `outputs/*.log` and `outputs/*.err`
- temporary files such as `*.tmp`, `*.temp`, and editor backup files

## Commands To Verify The Demo

Run from the project root:

```powershell
conda create -n enzypilot python=3.11 -y
conda activate enzypilot
pip install -r requirements.txt
pytest
python -m src.goal_parser
python -m src.utils
python -m src.pdb_analyzer
python -m src.mutation_planner
python -m src.report_writer
streamlit run app.py
```

`python -m src.utils` downloads `data/5xjh.pdb` if it is missing. The PDB analysis commands require `biopython` from `requirements.txt`.

## Screenshot Checklist

- App landing page with the scientific warning visible.
- Input box showing the PETase thermostability goal.
- Parsed goal JSON.
- Protected catalytic residues table with Ser160, Asp206, and His237.
- Candidate regions for further validation table.
- Risk level notes and validation plan.
- Saved output file paths and download buttons.

## Final Manual Checks

- No statement says candidate residues are experimentally validated.
- No statement says a candidate will improve thermostability or activity.
- Active-site residues Ser160, Asp206, and His237 are excluded from candidates.
- `outputs/design_report.md` includes limitations and validation plan.
- `outputs/trace.json` includes thresholds, warnings, and limitations.
- No `.env`, secrets, cache folders, or local environment folders are included.
