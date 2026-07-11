# EnzyPilot 0.4 Reviewer Guide

## Five-minute review

```powershell
python -m pip install -e ".[dev]"
enzypilot doctor
python -m ruff check .
python -m pytest
```

Run the mutation workflow:

```powershell
enzypilot run `
  --pdb data/5xjh.pdb `
  --active-site SER160,ASP206,HIS237 `
  --objective thermostability `
  --scoring-version structure_v2 `
  --dssp off `
  --out-dir outputs/reviewer_mutation
```

Verify:

- the run analyses 263 residues in chain A
- SER160, ASP206, and HIS237 are absent from candidates
- the CSV contains heavy-atom distance, SASA, B-factor, contacts, and strategy
- `trace.json` records `pipeline_version=enzypilot-0.4.0`, input SHA-256, and
  detected/effective structure type
- `feature_provenance` explains whether DSSP was available

Try an invalid residue:

```powershell
enzypilot run --pdb data/5xjh.pdb --active-site ALA160
```

The command must fail with an identity-mismatch message and no result
directory.

Run de novo dry-run:

```powershell
enzypilot run-denovo `
  --motif-pdb data/5xjh.pdb `
  --motif-residues SER160,ASP206,HIS237 `
  --out-dir outputs/reviewer_denovo
```

All `executed` fields must remain false. RFdiffusion should have a Hydra
override command template; ProteinMPNN must report
`blocked_on_rfdiffusion_residue_mapping`.

Run the benchmark:

```powershell
enzypilot benchmark --dssp off --out-dir outputs/reviewer_benchmark
```

Verify that all 8 scoring runs succeed, `complete=true`, and raw,
safety-filtered, and conditional metrics are reported separately.

Run the web application:

```powershell
streamlit run app.py
```

Confirm that Plan, Evidence, and Experimental tabs load. Run the PETase plan,
inspect Candidates / Structure context / Audit trail, then change an input and
confirm the old result is hidden. The application is English-first and
includes a Chinese scope statement.

## Scientific interpretation

The project demonstrates structure parsing, reproducible feature computation,
conservative safety gates, workflow design, benchmark methodology, tests, and
transparent limitations. It does not demonstrate a trained protein model or
an experimentally validated enzyme.

## Verified 0.4 release state

Observed on Windows with Python 3.13.9 on 2026-07-11:

- `python -m ruff check .`: passed
- `python -m pytest -q`: 111 passed
- package coverage: 90.44% (80% gate)
- final literature benchmark: 8/8 runs successful and reference snapshot match
- wheel: `enzypilot-0.4.0-py3-none-any.whl`, with both benchmark JSON files
- Streamlit: desktop and 390px mobile Plan / Evidence / Experimental views
  inspected without overlapping controls
