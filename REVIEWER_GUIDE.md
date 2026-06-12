# EnzyPilot 0.3 Reviewer Guide

## Five-minute review

```powershell
python -m pip install -e ".[dev]"
enzypilot doctor
ruff check .
pytest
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
- `trace.json` records `pipeline_version=enzypilot-0.3.0`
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

All `executed` fields must remain false.

Run the web application:

```powershell
streamlit run app.py
```

Confirm that Mutation, De Novo, and Benchmark tabs load. The application is
English-first and includes a Chinese explanation panel.

## Scientific interpretation

The project demonstrates structure parsing, reproducible feature computation,
conservative safety gates, workflow design, benchmark methodology, tests, and
transparent limitations. It does not demonstrate a trained protein model or
an experimentally validated enzyme.
