# Release Checklist

## Automated checks

```powershell
python -m pip install -e ".[dev]"
ruff check .
pytest
pytest --cov=enzypilot --cov-report=term-missing --cov-fail-under=80
python -m enzypilot doctor
```

## Manual checks

- `python -m enzypilot run --help` works in a GBK console.
- `ALA160` against PETase fails with an identity-mismatch message.
- invalid mutation and motif inputs leave no output directory.
- the PETase catalytic triad never appears in candidate output.
- Streamlit Mutation and De Novo demo buttons complete successfully.
- changing a Streamlit input hides the previous mutation result.
- Benchmark data contains DOI, numbering mapping, evidence grade, and
  exclusion reason for every record.
- Benchmark exits non-zero when any target run fails and records
  `complete=false`.
- Predicted structures do not use pLDDT as an experimental rigidity signal.
- De novo ProteinMPNN plans remain blocked until generated residue mappings
  exist.
- Combination mutations are not included as single-point labels.
- README and limitations do not claim predictive or experimental success.

## Do not publish

- `.env` files or secrets
- virtual environments and caches
- temporary benchmark downloads
- generated runtime outputs unless intentionally selected as a reproducibility
  snapshot
