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
- Benchmark data contains DOI, numbering mapping, evidence grade, and
  exclusion reason for every record.
- Combination mutations are not included as single-point labels.
- README and limitations do not claim predictive or experimental success.

## Do not publish

- `.env` files or secrets
- virtual environments and caches
- temporary benchmark downloads
- generated runtime outputs unless intentionally selected as a reproducibility
  snapshot
