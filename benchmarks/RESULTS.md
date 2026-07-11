# Reference benchmark result

The bundled literature panel was executed with DSSP disabled on EnzyPilot
0.4.0. All 8 scoring runs completed successfully; no failed target was folded
into the aggregate.

| Target | Model | Labels | Eligible | Raw R@20 | Filtered R@20 | Eligible-only R@20 | Safety conflict | MRR |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| IsPETase 5XJH | baseline | 2 | 0 | 0.00 | 0.00 | n/a | 1.00 | 0.000 |
| IsPETase 5XJH | structure_v2 | 2 | 1 | 0.00 | 0.00 | 0.00 | 0.50 | 0.013 |
| PHL7 7NEI | baseline | 4 | 1 | 0.00 | 0.00 | 0.00 | 0.75 | 0.005 |
| PHL7 7NEI | structure_v2 | 4 | 1 | 0.00 | 0.00 | 0.00 | 0.75 | 0.002 |
| LCC 4EB0 | baseline | 1 | 0 | 0.00 | 0.00 | n/a | 1.00 | 0.000 |
| LCC 4EB0 | structure_v2 | 1 | 0 | 0.00 | 0.00 | n/a | 1.00 | 0.000 |
| RML 3TGL | baseline | 3 | 2 | 0.00 | 0.00 | 0.00 | 0.33 | 0.007 |
| RML 3TGL | structure_v2 | 3 | 3 | 0.00 | 0.00 | 0.00 | 0.00 | 0.008 |

For the PET-hydrolase group, structure_v2 macro raw recall@20,
safety-filtered recall@20, and eligible-only recall@20 were all **0.00**.
Only 2 of the 3 PET targets contribute to the eligible-only macro because LCC
has no literature label that survives the safeguards. The external RML case
is shown separately and is not pooled.

## Interpretation

This is a negative result. Richer structural descriptors did not make the
current hand-weighted heuristic a useful literature-position recovery model.
Safety conflict rates of 0.50 to 1.00 for the PET targets also show that a
conservative exclusion policy and retrospective recovery are different
objectives. Neither should be hidden inside the other.

An eligible-only value is `n/a` when no literature label survives the safety
rules. It is not converted to zero. The panel is small, contains no reliable
negative labels, and does not support prospective performance claims.

## Reproduce

```powershell
python -m enzypilot benchmark --dssp off --out-dir outputs/benchmark
```

The exact UI snapshot is stored in `reference_results.json`. A fresh run also
writes full CSV, trace, report, feature ablations, and an HTML comparison
chart.
