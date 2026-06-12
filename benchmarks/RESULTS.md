# Reference benchmark result

The bundled panel was executed with DSSP disabled on EnzyPilot 0.3.0.

| Target | Mode | Labels | Recall@20 | MRR | Protection exclusion |
| --- | --- | ---: | ---: | ---: | ---: |
| IsPETase 5XJH | baseline | 2 | 0.00 | 0.000 | 1.00 |
| IsPETase 5XJH | structure_v2 | 2 | 0.00 | 0.013 | 0.50 |
| PHL7 7NEI | baseline | 4 | 0.00 | 0.005 | 0.75 |
| PHL7 7NEI | structure_v2 | 4 | 0.00 | 0.002 | 0.75 |
| LCC 4EB0 | baseline | 1 | 0.00 | 0.000 | 1.00 |
| LCC 4EB0 | structure_v2 | 1 | 0.00 | 0.000 | 1.00 |
| RML 3TGL | baseline | 3 | 0.00 | 0.007 | 0.33 |
| RML 3TGL | structure_v2 | 3 | 0.00 | 0.008 | 0.00 |

PET-hydrolase macro recall@20 was **0.00**.

This negative result is important: adding richer structural descriptors did
not make the current hand-weighted heuristic a useful recovery model for the
small literature panel. Many reported engineering positions are deliberately
removed by conservative active-site safeguards. The benchmark therefore
supports the project's cautious positioning as a planning workflow rather
than a validated mutation predictor.

The table is a reproducibility snapshot, not a frozen scientific result. Run
`enzypilot benchmark` to regenerate the full CSV, trace, feature ablations,
and comparison chart.
