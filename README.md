# EnzyPilot 0.3

EnzyPilot is a local, deterministic enzyme-engineering planning toolkit. It
combines interpretable residue-level structural features, conservative safety
filters, dry-run de novo protocol generation, and a literature
position-recovery benchmark.

> EnzyPilot is not a validated enzyme-design platform. It does not predict
> experimental success, generate a proven mutation, or replace expert review.

[中文快速上手](README_zh.md)

## Capabilities

### Mutation planning

`enzypilot run` accepts a local PDB file or PDB ID and a user-defined active
site. It validates residue identity and numbering before producing:

- `candidate_mutations.csv`
- `design_report.md`
- `trace.json`
- `limitations.md`

The default `structure_v2` scorer calculates:

- C-alpha and minimum heavy-atom distance to the active site
- Shrake-Rupley SASA and relative SASA
- C-beta contact count, using C-alpha for glycine
- mean residue B-factor and chain percentile
- distance to another protein chain
- distance to hetero atoms, ligands, and metals
- optional DSSP secondary structure and RSA

The output contains candidate **positions** and review strategy labels such as
`surface_charge_review` and `core_packing_review`. It does not select a
specific amino-acid replacement.

### De novo dry-run

`enzypilot run-denovo` validates motif residues against a local PDB and writes
RFdiffusion-style, ProteinMPNN-style, and validation planning artefacts.
External design tools are detected but never executed in this release.

### Literature benchmark

`enzypilot benchmark` compares the baseline and structure_v2 rankings on a
curated panel. It reports recall@5/10/20, MRR, rank percentile, protection
exclusion rate, random-baseline enrichment, and feature ablations.

Only clearly mapped, beneficial single-point records contribute to the main
metrics. Combination designs and unresolved numbering remain in the evidence
trace with explicit exclusion reasons.

The bundled reference run obtained PET-hydrolase macro recall@20 of **0.00**.
This negative result is reported openly in
[benchmarks/RESULTS.md](benchmarks/RESULTS.md): the hand-weighted heuristic is
not a validated mutation-recovery model.

### Unified web application

The Streamlit app provides three tabs:

- Mutation
- De Novo
- Benchmark

It supports PDB upload, PDB IDs, interactive Plotly charts, dry-run protocol
preview, benchmark comparisons, and ZIP downloads. Runtime artefacts are
written to temporary directories rather than the repository.

## Installation

Python 3.11 or newer is required.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
```

Run diagnostics:

```powershell
enzypilot doctor
```

DSSP is optional. If `mkdssp` or `dssp` is not on `PATH`, structure_v2
continues without secondary-structure features unless `--dssp required` was
selected.

## Quickstart

Mutation planning:

```powershell
enzypilot run `
  --pdb data/5xjh.pdb `
  --active-site SER160,ASP206,HIS237 `
  --objective thermostability `
  --scoring-version structure_v2 `
  --dssp auto `
  --out-dir outputs/demo_v2
```

Insertion codes use explicit caret syntax:

```text
SER160^A, ASP206, HIS237
```

De novo protocol:

```powershell
enzypilot run-denovo `
  --motif-pdb data/5xjh.pdb `
  --motif-residues SER160,ASP206,HIS237 `
  --objective enzyme_scaffold `
  --out-dir outputs/denovo_demo
```

Benchmark:

```powershell
enzypilot benchmark --dssp off --out-dir outputs/benchmark
```

Web application:

```powershell
streamlit run app.py
```

## Scoring modes

### `structure_v2` (default)

The default active-site safeguards use minimum heavy-atom distance:

- at or below 5 Angstrom: protected/high risk
- 5 to 10 Angstrom: caution
- at or below 5 Angstrom from another protein chain: excluded by default
- at or below 4 Angstrom from a hetero atom: warning only

The score combines active-site distance, relative SASA, B-factor-derived
rigidity, and a simple GLY/PRO/CYS safety term. Weights depend on the selected
objective and are recorded in `trace.json`.

### `baseline`

The baseline reproduces the earlier C-alpha distance and neighbour-density
heuristic. It is retained for comparison and benchmark ablation, not because
it is scientifically preferred.

## Scientific boundaries

EnzyPilot does not estimate:

- folding delta-delta-G or melting temperature
- catalytic rate, Michaelis constant, or binding affinity
- expression yield, aggregation, or experimental solubility
- mutation epistasis
- wet-lab outcome

SASA, B-factor, distance, and DSSP are structural descriptors, not performance
predictions. Interface detection is geometric and does not establish the
biological assembly. Hetero-atom proximity does not establish ligand
relevance or metal coordination.

See [SCIENTIFIC_LIMITATIONS.md](SCIENTIFIC_LIMITATIONS.md) for the complete
statement.

## Development

```powershell
ruff check .
pytest
pytest --cov=enzypilot --cov-report=term-missing --cov-fail-under=80
```

CI runs Ruff and the test suite on Windows and Linux with Python 3.11 and
3.13.

## Literature panel

- IsPETase / FAST-PETase:
  [Nature 2022](https://www.nature.com/articles/s41586-022-04599-z)
- PHL7:
  [Nature Communications 2023](https://www.nature.com/articles/s41467-023-37415-x)
- LCC:
  [Nature 2020](https://www.nature.com/articles/s41586-020-2149-4)
- Rhizomucor miehei lipase:
  [Applied and Environmental Microbiology](https://journals.asm.org/doi/10.1128/AEM.02129-17)

The external lipase case is reported separately and is not pooled into the
PET-hydrolase macro average.

## License

MIT
