# Scientific Limitations

## Positioning

EnzyPilot 0.3 is a planning, structural-feature, and protocol-generation
project. It is not a validated enzyme-design system, a trained protein model,
or a substitute for experimental evidence.

## Quantities not predicted

EnzyPilot does not estimate folding delta-delta-G, melting temperature,
kinetic constants, binding affinity, expression yield, aggregation,
experimental solubility, or wet-lab outcome.

`candidate_score` is a deterministic ranking score. It has no calibrated
probability interpretation and must not be compared across proteins as an
experimental performance scale.

## Mutation-mode limitations

- Active-site protection covers only user-specified residues.
- Residue names and PDB numbering are validated, but mapping from UniProt or
  literature numbering remains the user's responsibility.
- structure_v2 uses minimum heavy-atom distance, Shrake-Rupley SASA, contacts,
  B-factors, and optional DSSP. These are structural descriptors, not
  performance predictors.
- B-factors depend on the experimental structure and refinement protocol.
- Relative SASA uses reference maximum areas and does not predict solubility.
- Chain-interface detection is geometric; it does not prove the selected PDB
  assembly is biologically relevant.
- Hetero-atom proximity is a warning only. The tool cannot determine whether a
  ligand, metal, solvent, or crystallization additive is functionally relevant.
- GLY, PRO, and CYS positions are excluded. Strategies that introduce proline
  or engineered disulfides are outside the current output model.
- Residues are scored independently; epistasis is not represented.
- Candidate strategy labels are review prompts, not specific substitutions.

## DSSP

DSSP is optional. In `auto` mode the workflow records a feature-degradation
note and continues when DSSP is unavailable. In `required` mode the run fails
before output files are created.

## De novo mode

The de novo workflow:

- validates motif residues against the supplied PDB
- writes RFdiffusion-style and ProteinMPNN-style planning files
- detects optional executables on `PATH`
- never executes an external design tool in version 0.3

Generated configuration syntax may require adaptation for a specific external
tool release. No backbone, sequence, predicted structure, or successful design
is produced.

## Benchmark limitations

The literature benchmark measures whether reported beneficial positions are
ranked near the top. It does not:

- treat unreported positions as known negative mutations
- pool experimental effect sizes across papers
- treat combination variants as single-point evidence
- claim that position recovery demonstrates prospective predictive power

The PET-hydrolase macro summary and the external lipase case are reported
separately. Records with unresolved construct-to-PDB mapping remain visible
with exclusion reasons.

## Responsible use

Every candidate requires manual structural review and independent
computational and experimental validation. Only wet-lab measurements can
support claims about improved enzyme performance.
