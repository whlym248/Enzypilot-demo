# EnzyPilot Redesign Planning Report

## User Goal
Improve thermostability while preserving catalytic activity

## Parsed Objective and Constraints

**Objectives**
- thermostability

**Constraints**
- preserve catalytic activity

## PETase Case Information

- Enzyme: PETase
- Organism: Ideonella sakaiensis
- PDB ID: 5XJH
- Chain: A
- Design goal: Improve thermostability while preserving catalytic activity

## Protected Active-Site Residues
- Ser160 (SER160): catalytic nucleophile
- Asp206 (ASP206): catalytic acid/base support
- His237 (HIS237): catalytic histidine

## Candidate Regions for Further Validation

| residue_label | min_distance_to_active_site | risk_level | suggested_strategy | rationale |
| --- | --- | --- | --- | --- |
| SER141 | 35.6 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| SER142 | 34.87 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| THR140 | 32.75 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| ASN37 | 32.6 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| ASN73 | 32.56 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| GLU292 | 31.78 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| TYR146 | 31.72 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| SER31 | 31.33 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| SER143 | 31.33 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| MET33 | 30.79 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| ALA74 | 30.77 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |
| THR72 | 30.75 | lower | Consider conservative or stability-oriented substitutions only after structural review. | Far from active site by CA-distance approximation; possible candidate region for thermostability-oriented exploration. |

These are candidate regions for further validation, not final mutations.

## Scientific Rationale

Candidate regions are selected from structured residue-distance data. The current demo uses CA-distance from protected active-site residues as a simple planning approximation.

## Risk Analysis

Residues near the catalytic triad are treated as protected or higher risk. Farther residues may be considered lower-risk candidate regions, but they still require validation and should not be described as successful mutations.

## Validation Plan

1. **Review candidate residues in 3D structure**
   - Purpose: Confirm candidates are not part of the catalytic triad or active-site neighborhood.
   - Output: Human-reviewed structural notes for each candidate region.
   - Limitation: Visual inspection does not prove stability or activity effects.
2. **Predict mutant structures with AlphaFold/ColabFold**
   - Purpose: Generate structural hypotheses for selected variants after expert review.
   - Output: Predicted structures for follow-up comparison.
   - Limitation: Predicted structures are models and are not experimental validation.
3. **Estimate stability change with FoldX/Rosetta or another suitable method**
   - Purpose: Prioritize variants using computational stability estimates.
   - Output: Approximate stability scores or ranked hypotheses.
   - Limitation: Stability scores are method-dependent and can disagree with experiments.
4. **Check substrate-binding or active-site disruption risk**
   - Purpose: Reduce the chance of selecting variants that interfere with catalysis.
   - Output: Risk notes for active-site geometry and substrate-access concerns.
   - Limitation: Binding and activity effects require dedicated modeling and experiments.
5. **Prioritize candidates for wet-lab validation**
   - Purpose: Select a small, reviewable set of hypotheses for experimental testing.
   - Output: Review shortlist with caveats and assay plan.
   - Limitation: Only wet-lab experiments can support performance claims.

## Limitations

- Candidate regions are not experimentally validated mutation recommendations.
- This demo does not calculate binding affinity or true enzyme kinetics.
- Further validation with AlphaFold/ColabFold, FoldX/Rosetta, docking, and wet-lab experiments is required.
- Candidate regions are hypotheses that require validation before any performance claim.

No literature evidence, assay result, or experimental validation is introduced by this report.