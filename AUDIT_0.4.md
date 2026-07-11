# EnzyPilot 0.4 Design and Audit

Audit date: 2026-07-11

## Executive decision

EnzyPilot is meaningful as a **traceable enzyme-engineering planning and
evaluation workbench**. Its useful product is not a mutation predictor. It is
the controlled handoff from a structural input to protected-residue checks,
reviewable candidate positions, explicit uncertainty, reproducible artefacts,
and an evaluation that can report failure honestly.

The mutation workflow is suitable for hypothesis triage and teaching. The
benchmark is suitable for internal evidence auditing. De Novo remains an
experimental protocol-contract generator and is intentionally unable to claim
or execute a design.

## Users and scenarios

| User | Useful job | Required human responsibility |
| --- | --- | --- |
| Computational enzyme engineer | Triage structurally distant or exposed positions before expensive scoring | Validate assembly, ligand relevance, numbering, and substitutions |
| Academic wet-lab team | Produce an auditable candidate-review packet | Select assays and treat every candidate as unvalidated |
| Student or portfolio reviewer | Inspect an end-to-end reproducible scientific workflow | Understand that heuristic ranking is not prediction |
| Platform engineer | Use the trace and contract formats as an integration boundary | Add real tools only with pinned versions and output validation |

EnzyPilot should not serve users who expect automatic amino-acid substitutions,
calibrated activity or stability predictions, order-ready sequences, or
unattended external-tool execution.

## Product maturity

| Surface | Status | What is real | What is not claimed |
| --- | --- | --- | --- |
| Plan | Reviewable prototype | PDB validation, deterministic descriptors, safeguards, ranking, provenance | Beneficial mutation or experimental effect |
| Evidence | Small reproducible audit | 4 targets, 8 complete scoring runs, layered metrics, failure status | Prospective validation or broad generalisation |
| Experimental | Gated contract | Motif validation, RFdiffusion override template, explicit blockers | Backbone, sequence, structure, or successful design |

## Competitive boundary

The closest tools are mostly complements rather than direct substitutes:

- [FoldX](https://foldxsuite.crg.eu/) provides a force field for energy
  calculations and protein design. It addresses mutation energetics that
  EnzyPilot does not compute.
- [Rosetta enzyme design](https://docs.rosettacommons.org/docs/latest/application_documentation/design/enzyme-design)
  performs ligand-aware redesign and catalytic-constraint optimisation. It is
  much more capable and operationally heavier than EnzyPilot's triage layer.
- [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) designs sequences for
  supplied backbones and supports parsed-PDB, chain-assignment, and
  fixed-position inputs. EnzyPilot currently produces only the audited handoff
  requirements for that stage.
- [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion) generates
  structures for tasks including motif scaffolding and binder design.
  EnzyPilot validates and records a motif-scaffolding command template but
  does not run the model.

EnzyPilot's differentiator is therefore provenance, conservative gating,
human-readable review, and evidence separation. Competing with the core
scientific engines on prediction quality would be the wrong product claim.

## Architecture

```text
PDB / PDB ID / upload
        |
        v
identity + chain + insertion-code validation
        |
        v
structure semantics + deterministic features + safeguards
        |
        +--> candidate positions + report + limitations + trace
        |
        +--> layered literature benchmark
        |
        +--> dry-run RFdiffusion contract
                   |
                   +--> BLOCKED ProteinMPNN mapping stage
```

The calculation path contains no LLM call. Structured Python outputs remain
the authority for every user-visible scientific statement.

## Findings closed in 0.4

| Severity | Finding | Resolution and evidence |
| --- | --- | --- |
| Critical | Baseline benchmark crashed while formatting optional `None` fields | Optional numbers now remain blank; baseline and structure_v2 complete 8/8 runs |
| High | Predicted pLDDT could be interpreted as experimental B-factor rigidity | Structure type is detected/overridden; predicted and unknown inputs disable rigidity |
| High | RFdiffusion contig used chain-break syntax and ProteinMPNN plan fabricated source-number fixed positions | Valid motif contig; official-style Hydra overrides; ProteinMPNN blocked on `.trb` mapping |
| High | Failed benchmark targets could still look like a completed negative result | Failure rows, counts, `complete`, and non-zero CLI exit are explicit |
| Medium | One recall number mixed scorer quality with conservative exclusions | Raw, filtered, and eligible-only metrics plus safety-conflict rate |
| Medium | Streamlit displayed stale results after input changes | Input fingerprints hide stale results; covered by AppTest |
| Medium | Upload preview created a new temporary directory on every rerun | One disposable root and content-addressed uploads per session |
| Medium | Results exposed snake_case fields and an undifferentiated C-alpha cloud | Human labels, ranked table, candidate/risk structure context, audit trail |
| Medium | Tracked runtime outputs represented an obsolete pipeline | Removed; benchmark reference is now a versioned, reproducible snapshot |

## Evidence result

The reference panel has 4 targets and 8 scoring runs. All runs completed.
For the PET-hydrolase group, structure_v2 macro raw, safety-filtered, and
eligible-only recall@20 are all 0.00. PET-target safety-conflict rates range
from 0.50 to 1.00. Only 2 of 3 PET targets contribute to the eligible-only
macro because one target has no literature label that survives the safeguards.

This evidence contradicts a predictive-product claim. It supports continued
development of the audit workflow and indicates that another hand-written
weight adjustment is not a sufficient next step.

## Residual risks

1. The literature panel is too small and sparse for model selection.
2. Literature numbering and construct mapping still require manual curation.
3. Biological assembly and ligand relevance are not established automatically.
4. The heuristic has no calibrated probability or effect-size interpretation.
5. No substitution-level energetic, evolutionary, or epistatic model exists.
6. RFdiffusion syntax is release-sensitive and has not been executed in CI.
7. ProteinMPNN residue mapping is specified but not implemented.
8. No prospective computational or wet-lab validation exists.

## Next implementation order

1. Expand the evidence panel and lock construct-level numbering audits.
2. Add biological-assembly, ligand-selection, and conservation context.
3. Establish stronger frozen baselines before changing scoring weights.
4. Implement and test RFdiffusion `.trb` residue mapping in isolation.
5. Add pinned external-tool preflight checks and resource-aware job records.
6. Seek prospective validation only after retrospective metrics justify it.

## Release gates

The 0.4 release is acceptable only if all of the following hold:

- Ruff passes for the repository.
- The full test suite passes on the current workspace.
- Coverage for `enzypilot` remains at or above 80%.
- PETase active-site residues are excluded from candidates.
- Predicted structures do not receive B-factor rigidity scores.
- Benchmark failures produce `complete=false` and a non-zero CLI exit.
- De Novo never reports an external step as executed.
- ProteinMPNN remains blocked until generated residue mappings exist.
- Desktop and 390px mobile Streamlit layouts have no overlapping controls.

Commands and final observed results are recorded in `REVIEWER_GUIDE.md` and
`benchmarks/RESULTS.md`.
