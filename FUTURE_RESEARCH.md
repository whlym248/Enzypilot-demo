# Future Research

EnzyPilot 0.4 now has strict structure validation, structure_v2 descriptors,
a dry-run de novo workflow, and a small literature position-recovery
benchmark. The reference benchmark does not recover a reported beneficial
position in the top 20, so future work should focus on calibrated evidence
rather than adding more hand-written weights.

## Next research stages

1. Expand the literature panel with construct-level numbering audits, assay
   metadata, and enough eligible labels to make conditional metrics stable.
2. Add explicit biological-assembly selection and ligand relevance controls.
3. Add conservation and coevolution features from reproducible MSA pipelines.
4. Compare fixed heuristics with frozen protein-language-model and inverse
   folding baselines under leakage-safe family splits.
5. Add mutation-level choices only after calibrated FoldX/Rosetta or learned
   delta-delta-G evidence can be evaluated prospectively.
6. Implement RFdiffusion `.trb` mapping before enabling ProteinMPNN commands.
7. Wire external execution only behind pinned versions, preflight validation,
   timeouts, logs, resource limits, and explicit opt-in.
8. Pursue wet-lab collaboration only after retrospective metrics justify a
   small candidate set.

## Explicit non-goals

- presenting the current benchmark as evidence of predictive performance
- treating missing literature reports as failed mutations
- training a generative model without suitable data and compute
- claiming a designed enzyme without independent experimental validation
