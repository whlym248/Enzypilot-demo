# Future Research

EnzyPilot 0.3 now has strict structure validation, structure_v2 descriptors,
a dry-run de novo workflow, and a small literature position-recovery
benchmark. The reference benchmark does not recover a reported beneficial
position in the top 20, so future work should focus on calibrated evidence
rather than adding more hand-written weights.

## Next research stages

1. Expand the literature panel with construct-level numbering audits and
   explicit assay metadata.
2. Add conservation and coevolution features from reproducible MSA pipelines.
3. Compare fixed heuristics with frozen protein-language-model embeddings.
4. Train only after defining leakage-safe family splits and an appropriate
   negative-label policy.
5. Add prospective computational validation with FoldX/Rosetta and motif RMSD
   gates.
6. Wire real external-tool execution only behind version checks, timeouts,
   logs, and an explicit `--execute` opt-in.
7. Pursue wet-lab collaboration only after retrospective metrics justify a
   small candidate set.

## Explicit non-goals

- presenting the current benchmark as evidence of predictive performance
- treating missing literature reports as failed mutations
- training a generative model without suitable data and compute
- claiming a designed enzyme without independent experimental validation
