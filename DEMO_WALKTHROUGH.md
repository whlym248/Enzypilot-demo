# Demo Walkthrough

## Two-minute script

1. Run `streamlit run app.py`.
2. Point out the warning that EnzyPilot is a planning tool, not a validated
   design platform.
3. In **Mutation**, keep the bundled PETase demo and click **Run mutation
   analysis**.
4. Show the residue count, candidate count, strategy labels, score plot, and
   three-dimensional C-alpha map.
5. Explain that structure_v2 uses heavy-atom distance, SASA, contacts,
   B-factor, interface context, hetero-atom warnings, and optional DSSP.
6. In **De Novo**, generate the protocol and show that every external tool is
   marked `executed=false`.
7. In **Benchmark**, explain the evidence policy and the openly reported
   negative reference result.

## Key message

The strongest part of EnzyPilot is not a claim of predictive performance. It
is the traceable handoff from validated structural input to conservative
candidate ranking, explicit limitations, reproducible artefacts, and an
evaluation that is willing to report poor recovery.
