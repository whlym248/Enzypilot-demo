# Project Specification: EnzyPilot

> Historical note: this document defined the original PETase-only demo.
> EnzyPilot 0.4 preserves its scientific guardrails while adding strict
> residue validation, structure-aware B-factor semantics, provenance,
> layered benchmark metrics, executable-contract auditing, and a unified web
> application. The current public behavior is documented in `README.md` and
> the 0.4 audit is recorded in `AUDIT_0.4.md`.

## 1. Project Positioning

**Project name:** EnzyPilot: Traceable Enzyme Engineering Planning Workbench

EnzyPilot is a local, lightweight computational-science workbench that helps
plan enzyme redesign workflows in a transparent and auditable way. Its purpose
is to organize user goals, structural inputs, protected residues, risk labels,
candidate mutation regions, evidence, and cautious reports for human review.

EnzyPilot is **not** a validated enzyme design platform.

EnzyPilot must not claim that any suggested residue, region, or mutation will improve enzyme activity, thermostability, expression, solubility, or experimental performance. All outputs are planning hypotheses that require expert review and downstream validation.

The system should prioritize:

- Traceability over prediction claims.
- Conservative residue protection over aggressive mutation suggestions.
- Structured Python-generated evidence over free-form model invention.
- Clear limitations over overstated scientific confidence.

## 2. Scientific Case

The initial demo case is fixed and should be supported end-to-end:

- Enzyme: PETase from *Ideonella sakaiensis*
- PDB ID: `5XJH`
- Catalytic triad: Ser160, Asp206, His237
- Demo goal: improve thermostability while preserving catalytic activity

The system must treat Ser160, Asp206, and His237 as protected active-site residues. These residues must not be suggested as mutation candidates.

## 3. Workflow Requirements

The intended workflow is:

1. Parse user goal.
   - Extract objective labels such as thermostability improvement and activity preservation.
   - Preserve the original user goal text for traceability.

2. Load PDB structure.
   - Load or download the structure for PDB ID `5XJH`.
   - Use CPU-compatible Python tooling, such as Biopython.
   - Do not require GPU-dependent tools.

3. Identify protected residues.
   - Mark the catalytic triad as protected: Ser160, Asp206, His237.
   - Allow future extension for additional protected residues.
   - Exclude protected residues from candidate mutation lists.

4. Compute residue distance to active site.
   - Compute residue-level distance from each residue to the protected active-site residues.
   - Record the method used, such as minimum heavy-atom distance or CA-to-CA distance.
   - Store distances as structured data for downstream classification.

5. Classify residue risk.
   - Assign risk classes using deterministic rules based on distance and protection status.
   - Active-site residues must always be classified as protected.
   - Residues close to the active site should be marked as higher risk.
   - Surface or distant residues may be marked as lower-risk candidates, but only as hypotheses.

6. Suggest candidate mutation regions.
   - Suggest candidate residues or regions for further review.
   - Suggestions must be based on structured data produced by the Python workflow.
   - Suggestions must include rationale, risk label, distance evidence, and limitation notes.
   - The system must avoid claiming that candidates are optimal, validated, or guaranteed to work.

7. Generate a cautious report.
   - Summarize the target, goal, protected residues, risk classification, and candidate regions.
   - Include explicit limitations.
   - Include a validation plan for computational review and wet-lab follow-up.
   - Clearly state that all candidate mutations are hypotheses for further validation only.

8. Export trace artifacts.
   - Export a CSV table of residue-level analysis.
   - Export a Markdown report.
   - Export a JSON trace containing inputs, assumptions, rule thresholds, protected residues, candidates, and report metadata.

## 4. Guardrails

These guardrails are mandatory for all future implementation work:

- Never claim that a mutation is experimentally validated unless the project contains explicit user-provided evidence for that exact claim.
- Never invent literature evidence, citations, assay results, PDB annotations, or experimental outcomes.
- LLM output, if used, must be based only on structured data produced by Python modules in this project.
- LLM output must not introduce new residues, mutations, evidence, mechanisms, or claims that are absent from structured Python outputs.
- Candidate mutations or regions are hypotheses for further validation only.
- Active-site residues must be protected from mutation suggestions.
- Reports must include limitations and a validation plan.
- The app must remain runnable locally on Windows with conda.
- The app must not require GPU-dependent tools.

## 5. Expected Data Outputs

The residue-level CSV should eventually include fields such as:

- `pdb_id`
- `chain_id`
- `residue_number`
- `residue_name`
- `is_protected`
- `distance_to_active_site`
- `distance_method`
- `risk_class`
- `candidate_flag`
- `rationale`

The JSON trace should eventually include:

- User goal and parsed objectives.
- PDB ID and structure metadata.
- Protected residue list.
- Distance calculation method.
- Risk classification thresholds.
- Candidate selection rules.
- Candidate residues or regions.
- Generated report metadata.
- Scientific limitation statements.

The Markdown report should eventually include:

- Target summary.
- Goal summary.
- Protected active-site residues.
- Candidate residue or region table.
- Rationale for each candidate.
- Explicit limitations.
- Validation plan.

## 6. Success Criteria

The project is considered successful for the initial demo when:

- The app runs locally with `streamlit run app.py`.
- The project installs with standard Python tooling on Windows using conda.
- The PETase `5XJH` demo produces candidate residues or candidate regions.
- The active-site residues Ser160, Asp206, and His237 are protected and excluded from candidates.
- The report includes scientific limitations.
- The report includes a validation plan.
- The workflow can export CSV, Markdown, and JSON trace artifacts.
- The code remains simple, readable, and suitable for a resume/project demo.

## 7. Non-Goals

The initial EnzyPilot demo must not implement or imply:

- Experimentally validated enzyme design.
- Guaranteed thermostability improvement.
- Guaranteed preserved catalytic activity.
- Molecular dynamics simulation.
- Rosetta protocol execution.
- AlphaFold or protein language model inference.
- Docking or substrate binding simulation.
- Automated wet-lab protocol generation.
- GPU-dependent computation.

## 8. Implementation Guidance

Future coding prompts should treat this document as the project contract.

When adding features, prefer small deterministic Python modules with clear inputs and outputs:

- `goal_parser.py` should parse and preserve user intent.
- `pdb_analyzer.py` should load structures and compute residue-level structural features.
- `mutation_planner.py` should classify risk and select cautious candidates.
- `report_writer.py` should generate Markdown, CSV, and JSON outputs from structured data.
- `llm_client.py` should remain optional and must not bypass structured-data guardrails.

Every scientific claim in the user-facing report should be traceable to one of:

- User-provided input.
- Parsed PDB structure data.
- Deterministic rule output.
- Explicit limitation text.

If the system cannot support a claim with structured project data, it must omit the claim or label it as an uncertainty requiring validation.
