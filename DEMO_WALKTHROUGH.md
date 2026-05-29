# Demo Walkthrough

## 2-Minute Demo Script

1. Open the app with `streamlit run app.py`.
2. Point out the warning: EnzyPilot generates redesign hypotheses for validation, not experimentally validated enzyme designs.
3. Use the default PETase goal: `Improve thermostability while preserving catalytic activity`.
4. Click **Run EnzyPilot Demo**.
5. Show the parsed goal JSON and the protected catalytic residues.
6. Show the candidate regions table and explain that these are review targets, not final mutations.
7. Show the validation plan and exported files.

## Example Input

```text
Improve thermostability while preserving catalytic activity
```

Demo metadata:

- Enzyme: PETase from *Ideonella sakaiensis*
- PDB: `5XJH`
- Chain: `A`
- Protected catalytic triad: Ser160, Asp206, His237

## Expected Output Sections

- Parsed goal JSON.
- Protected catalytic residues.
- Candidate regions for further validation.
- Risk level notes.
- Validation plan.
- Saved output paths.
- Download buttons for CSV, Markdown, and JSON trace.

## How To Explain The Scientific Logic

EnzyPilot uses structured metadata and a local PDB file to protect the known catalytic triad. It computes a simple CA-distance from each residue to the active-site residues. Residues close to the catalytic triad are treated as protected or higher risk. Farther residues may appear as candidate regions for follow-up review.

This is a traceable planning workflow. It does not model enzyme kinetics, binding affinity, or experimental thermostability.

## How To Explain Limitations

Use cautious language:

- Candidate regions are hypotheses for further validation.
- The CA-distance rule is a simple approximation.
- The workflow does not claim any mutation is validated.
- Any real redesign claim would require structural review, computational scoring, substrate-risk checks, and wet-lab experiments.
