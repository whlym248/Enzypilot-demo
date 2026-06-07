"""Traceable mutation-region planning logic.

This module classifies residue-level redesign risk using deterministic rules
and simple CA-distance evidence. It proposes candidate regions for further
validation only; it does not recommend final mutations or claim experimental
improvement.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


SPECIAL_STRUCTURAL_RESIDUES = {"GLY", "PRO", "CYS"}
OUTPUT_COLUMNS = [
    "residue_label",
    "residue_name",
    "residue_number",
    "min_distance_to_active_site",
    "risk_level",
    "editable",
    "suggested_strategy",
    "rationale",
    "validation_required",
]


def plan_candidate_regions(
    residue_df: pd.DataFrame,
    active_site_numbers: list[int],
    objective: str = "thermostability",
    protect_radius: float = 8.0,
    caution_radius: float = 14.0,
    max_candidates: int = 12,
) -> pd.DataFrame:
    """Classify residue risk and return cautious candidate mutation regions.

    The planner uses distance from active-site CA atoms as a simple demo
    approximation. It is not a full biophysical model and does not predict real
    thermostability, activity, or experimental success.

    Args:
        residue_df: DataFrame containing residue identity and
            `min_distance_to_active_site`.
        active_site_numbers: Residue numbers that must be protected.
        objective: Planning objective label, such as "thermostability".
        protect_radius: CA-distance threshold for high-risk active-site
            neighborhood residues.
        caution_radius: CA-distance threshold for medium-risk residues.
        max_candidates: Maximum number of editable candidate rows to return.

    Returns:
        DataFrame of candidate residues or regions for further validation.
        Exact mutations are intentionally not recommended.

    Raises:
        ValueError: If required input columns are missing.
    """
    required_columns = {
        "residue_name",
        "residue_number",
        "residue_label",
        "min_distance_to_active_site",
    }
    missing_columns = required_columns - set(residue_df.columns)
    if missing_columns:
        missing = ", ".join(sorted(missing_columns))
        raise ValueError(f"residue_df is missing required columns: {missing}")

    active_site_set = set(active_site_numbers)
    classified_rows: list[dict[str, object]] = []

    for row in residue_df.itertuples(index=False):
        residue_number = int(row.residue_number)
        distance = float(row.min_distance_to_active_site)

        if residue_number in active_site_set:
            risk_level: str = "protected"
            editable: bool | str = False
            reason = "User-specified active-site residue; locked out of candidates."
        elif distance <= protect_radius:
            risk_level = "high"
            editable = False
            reason = "Near active site; mutation may disrupt catalytic activity."
        elif distance <= caution_radius:
            risk_level = "medium"
            editable = "caution"
            reason = "Moderate distance from active site; requires careful validation."
        else:
            risk_level = "lower"
            editable = True
            reason = (
                "Far from active site by CA-distance approximation; possible "
                f"candidate region for {objective}-oriented exploration."
            )

        classified_rows.append(
            {
                "residue_label": row.residue_label,
                "residue_name": row.residue_name,
                "residue_number": residue_number,
                "min_distance_to_active_site": distance,
                "risk_level": risk_level,
                "editable": editable,
                "suggested_strategy": (
                    "Consider conservative or stability-oriented substitutions "
                    "only after structural review."
                ),
                "rationale": reason,
                "validation_required": True,
            }
        )

    classified_df = pd.DataFrame(classified_rows, columns=OUTPUT_COLUMNS)
    if classified_df.empty:
        return classified_df

    candidate_df = classified_df[
        (classified_df["editable"] == True)
        & (~classified_df["residue_name"].str.upper().isin(SPECIAL_STRUCTURAL_RESIDUES))
    ].copy()

    return (
        candidate_df.sort_values(
            by=["min_distance_to_active_site", "residue_number"],
            ascending=[False, True],
        )
        .head(max_candidates)
        .reset_index(drop=True)
    )


def build_mutation_plan(parsed_goal: dict, pdb_summary: dict) -> dict:
    """Legacy planning placeholder.

    DO NOT extend. This function returns generic structural-region notes
    derived from the input only — it does NOT inspect the structure or
    compute candidate regions. The modern code path is
    ``enzypilot.pipeline.run_pipeline``; new callers should use that.

    Kept because ``app.py`` (Streamlit) and ``tests/test_smoke.py`` still
    consume it.
    """
    protected_residues = pdb_summary.get("protected_residues", [])
    enzyme_name = pdb_summary.get("enzyme_name", "the target enzyme")
    pdb_id = pdb_summary.get("pdb_id", "the provided PDB")

    candidate_regions: list[dict[str, str]] = [
        {
            "region": "(no structural candidate regions computed by this legacy helper)",
            "rationale": (
                "build_mutation_plan does not compute candidate regions from the "
                "structure. Use enzypilot.pipeline.run_pipeline for the "
                "interpretable per-residue scoring path."
            ),
            "risk_level": "unknown",
        }
    ]

    return {
        "planning_mode": "legacy_region_placeholder",
        "protected_residues": protected_residues,
        "candidate_regions": candidate_regions,
        "excluded_actions": [
            "Do not mutate the user-specified active-site residues.",
            "Do not present candidates as validated designs.",
            "Do not claim preserved activity without validation.",
        ],
        "next_steps": [
            f"Inspect the provided structure ({pdb_id}) in 3D.",
            "Calculate distances from the user-supplied active-site residues.",
            "Filter candidate regions outside the active-site neighbourhood.",
            f"Review literature for {enzyme_name} before proposing specific mutations.",
        ],
        "goal_objectives": parsed_goal.get("objectives", []),
    }


if __name__ == "__main__":
    from src.pdb_analyzer import analyze_pdb

    project_root = Path(__file__).resolve().parents[1]
    pdb_path = project_root / "data" / "5xjh.pdb"
    active_site_numbers = [160, 206, 237]

    analyzed_residues = analyze_pdb(
        pdb_path=str(pdb_path),
        chain_id="A",
        active_site_numbers=active_site_numbers,
    )
    candidates = plan_candidate_regions(
        residue_df=analyzed_residues,
        active_site_numbers=active_site_numbers,
    )

    print("Candidate regions:")
    print(candidates)

    protected_labels = {"SER160", "ASP206", "HIS237"}
    candidate_labels = set(candidates["residue_label"].tolist())
    protected_absent = protected_labels.isdisjoint(candidate_labels)
    print(
        "\nProtected active-site candidates excluded: "
        f"{protected_absent} ({', '.join(sorted(protected_labels))})"
    )
