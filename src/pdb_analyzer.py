"""PDB analysis utilities for EnzyPilot.

This module computes simple CA-to-CA residue distances to protected active-site
residues. The distances are a traceable demo approximation for planning only;
they are not a full biophysical model and do not predict real enzyme stability
or catalytic activity.
"""

from __future__ import annotations

from math import sqrt
from pathlib import Path
from typing import Any

import pandas as pd


def load_structure(pdb_path: str, structure_id: str = "protein") -> Any:
    """Load a PDB structure with Biopython.

    Args:
        pdb_path: Path to a local PDB file.
        structure_id: Identifier assigned to the parsed structure.

    Returns:
        A Biopython structure object.

    Raises:
        FileNotFoundError: If the PDB file does not exist.
    """
    path = Path(pdb_path)
    if not path.exists():
        raise FileNotFoundError(f"PDB file not found: {path}")

    from Bio.PDB import PDBParser

    parser = PDBParser(QUIET=True)
    return parser.get_structure(structure_id, str(path))


def get_residue_ca_coordinates(structure: Any, chain_id: str) -> pd.DataFrame:
    """Extract CA coordinates for standard amino acid residues in one chain.

    Residues without a CA atom are skipped. This is a lightweight structural
    feature extraction step for traceable planning, not a complete description
    of residue chemistry or protein stability.

    Args:
        structure: Biopython structure object.
        chain_id: Chain identifier to analyze.

    Returns:
        DataFrame with residue identity and CA coordinate columns.

    Raises:
        ValueError: If the structure has no models.
        KeyError: If the requested chain is not present in the first model.
    """
    first_model = next(structure.get_models(), None)
    if first_model is None:
        raise ValueError("Structure contains no models")

    if chain_id not in first_model:
        raise KeyError(f"Chain {chain_id!r} not found in structure")

    from Bio.PDB.Polypeptide import is_aa

    rows: list[dict[str, object]] = []
    for residue in first_model[chain_id]:
        if not is_aa(residue, standard=True) or "CA" not in residue:
            continue

        residue_name = residue.get_resname().strip()
        residue_number = int(residue.id[1])
        insertion_code = str(residue.id[2]).strip()
        ca_coord = residue["CA"].coord
        suffix = f"^{insertion_code}" if insertion_code else ""

        rows.append(
            {
                "chain_id": chain_id,
                "residue_name": residue_name,
                "residue_number": residue_number,
                "insertion_code": insertion_code,
                "residue_label": f"{residue_name}{residue_number}{suffix}",
                "x": float(ca_coord[0]),
                "y": float(ca_coord[1]),
                "z": float(ca_coord[2]),
            }
        )

    return pd.DataFrame(
        rows,
        columns=[
            "chain_id",
            "residue_name",
            "residue_number",
            "insertion_code",
            "residue_label",
            "x",
            "y",
            "z",
        ],
    )


def get_active_site_coordinates(
    residue_df: pd.DataFrame,
    active_site_numbers: list[int],
) -> pd.DataFrame:
    """Filter residue coordinates to the active-site residue numbers."""
    return residue_df[
        residue_df["residue_number"].isin(active_site_numbers)
    ].copy()


def compute_distance_to_active_site(
    residue_df: pd.DataFrame,
    active_site_df: pd.DataFrame,
) -> pd.DataFrame:
    """Add minimum CA distance from each residue to the active site.

    This uses CA-to-CA Euclidean distances as a simple demo approximation. It
    should not be interpreted as a real prediction of stability, activity, or
    mutation safety.

    Args:
        residue_df: DataFrame of residue CA coordinates.
        active_site_df: DataFrame of active-site residue CA coordinates.

    Returns:
        Copy of residue_df with `min_distance_to_active_site` added.

    Raises:
        ValueError: If no active-site residues are present in active_site_df.
    """
    if active_site_df.empty:
        raise ValueError("No active-site CA coordinates found for distance calculation")

    active_site_points = list(
        active_site_df[["x", "y", "z"]].itertuples(index=False, name=None)
    )

    def minimum_distance(row: pd.Series) -> float:
        residue_point = (float(row["x"]), float(row["y"]), float(row["z"]))
        distances = [
            sqrt(
                (residue_point[0] - active_point[0]) ** 2
                + (residue_point[1] - active_point[1]) ** 2
                + (residue_point[2] - active_point[2]) ** 2
            )
            for active_point in active_site_points
        ]
        return min(distances)

    analyzed_df = residue_df.copy()
    analyzed_df["min_distance_to_active_site"] = analyzed_df.apply(
        minimum_distance,
        axis=1,
    )
    return analyzed_df


def analyze_pdb(
    pdb_path: str,
    chain_id: str,
    active_site_numbers: list[int],
) -> pd.DataFrame:
    """Run the CA-distance analysis workflow for one PDB chain.

    The output is intended for cautious residue-risk planning only. It does not
    predict real thermostability effects or catalytic outcomes.
    """
    structure = load_structure(pdb_path)
    residue_df = get_residue_ca_coordinates(structure, chain_id)
    active_site_df = get_active_site_coordinates(residue_df, active_site_numbers)
    analyzed_df = compute_distance_to_active_site(residue_df, active_site_df)
    return analyzed_df.sort_values("residue_number").reset_index(drop=True)


def summarize_pdb_target(target: dict) -> dict:
    """Return a lightweight target summary for planning."""
    protected_residues = target.get("protected_residues", [])

    return {
        "pdb_id": target.get("pdb_id", "unknown"),
        "enzyme_name": target.get("enzyme_name", "unknown enzyme"),
        "protected_residues": protected_residues,
        "analysis_status": "metadata_only_placeholder",
        "notes": [
            "Catalytic residues are locked out from mutation planning.",
            "CA-distance analysis is available when a local PDB file is provided.",
        ],
    }


if __name__ == "__main__":
    demo_pdb_path = Path(__file__).resolve().parents[1] / "data" / "5xjh.pdb"
    demo_active_site_numbers = [160, 206, 237]

    result_df = analyze_pdb(
        pdb_path=str(demo_pdb_path),
        chain_id="A",
        active_site_numbers=demo_active_site_numbers,
    )
    active_rows = result_df[
        result_df["residue_number"].isin(demo_active_site_numbers)
    ]

    print("First 10 rows:")
    print(result_df.head(10))
    print("\nActive-site rows:")
    print(active_rows)
    print(f"\nTotal residues analyzed: {len(result_df)}")
