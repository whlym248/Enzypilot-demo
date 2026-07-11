"""CPU-friendly structural features used by the structure_v2 scorer."""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from Bio.PDB.DSSP import DSSP, residue_max_acc
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ShrakeRupley

from .structure import ResolvedResidue, first_model, residue_dataframe


MAX_ASA = residue_max_acc["Sander"]
CONTACT_RADIUS = 10.0


def _heavy_atom_coordinates(residue: Any) -> np.ndarray:
    coords = [
        atom.coord.astype(float)
        for atom in residue.get_atoms()
        if str(atom.element).upper() != "H"
    ]
    return np.asarray(coords, dtype=float)


def _minimum_distance(left: np.ndarray, right: np.ndarray) -> float:
    if left.size == 0 or right.size == 0:
        return float("nan")
    delta = left[:, None, :] - right[None, :, :]
    return float(np.sqrt(np.sum(delta * delta, axis=2)).min())


def _percentile_ranks(values: pd.Series) -> pd.Series:
    if values.empty:
        return values.astype(float)
    return values.rank(method="average", pct=True).astype(float)


def _dssp_features(
    model: Any,
    pdb_path: str,
    chain_id: str,
    mode: str,
) -> tuple[dict[tuple[str, int, str], tuple[str, float]], list[str]]:
    if mode not in {"auto", "off", "required"}:
        raise ValueError("dssp mode must be one of: auto, off, required")
    if mode == "off":
        return {}, ["DSSP disabled by configuration."]

    executable = shutil.which("mkdssp") or shutil.which("dssp")
    if executable is None:
        if mode == "required":
            raise RuntimeError(
                "DSSP was required but neither 'mkdssp' nor 'dssp' is on PATH."
            )
        return {}, ["DSSP not found; secondary structure features were omitted."]

    try:
        result = DSSP(
            model,
            pdb_path,
            dssp=executable,
            file_type=Path(pdb_path).suffix.lstrip(".").upper() or "PDB",
        )
    except Exception as exc:
        if mode == "required":
            raise RuntimeError(f"DSSP execution failed: {exc}") from exc
        return {}, [f"DSSP execution failed; features were omitted: {exc}"]

    features: dict[tuple[str, int, str], tuple[str, float]] = {}
    for key in result.keys():
        chain, residue_id = key
        if chain != chain_id:
            continue
        record = result[key]
        features[(chain, int(residue_id[1]), str(residue_id[2]).strip())] = (
            str(record[2]),
            float(record[3]),
        )
    return features, [f"DSSP features loaded using {executable}."]


def compute_structure_features(
    structure: Any,
    pdb_path: str,
    chain_id: str,
    active_residues: list[ResolvedResidue],
    dssp_mode: str = "auto",
    structure_kind: str = "experimental",
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Return residue-level structural features and provenance metadata."""
    model = first_model(structure)
    chain = model[chain_id]
    frame = residue_dataframe(chain).reset_index(drop=True)
    residues = frame["_residue"].tolist()
    active_ids = {residue.residue_id for residue in active_residues}
    active_objects = [residue for residue in residues if residue.id in active_ids]

    if len(active_objects) != len(active_ids):
        raise ValueError("Validated active-site residues could not be resolved.")

    active_ca = np.asarray([residue["CA"].coord for residue in active_objects])
    active_heavy = np.concatenate(
        [_heavy_atom_coordinates(residue) for residue in active_objects],
        axis=0,
    )

    ca_coords = frame[["x", "y", "z"]].to_numpy(dtype=float)
    ca_delta = ca_coords[:, None, :] - active_ca[None, :, :]
    frame["min_distance_to_active_site"] = np.sqrt(
        np.sum(ca_delta * ca_delta, axis=2)
    ).min(axis=1)

    frame["heavy_atom_distance_to_active_site"] = [
        _minimum_distance(_heavy_atom_coordinates(residue), active_heavy)
        for residue in residues
    ]

    representative = []
    for residue in residues:
        atom = residue["CB"] if "CB" in residue else residue["CA"]
        representative.append(atom.coord.astype(float))
    representative_array = np.asarray(representative)
    contact_delta = (
        representative_array[:, None, :] - representative_array[None, :, :]
    )
    contact_distances = np.sqrt(np.sum(contact_delta * contact_delta, axis=2))
    frame["cb_contact_count"] = (
        (contact_distances <= CONTACT_RADIUS).sum(axis=1) - 1
    ).astype(int)

    frame["mean_bfactor"] = [
        float(np.mean([atom.bfactor for atom in residue.get_atoms()]))
        for residue in residues
    ]
    frame["bfactor_percentile"] = _percentile_ranks(frame["mean_bfactor"])
    if structure_kind == "predicted":
        frame["bfactor_semantics"] = "plddt_confidence"
        frame["coordinate_confidence"] = (
            frame["mean_bfactor"].astype(float) / 100.0
        ).clip(0.0, 1.0)
        rigidity_available = False
        bfactor_note = (
            "Predicted-structure confidence was found in the B-factor field; "
            "rigidity scoring was disabled."
        )
    elif structure_kind == "experimental":
        frame["bfactor_semantics"] = "experimental_bfactor"
        frame["coordinate_confidence"] = float("nan")
        rigidity_available = True
        bfactor_note = (
            "Experimental B-factor percentile was enabled as a coarse rigidity proxy."
        )
    else:
        frame["bfactor_semantics"] = "unknown"
        frame["coordinate_confidence"] = float("nan")
        rigidity_available = False
        bfactor_note = (
            "Structure type was unknown; B-factor rigidity scoring was disabled."
        )
    frame["rigidity_available"] = rigidity_available

    ShrakeRupley().compute(structure, level="R")
    frame["sasa"] = [float(getattr(residue, "sasa", 0.0)) for residue in residues]
    frame["relative_sasa"] = [
        min(float(sasa) / float(MAX_ASA.get(name, 200.0)), 1.0)
        for sasa, name in zip(frame["sasa"], frame["residue_name"], strict=True)
    ]

    other_chain_atoms = []
    hetero_atoms = []
    for model_chain in model:
        for residue in model_chain:
            coords = _heavy_atom_coordinates(residue)
            if coords.size == 0:
                continue
            if is_aa(residue, standard=True):
                if str(model_chain.id) != chain_id:
                    other_chain_atoms.extend(coords)
            elif residue.id[0] != "W":
                hetero_atoms.extend(coords)

    other_array = np.asarray(other_chain_atoms, dtype=float)
    hetero_array = np.asarray(hetero_atoms, dtype=float)
    frame["min_distance_to_other_chain"] = [
        _minimum_distance(_heavy_atom_coordinates(residue), other_array)
        for residue in residues
    ]
    frame["min_distance_to_hetero"] = [
        _minimum_distance(_heavy_atom_coordinates(residue), hetero_array)
        for residue in residues
    ]

    dssp, dssp_notes = _dssp_features(
        model=model,
        pdb_path=pdb_path,
        chain_id=chain_id,
        mode=dssp_mode,
    )
    secondary: list[str] = []
    dssp_rsa: list[float] = []
    for row in frame.itertuples(index=False):
        value = dssp.get(
            (chain_id, int(row.residue_number), str(row.insertion_code))
        )
        if value is None:
            secondary.append("")
            dssp_rsa.append(float("nan"))
        else:
            secondary.append(value[0])
            dssp_rsa.append(value[1])
    frame["secondary_structure"] = secondary
    frame["dssp_rsa"] = dssp_rsa

    frame = frame.drop(columns=["_residue"])
    metadata = {
        "feature_set": "structure_v2",
        "enabled_features": [
            "ca_active_site_distance",
            "heavy_atom_active_site_distance",
            "shrake_rupley_sasa",
            "relative_sasa",
            "cb_contact_count",
            "mean_bfactor",
            "bfactor_percentile",
            "other_chain_distance",
            "hetero_distance",
        ],
        "optional_features": {
            "dssp": bool(dssp),
        },
        "disabled_scoring_features": (
            [] if rigidity_available else ["rigidity"]
        ),
        "bfactor_semantics": str(frame["bfactor_semantics"].iloc[0]),
        "notes": [*dssp_notes, bfactor_note],
    }
    if dssp:
        metadata["enabled_features"].extend(["dssp_secondary_structure", "dssp_rsa"])
    return frame, metadata
