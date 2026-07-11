"""Shared structure loading and residue validation.

Both mutation and de novo workflows use this module so residue numbering,
insertion codes, chain selection, and amino-acid identity are checked with the
same rules before any output artefacts are created.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd
from Bio.PDB.Polypeptide import is_aa

from src.pdb_analyzer import load_structure


@dataclass(frozen=True)
class ResolvedResidue:
    chain: str
    name: str
    number: int
    insertion_code: str
    label: str
    residue_id: tuple[str, int, str]

    def to_dict(self) -> dict[str, object]:
        return {
            "chain": self.chain,
            "name": self.name,
            "number": self.number,
            "insertion_code": self.insertion_code,
            "label": self.label,
        }


def first_model(structure: Any) -> Any:
    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError("Structure contains no models.")
    return model


def available_chains(structure: Any) -> list[str]:
    return [
        str(chain.id)
        for chain in first_model(structure)
        if any(is_aa(residue, standard=True) and "CA" in residue for residue in chain)
    ]


def load_pdb_with_chain(pdb_path: str, chain_id: str) -> tuple[Any, Any]:
    structure = load_structure(pdb_path)
    model = first_model(structure)
    if chain_id not in model:
        choices = ", ".join(available_chains(structure)) or "(none)"
        raise ValueError(
            f"Chain {chain_id!r} was not found. Available chains: {choices}."
        )
    return structure, model[chain_id]


def residue_dataframe(chain: Any) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for residue in chain:
        if not is_aa(residue, standard=True) or "CA" not in residue:
            continue
        insertion_code = str(residue.id[2]).strip()
        number = int(residue.id[1])
        name = residue.get_resname().strip().upper()
        suffix = f"^{insertion_code}" if insertion_code else ""
        ca = residue["CA"].coord
        rows.append(
            {
                "chain_id": str(chain.id),
                "residue_name": name,
                "residue_number": number,
                "insertion_code": insertion_code,
                "residue_label": f"{name}{number}{suffix}",
                "x": float(ca[0]),
                "y": float(ca[1]),
                "z": float(ca[2]),
                "_residue": residue,
            }
        )
    return pd.DataFrame(rows)


def validate_residue_references(
    structure: Any,
    chain_id: str,
    requested: list[dict[str, object]],
) -> tuple[pd.DataFrame, list[ResolvedResidue]]:
    """Resolve user residue references and reject ambiguity or name mismatch."""
    model = first_model(structure)
    if chain_id not in model:
        choices = ", ".join(available_chains(structure)) or "(none)"
        raise ValueError(
            f"Chain {chain_id!r} was not found. Available chains: {choices}."
        )

    frame = residue_dataframe(model[chain_id])
    if frame.empty:
        raise ValueError(f"Chain {chain_id!r} contains no standard amino acids.")

    resolved: list[ResolvedResidue] = []
    for item in requested:
        number = int(item["number"])
        requested_code = str(item.get("insertion_code") or "").strip().upper()
        matches = frame[frame["residue_number"] == number]
        if requested_code:
            matches = matches[matches["insertion_code"] == requested_code]

        if matches.empty:
            suffix = f"^{requested_code}" if requested_code else ""
            raise ValueError(
                f"Residue {number}{suffix} was not found in chain {chain_id!r}."
            )
        if len(matches) > 1 and not requested_code:
            codes = sorted(
                str(value) or "(blank)"
                for value in matches["insertion_code"].tolist()
            )
            raise ValueError(
                f"Residue number {number} is ambiguous in chain {chain_id!r}; "
                f"insertion codes are {codes}. Use syntax such as {number}^A."
            )

        row = matches.iloc[0]
        actual_name = str(row["residue_name"]).upper()
        requested_name = item.get("name")
        if requested_name and str(requested_name).upper() != actual_name:
            suffix = f"^{row['insertion_code']}" if row["insertion_code"] else ""
            raise ValueError(
                f"Residue identity mismatch at chain {chain_id} "
                f"{number}{suffix}: input says {str(requested_name).upper()}, "
                f"but the PDB contains {actual_name}."
            )

        insertion_code = str(row["insertion_code"])
        suffix = f"^{insertion_code}" if insertion_code else ""
        resolved.append(
            ResolvedResidue(
                chain=chain_id,
                name=actual_name,
                number=number,
                insertion_code=insertion_code,
                label=f"{actual_name}{number}{suffix}",
                residue_id=(" ", number, insertion_code or " "),
            )
        )
    return frame, resolved


def validate_local_pdb(path: str) -> Path:
    candidate = Path(path)
    if not candidate.exists() or not candidate.is_file():
        raise FileNotFoundError(f"PDB file not found: {candidate}")
    return candidate
