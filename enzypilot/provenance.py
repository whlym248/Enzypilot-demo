"""Structure-source semantics and reproducibility metadata."""

from __future__ import annotations

import hashlib
import platform
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

from . import __version__


STRUCTURE_KINDS = ("auto", "experimental", "predicted")
_PREDICTED_MARKERS = (
    "ALPHAFOLD",
    "COLABFOLD",
    "PREDICTED STRUCTURE",
    "PLDDT",
)
_DEPENDENCIES = (
    "biopython",
    "numpy",
    "pandas",
    "plotly",
    "requests",
    "streamlit",
)


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def detect_structure_kind(path: str | Path) -> tuple[str, str]:
    """Detect strong PDB markers without guessing from B-factor values."""
    lines = Path(path).read_text(encoding="ascii", errors="replace").splitlines()
    header_text = "\n".join(lines[:500]).upper()
    marker = next((item for item in _PREDICTED_MARKERS if item in header_text), None)
    if marker:
        return "predicted", f"predicted-structure marker: {marker}"
    if any(line.startswith("EXPDTA") for line in lines):
        return "experimental", "PDB EXPDTA record"
    return "unknown", "no experimental or predicted-structure marker found"


def resolve_structure_kind(
    path: str | Path,
    requested: str,
) -> dict[str, str]:
    if requested not in STRUCTURE_KINDS:
        raise ValueError(f"structure_kind must be one of {STRUCTURE_KINDS}")
    detected, evidence = detect_structure_kind(path)
    effective = detected if requested == "auto" else requested
    note = evidence
    if requested != "auto" and detected not in {"unknown", requested}:
        note = (
            f"User override selected {requested!r}, while automatic detection "
            f"found {detected!r} from {evidence}."
        )
    return {
        "requested": requested,
        "detected": detected,
        "effective": effective,
        "evidence": evidence,
        "note": note,
    }


def _package_versions() -> dict[str, str | None]:
    versions: dict[str, str | None] = {}
    for package in _DEPENDENCIES:
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    return versions


def collect_run_provenance(
    pdb_path: str | Path,
    source_label: str,
    structure_kind: str,
) -> dict[str, Any]:
    path = Path(pdb_path)
    lines = path.read_text(encoding="ascii", errors="replace").splitlines()
    kind = resolve_structure_kind(path, structure_kind)
    return {
        "input_structure": {
            "source": source_label,
            "file_name": path.name,
            "size_bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "header_record": next(
                (line.strip() for line in lines if line.startswith("HEADER")),
                None,
            ),
            "latest_revision_record": next(
                (line.strip() for line in lines if line.startswith("REVDAT")),
                None,
            ),
            "structure_kind": kind,
        },
        "software": {
            "enzypilot": __version__,
            "python": platform.python_version(),
            "python_implementation": platform.python_implementation(),
            "platform": sys.platform,
            "dependencies": _package_versions(),
        },
    }
