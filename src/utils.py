"""Shared helpers for EnzyPilot."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUTS_DIR = PROJECT_ROOT / "outputs"


def ensure_output_dirs() -> None:
    """Create output folders used by future report writers."""
    OUTPUTS_DIR.mkdir(exist_ok=True)


def load_json(path: str | Path) -> dict[str, Any]:
    """Load a JSON object from disk.

    Args:
        path: File path to a JSON object.

    Returns:
        Parsed JSON content as a dictionary.

    Raises:
        ValueError: If the JSON root is not an object.
    """
    json_path = Path(path)
    with json_path.open("r", encoding="utf-8") as file:
        data = json.load(file)

    if not isinstance(data, dict):
        raise ValueError(f"Expected JSON object in {json_path}")

    return data


def download_pdb(pdb_id: str, output_path: str) -> str:
    """Download a PDB file from RCSB unless it already exists locally.

    Args:
        pdb_id: Four-character PDB identifier, such as "5XJH".
        output_path: Destination path for the downloaded `.pdb` file.

    Returns:
        The destination path as a string.

    Raises:
        ValueError: If pdb_id is empty.
        RuntimeError: If the download request fails.
    """
    pdb_code = pdb_id.strip().upper()
    if not pdb_code:
        raise ValueError("pdb_id must not be empty")

    target_path = Path(output_path)
    if target_path.exists():
        return str(target_path)

    target_path.parent.mkdir(parents=True, exist_ok=True)
    url = f"https://files.rcsb.org/download/{pdb_code}.pdb"

    try:
        import requests

        response = requests.get(url, timeout=30)
        response.raise_for_status()
    except Exception as exc:
        raise RuntimeError(f"Failed to download PDB {pdb_code} from {url}: {exc}") from exc

    content = response.content
    if b"HEADER" not in content[:500] and b"ATOM  " not in content:
        raise RuntimeError(
            f"Downloaded content for PDB {pdb_code} from {url} does not look like a PDB file"
        )

    target_path.write_bytes(content)
    return str(target_path)


if __name__ == "__main__":
    pdb_path = DATA_DIR / "5xjh.pdb"
    downloaded_path = download_pdb("5XJH", str(pdb_path))
    print(f"PDB file ready: {downloaded_path}")
