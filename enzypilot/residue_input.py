"""Parse user-supplied active-site residue strings into residue numbers.

Accepted formats per residue:
    SER160, Ser160, S160, 160, SER160A, 160A
Lists may be comma- or whitespace-separated.
"""

from __future__ import annotations

import re


THREE_LETTER = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

ONE_LETTER_TO_THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}

_RESIDUE_PATTERN = re.compile(
    r"^\s*([A-Za-z]{0,3})\s*(-?[0-9]+)\s*(?:\^([A-Za-z0-9]))?\s*$"
)


def _parse_residue_token_full(token: str) -> tuple[str | None, int, str]:
    """Parse a residue token such as ``SER160`` or ``SER160^A``.

    Insertion codes use an explicit caret to avoid ambiguity with amino-acid
    codes, for example ``SER160^A`` or ``160^A``.

    Returns ``(residue_name_3letter_or_None, residue_number, insertion_code)``.

    Raises:
        ValueError: If the token cannot be parsed.
    """
    if token is None:
        raise ValueError("residue token must not be None")

    match = _RESIDUE_PATTERN.match(token)
    if match is None:
        raise ValueError(f"Could not parse residue token: {token!r}")

    letters, number_str, insertion_code = match.groups()
    number = int(number_str)
    name: str | None = None

    if letters:
        upper = letters.upper()
        if len(upper) == 1:
            if upper not in ONE_LETTER_TO_THREE:
                raise ValueError(
                    f"Unknown one-letter amino acid code: {letters!r}"
                )
            name = ONE_LETTER_TO_THREE[upper]
        elif len(upper) == 3:
            if upper not in THREE_LETTER:
                raise ValueError(
                    f"Unknown three-letter amino acid code: {letters!r}"
                )
            name = upper
        else:
            raise ValueError(
                f"Residue letter prefix must be 1 or 3 chars: {letters!r}"
            )

    return name, number, (insertion_code or "").upper()


def parse_residue_token(token: str) -> tuple[str | None, int]:
    """Backward-compatible parser returning amino-acid name and number."""
    name, number, _ = _parse_residue_token_full(token)
    return name, number


def parse_residue_list(text: str) -> list[dict[str, object]]:
    """Parse a comma- or whitespace-separated residue list.

    Returns a list of dicts: {"name": str|None, "number": int, "label": str}.
    """
    if not text:
        return []

    tokens = [t for t in re.split(r"[,\s]+", text.strip()) if t]
    parsed: list[dict[str, object]] = []
    seen_numbers: set[tuple[int, str]] = set()
    for token in tokens:
        name, number, insertion_code = _parse_residue_token_full(token)
        identity = (number, insertion_code)
        if identity in seen_numbers:
            continue
        seen_numbers.add(identity)
        suffix = f"^{insertion_code}" if insertion_code else ""
        label = (
            f"{(name or 'RES').title()}{number}{suffix}"
            if name
            else f"Res{number}{suffix}"
        )
        parsed.append(
            {
                "name": name,
                "number": number,
                "insertion_code": insertion_code,
                "label": label,
            }
        )

    return parsed


def residue_numbers(parsed: list[dict[str, object]]) -> list[int]:
    """Extract residue numbers from a parsed residue list."""
    return [int(item["number"]) for item in parsed]
