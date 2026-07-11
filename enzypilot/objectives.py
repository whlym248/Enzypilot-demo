"""Objective profiles for EnzyPilot.

Each profile controls how distance, exposure and structural-safety features
are combined into an interpretable candidate score. These are heuristics for
planning only and are NOT validated predictors of stability, activity, or
solubility.
"""

from __future__ import annotations

from typing import TypedDict


class ObjectiveProfile(TypedDict):
    name: str
    description: str
    weights: dict[str, float]
    protect_radius: float
    caution_radius: float


PROFILES: dict[str, ObjectiveProfile] = {
    "thermostability": {
        "name": "thermostability",
        "description": (
            "Bias toward structurally distant, exposed positions and, for "
            "experimental structures, lower B-factor percentiles. This is "
            "not a stability predictor and does not model core repacking, "
            "interaction networks, proline introduction, or disulfides."
        ),
        "weights": {
            "distance": 0.35,
            "exposure": 0.40,
            "safety": 0.25,
        },
        "protect_radius": 8.0,
        "caution_radius": 14.0,
    },
    "activity_preservation": {
        "name": "activity_preservation",
        "description": (
            "Give the greatest score weight to distance from user-listed "
            "active-site residues. The workflow does not auto-detect "
            "substrate pockets, lid loops, or allosteric residues; list any "
            "additional positions that require protection."
        ),
        "weights": {
            "distance": 0.60,
            "exposure": 0.20,
            "safety": 0.20,
        },
        "protect_radius": 10.0,
        "caution_radius": 16.0,
    },
    "solubility": {
        "name": "solubility",
        "description": (
            "Bias toward surface-exposed residues. The current implementation "
            "does not quantify hydrophobic surface patches, aggregation, "
            "expression, or experimental solubility, so this remains a coarse "
            "position-review profile."
        ),
        "weights": {
            "distance": 0.20,
            "exposure": 0.60,
            "safety": 0.20,
        },
        "protect_radius": 8.0,
        "caution_radius": 14.0,
    },
    "general": {
        "name": "general",
        "description": (
            "Balanced position-review profile for distance, exposure, "
            "structure-dependent rigidity, and residue-class safeguards. "
            "It has no calibrated experimental interpretation."
        ),
        "weights": {
            "distance": 0.40,
            "exposure": 0.30,
            "safety": 0.30,
        },
        "protect_radius": 8.0,
        "caution_radius": 14.0,
    },
}


def get_profile(objective: str | None) -> ObjectiveProfile:
    """Return the profile for an objective. Falls back to `general`."""
    if not objective:
        return PROFILES["general"]
    key = objective.strip().lower()
    return PROFILES.get(key, PROFILES["general"])
