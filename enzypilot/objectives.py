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
            "One narrow surface-charge-tuning screen for thermostability. "
            "Does NOT cover hydrophobic-core repacking, salt-bridge / "
            "H-bond network reinforcement, helix-cap design, proline "
            "introduction, or engineered disulfides — all common "
            "thermostability levers the heuristic cannot see."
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
            "Maximise CA distance from the user-listed active-site residues. "
            "This only protects the catalytic triad you pass in — it does "
            "NOT auto-detect substrate-binding pockets, lid loops, "
            "allosteric residues, or oligomeric interfaces. Pass those "
            "residues via --active-site if you want them protected."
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
            "does NOT distinguish surface hydrophobic patches (real "
            "aggregation hotspots) from surface charged residues, so it is a "
            "blunt instrument for solubility tuning."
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
            "Balanced default scoring when no specific objective is chosen. "
            "Use this when you only want a neutral pre-screen for residues "
            "well away from the active site."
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
