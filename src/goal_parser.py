"""Goal parsing utilities for EnzyPilot.

Deterministic keyword rules. No LLM is called. Supports multiple objectives
(thermostability, activity_preservation, solubility, or general) so the
planner can run on enzymes beyond the PETase demo.
"""

from __future__ import annotations

from pprint import pprint
from typing import Iterable


OBJECTIVE_TERMS: dict[str, tuple[str, ...]] = {
    "thermostability": (
        "thermostability",
        "thermal stability",
        "heat stable",
        "heat-stable",
        "temperature",
    ),
    "activity_preservation": (
        "preserve activity",
        "preserve catalytic",
        "retain activity",
        "maintain activity",
        "keep activity",
        "do not disrupt",
    ),
    "solubility": (
        "solubility",
        "soluble",
        "aggregation",
        "expression yield",
    ),
}

ACTIVITY_CONSTRAINT_TERMS = (
    "activity",
    "catalytic",
    "catalysis",
    "active site",
    "preserve",
)

PETASE_PROTECTED_FEATURES = ("catalytic triad", "active site")
GENERIC_PROTECTED_FEATURES = ("active site",)

VALID_OBJECTIVES = ("thermostability", "activity_preservation", "solubility", "general")

DEFAULT_RISK_NOTES = (
    "Mutations near the active site may disrupt catalytic activity.",
    "Computational candidate regions require expert review and experimental validation.",
    "Distance-based heuristics are coarse and do not predict real enzyme behaviour.",
)


def _contains_any(text: str, terms: Iterable[str]) -> bool:
    return any(term in text for term in terms)


def _append_unique(items: list[str], item: str) -> None:
    if item not in items:
        items.append(item)


def parse_goal(
    enzyme_name: str,
    goal_text: str,
    constraints_text: str = "",
    objective: str | None = None,
) -> dict[str, str | list[str]]:
    """Parse an enzyme redesign goal into a structured planning dictionary.

    Args:
        enzyme_name: Name of the target enzyme.
        goal_text: Natural-language redesign goal from the user.
        constraints_text: Optional natural-language constraints.
        objective: Optional explicit objective. If provided and valid, it is
            recorded as the primary objective in addition to any keywords
            detected in goal_text.

    Returns:
        Structured planning dictionary with enzyme, raw text, parsed
        objectives/constraints, protected features and risk notes. The
        output is intended for traceable planning, not validated design.

    Note:
        The protected_features list is generic ("active site") for every
        enzyme. EnzyPilot does NOT inspect the structure to verify what
        protected features actually exist; the catalytic triad and other
        functional residues must be passed explicitly via --active-site.
    """
    enzyme = enzyme_name.strip()
    raw_goal = goal_text.strip()
    raw_constraints = constraints_text.strip()
    combined_text = f"{raw_goal} {raw_constraints}".lower()

    objectives: list[str] = []
    constraints: list[str] = []
    protected_features: list[str] = list(GENERIC_PROTECTED_FEATURES)

    if objective:
        explicit = objective.strip().lower()
        if explicit in VALID_OBJECTIVES and explicit != "general":
            _append_unique(objectives, explicit)
        elif explicit == "general":
            _append_unique(objectives, "general")

    for label, terms in OBJECTIVE_TERMS.items():
        if _contains_any(combined_text, terms):
            _append_unique(objectives, label)

    if _contains_any(combined_text, ACTIVITY_CONSTRAINT_TERMS):
        _append_unique(constraints, "preserve catalytic activity")

    return {
        "enzyme": enzyme,
        "raw_goal": raw_goal,
        "raw_constraints": raw_constraints,
        "objectives": objectives,
        "constraints": constraints,
        "protected_features": protected_features,
        "risk_notes": list(DEFAULT_RISK_NOTES),
    }


if __name__ == "__main__":
    demo_goal = parse_goal(
        enzyme_name="PETase",
        goal_text="Improve thermostability while preserving catalytic activity.",
        constraints_text="Protect the active site.",
    )
    pprint(demo_goal)
