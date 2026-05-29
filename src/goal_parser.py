"""Goal parsing utilities for EnzyPilot.

This module intentionally uses deterministic keyword rules. It does not call
an LLM or external service.
"""

from __future__ import annotations

from pprint import pprint


THERMOSTABILITY_TERMS = (
    "thermostability",
    "thermal stability",
    "heat stable",
    "heat-stable",
    "temperature",
)

ACTIVITY_PRESERVATION_TERMS = (
    "activity",
    "catalytic",
    "catalysis",
    "active site",
    "preserve",
)

PETASE_PROTECTED_FEATURES = ("catalytic triad", "active site")

DEFAULT_RISK_NOTES = (
    "Mutations near the active site may reduce catalytic activity.",
    "Thermostability improvements require computational and experimental validation.",
)


def _contains_any(text: str, terms: tuple[str, ...]) -> bool:
    """Return True when any keyword term appears in text."""
    return any(term in text for term in terms)


def _append_unique(items: list[str], item: str) -> None:
    """Append item to a list if it is not already present."""
    if item not in items:
        items.append(item)


def parse_goal(
    enzyme_name: str,
    goal_text: str,
    constraints_text: str = "",
) -> dict[str, str | list[str]]:
    """Parse an enzyme redesign goal into a structured planning dictionary.

    Args:
        enzyme_name: Name of the target enzyme, such as "PETase".
        goal_text: Natural-language redesign goal from the user.
        constraints_text: Optional natural-language constraints.

    Returns:
        A dictionary containing the enzyme name, raw goal text, parsed
        objectives, parsed constraints, protected features, and cautious risk
        notes. The output is intended for traceable planning, not validated
        enzyme design.
    """
    enzyme = enzyme_name.strip()
    raw_goal = goal_text.strip()
    raw_constraints = constraints_text.strip()
    combined_text = f"{raw_goal} {raw_constraints}".lower()

    objectives: list[str] = []
    constraints: list[str] = []
    protected_features: list[str] = []

    if _contains_any(combined_text, THERMOSTABILITY_TERMS):
        _append_unique(objectives, "thermostability")

    if _contains_any(combined_text, ACTIVITY_PRESERVATION_TERMS):
        _append_unique(constraints, "preserve catalytic activity")

    if "petase" in enzyme.lower():
        protected_features.extend(PETASE_PROTECTED_FEATURES)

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
