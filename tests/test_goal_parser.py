from src.goal_parser import parse_goal


def test_parse_goal_detects_petase_thermostability_activity_constraints():
    parsed = parse_goal(
        enzyme_name="PETase",
        goal_text="Improve thermostability while preserving catalytic activity",
    )

    assert "thermostability" in parsed["objectives"]
    assert "preserve catalytic activity" in parsed["constraints"]
    assert "catalytic triad" in parsed["protected_features"]
    assert "active site" in parsed["protected_features"]
