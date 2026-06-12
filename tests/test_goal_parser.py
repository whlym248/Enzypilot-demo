from src.goal_parser import parse_goal


def test_parse_goal_detects_thermostability_activity_constraints():
    parsed = parse_goal(
        enzyme_name="PETase",
        goal_text="Improve thermostability while preserving catalytic activity",
    )

    assert "thermostability" in parsed["objectives"]
    assert "preserve catalytic activity" in parsed["constraints"]
    assert "active site" in parsed["protected_features"]


def test_parse_goal_does_not_inject_unverified_features_by_enzyme_name():
    parsed_petase = parse_goal(enzyme_name="PETase", goal_text="")
    parsed_other = parse_goal(enzyme_name="lipase", goal_text="")
    assert parsed_petase["protected_features"] == parsed_other["protected_features"]
    assert "catalytic triad" not in parsed_petase["protected_features"]


def test_parse_goal_explicit_objective_argument():
    parsed = parse_goal(
        enzyme_name="example",
        goal_text="",
        objective="solubility",
    )
    assert "solubility" in parsed["objectives"]


def test_parse_goal_general_objective_recorded():
    parsed = parse_goal(
        enzyme_name="example",
        goal_text="",
        objective="general",
    )
    assert "general" in parsed["objectives"]


def test_parse_goal_detects_solubility_keyword():
    parsed = parse_goal(
        enzyme_name="example",
        goal_text="Improve solubility under fermentation conditions",
    )
    assert "solubility" in parsed["objectives"]
