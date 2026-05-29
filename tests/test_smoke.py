from src.goal_parser import parse_goal
from src.mutation_planner import build_mutation_plan
from src.pdb_analyzer import summarize_pdb_target


def test_planner_protects_catalytic_triad():
    target = {
        "enzyme_name": "PETase from Ideonella sakaiensis",
        "pdb_id": "5XJH",
        "protected_residues": ["Ser160", "Asp206", "His237"],
    }

    parsed_goal = parse_goal(
        "PETase",
        "Improve thermostability while preserving catalytic activity",
    )
    pdb_summary = summarize_pdb_target(target)
    plan = build_mutation_plan(parsed_goal, pdb_summary)

    assert "thermostability" in parsed_goal["objectives"]
    assert "preserve catalytic activity" in parsed_goal["constraints"]
    assert parsed_goal["protected_features"] == ["catalytic triad", "active site"]
    assert plan["protected_residues"] == ["Ser160", "Asp206", "His237"]
    assert plan["candidate_regions"]
    assert any("Do not mutate" in action for action in plan["excluded_actions"])
