import pandas as pd

from src.report_writer import build_validation_plan, generate_markdown_report


def _fake_parsed_goal() -> dict:
    return {
        "raw_goal": "Improve thermostability while preserving catalytic activity",
        "objectives": ["thermostability"],
        "constraints": ["preserve catalytic activity"],
    }


def _fake_metadata() -> dict:
    return {
        "enzyme_name": "PETase",
        "organism": "Ideonella sakaiensis",
        "pdb_id": "5XJH",
        "chain_id": "A",
        "active_site_residues": [
            {
                "name": "SER",
                "number": 160,
                "label": "Ser160",
                "role": "catalytic nucleophile",
            },
            {
                "name": "ASP",
                "number": 206,
                "label": "Asp206",
                "role": "catalytic acid/base support",
            },
            {
                "name": "HIS",
                "number": 237,
                "label": "His237",
                "role": "catalytic histidine",
            },
        ],
        "design_goal": "Improve thermostability while preserving catalytic activity",
        "limitations": [
            "Candidate regions are hypotheses for further validation only."
        ],
    }


def _fake_candidates() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "residue_label": "ALA20",
                "residue_name": "ALA",
                "residue_number": 20,
                "min_distance_to_active_site": 24.0,
                "risk_level": "lower",
                "editable": True,
                "suggested_strategy": "Consider conservative or stability-oriented substitutions only after structural review.",
                "rationale": "Candidate region requires validation before any claim.",
                "validation_required": True,
            }
        ]
    )


def test_generated_report_includes_cautious_language():
    report = generate_markdown_report(
        parsed_goal=_fake_parsed_goal(),
        metadata=_fake_metadata(),
        candidates_df=_fake_candidates(),
        validation_plan=build_validation_plan(),
    )

    assert "requires validation" in report.lower()
    assert "candidate regions" in report.lower()
    assert "hypotheses" in report.lower()


def test_generated_report_does_not_include_overclaiming_phrases():
    report = generate_markdown_report(
        parsed_goal=_fake_parsed_goal(),
        metadata=_fake_metadata(),
        candidates_df=_fake_candidates(),
        validation_plan=build_validation_plan(),
    )

    lower_report = report.lower()
    assert "experimentally proven" not in lower_report
    assert "validated mutation" not in lower_report
    assert "will improve thermostability" not in lower_report
