import pandas as pd

from src.mutation_planner import plan_candidate_regions


def _fake_residue_df() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "residue_name": "SER",
                "residue_number": 160,
                "residue_label": "SER160",
                "min_distance_to_active_site": 0.0,
            },
            {
                "residue_name": "ALA",
                "residue_number": 161,
                "residue_label": "ALA161",
                "min_distance_to_active_site": 5.0,
            },
            {
                "residue_name": "THR",
                "residue_number": 162,
                "residue_label": "THR162",
                "min_distance_to_active_site": 10.0,
            },
            {
                "residue_name": "ALA",
                "residue_number": 20,
                "residue_label": "ALA20",
                "min_distance_to_active_site": 24.0,
            },
            {
                "residue_name": "VAL",
                "residue_number": 21,
                "residue_label": "VAL21",
                "min_distance_to_active_site": 22.0,
            },
            {
                "residue_name": "GLY",
                "residue_number": 30,
                "residue_label": "GLY30",
                "min_distance_to_active_site": 30.0,
            },
            {
                "residue_name": "PRO",
                "residue_number": 31,
                "residue_label": "PRO31",
                "min_distance_to_active_site": 31.0,
            },
            {
                "residue_name": "CYS",
                "residue_number": 32,
                "residue_label": "CYS32",
                "min_distance_to_active_site": 32.0,
            },
        ]
    )


def test_active_site_residues_are_protected_from_candidates():
    candidates = plan_candidate_regions(_fake_residue_df(), active_site_numbers=[160])

    assert "SER160" not in set(candidates["residue_label"])


def test_residues_within_protect_radius_are_excluded_as_high_risk():
    candidates = plan_candidate_regions(
        _fake_residue_df(),
        active_site_numbers=[160],
        protect_radius=8.0,
    )

    assert "ALA161" not in set(candidates["residue_label"])


def test_far_residues_can_be_candidate_regions():
    candidates = plan_candidate_regions(_fake_residue_df(), active_site_numbers=[160])

    candidate_labels = set(candidates["residue_label"])
    assert {"ALA20", "VAL21"}.issubset(candidate_labels)
    assert set(candidates["editable"]) == {True}


def test_glycine_proline_cysteine_are_excluded_from_candidate_suggestions():
    candidates = plan_candidate_regions(_fake_residue_df(), active_site_numbers=[160])

    candidate_labels = set(candidates["residue_label"])
    assert "GLY30" not in candidate_labels
    assert "PRO31" not in candidate_labels
    assert "CYS32" not in candidate_labels
