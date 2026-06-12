import pandas as pd

from enzypilot.scoring import add_features, score_residues


def _toy_residue_df() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "residue_name": "ALA",
                "residue_number": 10,
                "residue_label": "ALA10",
                "x": 0.0, "y": 0.0, "z": 0.0,
                "min_distance_to_active_site": 25.0,
            },
            {
                "residue_name": "GLY",
                "residue_number": 11,
                "residue_label": "GLY11",
                "x": 1.0, "y": 0.0, "z": 0.0,
                "min_distance_to_active_site": 26.0,
            },
            {
                "residue_name": "SER",
                "residue_number": 12,
                "residue_label": "SER12",
                "x": 2.0, "y": 0.0, "z": 0.0,
                "min_distance_to_active_site": 3.0,
            },
        ]
    )


def test_add_features_creates_expected_columns():
    df = add_features(_toy_residue_df())
    for col in ("neighbor_count", "exposure_score", "residue_class", "safety_score"):
        assert col in df.columns
    assert df.loc[df["residue_name"] == "GLY", "safety_score"].iloc[0] == 0.0
    assert df.loc[df["residue_name"] == "ALA", "safety_score"].iloc[0] == 1.0


def test_score_residues_returns_normalised_scores():
    df = add_features(_toy_residue_df())
    scored = score_residues(df, weights={"distance": 1, "exposure": 1, "safety": 1})
    assert "candidate_score" in scored.columns
    assert (scored["candidate_score"] >= 0).all()
    assert (scored["candidate_score"] <= 1).all()


def test_far_residue_scores_higher_than_near_residue():
    df = add_features(_toy_residue_df())
    scored = score_residues(
        df, weights={"distance": 1.0, "exposure": 0.0, "safety": 0.0}
    )
    far = float(scored.loc[scored["residue_label"] == "ALA10", "candidate_score"].iloc[0])
    near = float(scored.loc[scored["residue_label"] == "SER12", "candidate_score"].iloc[0])
    assert far > near


def test_normalised_distance_clamps_and_zeroes():
    from enzypilot.scoring import normalised_distance

    assert normalised_distance(-1.0) == 0.0
    assert normalised_distance(100.0, 20.0) == 1.0
    assert normalised_distance(10.0, 20.0) == 0.5


def test_add_features_single_row_does_not_divide_by_zero():
    single = pd.DataFrame(
        [
            {
                "residue_name": "ALA",
                "residue_number": 1,
                "residue_label": "ALA1",
                "x": 0.0, "y": 0.0, "z": 0.0,
                "min_distance_to_active_site": 5.0,
            }
        ]
    )
    out = add_features(single)
    assert float(out["exposure_score"].iloc[0]) == 1.0
    assert int(out["neighbor_count"].iloc[0]) == 0
