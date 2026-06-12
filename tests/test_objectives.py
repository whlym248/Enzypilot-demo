from enzypilot.objectives import PROFILES, get_profile


def test_all_named_profiles_present():
    expected = {"thermostability", "activity_preservation", "solubility", "general"}
    assert expected.issubset(set(PROFILES.keys()))


def test_get_profile_known_objective():
    profile = get_profile("thermostability")
    assert profile["name"] == "thermostability"
    weights = profile["weights"]
    assert set(weights.keys()) == {"distance", "exposure", "safety"}
    assert all(w >= 0 for w in weights.values())


def test_get_profile_unknown_falls_back_to_general():
    profile = get_profile("not-a-real-objective")
    assert profile["name"] == "general"


def test_get_profile_none_falls_back_to_general():
    profile = get_profile(None)
    assert profile["name"] == "general"


def test_activity_preservation_weights_distance_more_than_thermostability():
    activity = get_profile("activity_preservation")
    thermal = get_profile("thermostability")
    assert activity["weights"]["distance"] > thermal["weights"]["distance"]


def test_solubility_weights_exposure_most():
    solubility = get_profile("solubility")
    assert solubility["weights"]["exposure"] >= solubility["weights"]["distance"]
    assert solubility["weights"]["exposure"] >= solubility["weights"]["safety"]
