from enzypilot.residue_input import (
    parse_residue_list,
    parse_residue_token,
    residue_numbers,
)


def test_parse_three_letter_token():
    name, number = parse_residue_token("SER160")
    assert name == "SER"
    assert number == 160


def test_parse_one_letter_token():
    name, number = parse_residue_token("S160")
    assert name == "SER"
    assert number == 160


def test_parse_mixed_case_token():
    name, number = parse_residue_token("Ser160")
    assert name == "SER"
    assert number == 160


def test_parse_number_only():
    name, number = parse_residue_token("160")
    assert name is None
    assert number == 160


def test_parse_bad_token_raises():
    import pytest

    with pytest.raises(ValueError):
        parse_residue_token("not-a-residue")


def test_parse_residue_list_comma_separated():
    parsed = parse_residue_list("SER160,ASP206,HIS237")
    numbers = residue_numbers(parsed)
    assert numbers == [160, 206, 237]
    assert {p["name"] for p in parsed} == {"SER", "ASP", "HIS"}


def test_parse_residue_list_space_separated():
    parsed = parse_residue_list("S160 D206 H237")
    assert residue_numbers(parsed) == [160, 206, 237]


def test_parse_residue_list_dedupes():
    parsed = parse_residue_list("160,160,206")
    assert residue_numbers(parsed) == [160, 206]


def test_parse_residue_list_empty():
    assert parse_residue_list("") == []


def test_parse_residue_token_unknown_three_letter_raises():
    import pytest

    with pytest.raises(ValueError) as exc:
        parse_residue_token("XYZ160")
    assert "three-letter" in str(exc.value).lower()


def test_parse_residue_token_strips_whitespace():
    name, number = parse_residue_token("  SER160 \t")
    assert name == "SER" and number == 160


def test_parse_residue_list_mixed_separators():
    parsed = parse_residue_list("SER160, ASP206 HIS237")
    assert residue_numbers(parsed) == [160, 206, 237]
