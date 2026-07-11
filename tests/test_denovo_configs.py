import json

import pytest

from enzypilot.denovo.configs import (
    ScaffoldLengthRange,
    build_contig_string,
    build_proteinmpnn_plan,
    build_rfdiffusion_config,
    render_yaml,
)
from enzypilot.residue_input import parse_residue_list


def _motif():
    return parse_residue_list("SER160,ASP206,HIS237")


def test_scaffold_length_range_round_trip():
    rng = ScaffoldLengthRange.from_string("120-180")
    assert rng.minimum == 120
    assert rng.maximum == 180
    assert rng.as_string() == "120-180"


def test_scaffold_length_range_single_value():
    rng = ScaffoldLengthRange.from_string("150")
    assert rng.minimum == 150 and rng.maximum == 150


def test_scaffold_length_range_rejects_inverted():
    with pytest.raises(ValueError):
        ScaffoldLengthRange.from_string("180-120")


def test_scaffold_length_range_rejects_zero_or_negative():
    with pytest.raises(ValueError):
        ScaffoldLengthRange.from_string("0-100")
    with pytest.raises(ValueError):
        ScaffoldLengthRange.from_string("-10-50")
    with pytest.raises(ValueError):
        ScaffoldLengthRange.from_string("0")


def test_build_contig_string_contains_each_motif_residue():
    contig = build_contig_string(_motif(), chain="A", flank_residues=20)
    for number in (160, 206, 237):
        assert f"A{number}-{number}" in contig
    assert "/0 " not in contig
    assert " " not in contig


def test_build_contig_string_rejects_empty_motif():
    with pytest.raises(ValueError):
        build_contig_string([], chain="A")


def test_build_contig_string_covers_requested_scaffold_range():
    contig = build_contig_string(
        _motif(),
        chain="A",
        flank_residues=20,
        scaffold_length=ScaffoldLengthRange(120, 180),
    )
    assert "20-45" in contig


def test_build_contig_string_rejects_impossible_minimum_length():
    with pytest.raises(ValueError, match="shorter than the motif"):
        build_contig_string(
            _motif(),
            chain="A",
            flank_residues=20,
            scaffold_length=ScaffoldLengthRange(50, 100),
        )


def test_build_rfdiffusion_config_shape():
    cfg = build_rfdiffusion_config(
        motif_pdb_path="data/5xjh.pdb",
        motif_residues=_motif(),
        chain="A",
        scaffold_length=ScaffoldLengthRange(120, 180),
        num_designs=8,
        objective="enzyme_scaffold",
    )
    assert cfg["inference"]["input_pdb"] == "data/5xjh.pdb"
    assert cfg["inference"]["num_designs"] == 8
    assert cfg["inference"]["ckpt_override_path"] == "models/ActiveSite_ckpt.pt"
    assert cfg["contigmap"]["length"] == "120-180"
    assert isinstance(cfg["contigmap"]["contigs"], list) and cfg["contigmap"]["contigs"]
    assert "_comment" in cfg, "config must mark itself as a planning artefact"


def test_build_proteinmpnn_plan_requires_generated_residue_mapping():
    plan = build_proteinmpnn_plan(
        backbone_input_dir="planned_backbones",
        motif_residues=parse_residue_list("HIS237,SER160,ASP206"),
        chain="A",
        num_seq_per_backbone=4,
        objective="enzyme_scaffold",
    )
    assert plan["stage"] == "blocked_on_rfdiffusion_residue_mapping"
    assert [item["number"] for item in plan["source_motif"]] == [237, 160, 206]
    assert plan["num_seq_per_backbone"] == 4
    assert "fixed_positions_jsonl_schema" in plan
    assert "_comment" in plan


def test_build_proteinmpnn_plan_rejects_bad_temperature():
    with pytest.raises(ValueError):
        build_proteinmpnn_plan(
            backbone_input_dir="x",
            motif_residues=_motif(),
            chain="A",
            num_seq_per_backbone=1,
            objective="enzyme_scaffold",
            temperature=0.0,
        )


def test_render_yaml_round_trips_through_simple_parse():
    cfg = {
        "section": {
            "items": ["a", "b", 1],
            "scalar": "value",
        }
    }
    text = render_yaml(cfg)
    assert "section:" in text
    assert "- a" in text
    assert "scalar: value" in text


def test_render_yaml_quotes_special_chars():
    cfg = {"x": "has: colon"}
    text = render_yaml(cfg)
    assert "\"has: colon\"" in text


def test_proteinmpnn_plan_json_serialisable(tmp_path):
    plan = build_proteinmpnn_plan(
        backbone_input_dir=str(tmp_path),
        motif_residues=_motif(),
        chain="A",
        num_seq_per_backbone=4,
        objective="enzyme_scaffold",
    )
    text = json.dumps(plan)
    assert "source_motif" in text
