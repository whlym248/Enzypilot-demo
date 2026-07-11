import json
from pathlib import Path

import pandas as pd
import pytest

from enzypilot.pipeline import RunConfig, run_pipeline
from enzypilot.provenance import detect_structure_kind, sha256_file
from enzypilot.residue_input import parse_residue_list
from enzypilot.structure import available_chains, validate_residue_references
from enzypilot.structural_features import compute_structure_features
from src.pdb_analyzer import load_structure


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"


def test_strict_residue_validation_rejects_name_mismatch():
    structure = load_structure(str(DEMO_PDB))
    with pytest.raises(ValueError, match="identity mismatch"):
        validate_residue_references(
            structure,
            "A",
            parse_residue_list("ALA160"),
        )


def test_insertion_code_parser_and_ambiguity(tmp_path):
    pdb = tmp_path / "insertions.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A  10       0.000   0.000   0.000  1.00 20.00           C\n"
        "ATOM      2  CA  GLY A  10A      4.000   0.000   0.000  1.00 20.00           C\n"
        "TER\nEND\n",
        encoding="ascii",
    )
    structure = load_structure(str(pdb))
    with pytest.raises(ValueError, match="ambiguous"):
        validate_residue_references(
            structure,
            "A",
            parse_residue_list("10"),
        )
    _, resolved = validate_residue_references(
        structure,
        "A",
        parse_residue_list("GLY10^A"),
    )
    assert resolved[0].insertion_code == "A"


def test_structure_v2_feature_ranges():
    structure = load_structure(str(DEMO_PDB))
    _, active = validate_residue_references(
        structure,
        "A",
        parse_residue_list("SER160,ASP206,HIS237"),
    )
    frame, metadata = compute_structure_features(
        structure,
        str(DEMO_PDB),
        "A",
        active,
        dssp_mode="off",
    )
    assert len(frame) == 263
    assert (frame["sasa"] >= 0).all()
    assert frame["relative_sasa"].between(0, 1).all()
    assert frame["bfactor_percentile"].between(0, 1).all()
    assert (
        frame["heavy_atom_distance_to_active_site"]
        <= frame["min_distance_to_active_site"] + 1e-6
    ).all()
    assert metadata["optional_features"]["dssp"] is False


def test_interface_and_hetero_distances_are_numeric(tmp_path):
    pdb = tmp_path / "context.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n"
        "ATOM      2  CB  ALA A   1       1.000   0.000   0.000  1.00 20.00           C\n"
        "TER\n"
        "ATOM      3  CA  ALA B   1       4.000   0.000   0.000  1.00 20.00           C\n"
        "HETATM    4 ZN    ZN B 501       2.000   0.000   0.000  1.00 20.00          ZN\n"
        "TER\nEND\n",
        encoding="ascii",
    )
    structure = load_structure(str(pdb))
    _, active = validate_residue_references(
        structure,
        "A",
        parse_residue_list("ALA1"),
    )
    frame, _ = compute_structure_features(
        structure,
        str(pdb),
        "A",
        active,
        dssp_mode="off",
    )
    assert frame.loc[0, "min_distance_to_other_chain"] == pytest.approx(3.0)
    assert frame.loc[0, "min_distance_to_hetero"] == pytest.approx(1.0)


def test_available_chains_omits_hetero_only_chains(tmp_path):
    pdb = tmp_path / "chains.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n"
        "TER\n"
        "HETATM    2 ZN    ZN B 501       2.000   0.000   0.000  1.00 20.00          ZN\n"
        "TER\nEND\n",
        encoding="ascii",
    )
    assert available_chains(load_structure(str(pdb))) == ["A"]


def test_structure_v2_pipeline_has_new_columns(tmp_path):
    result = run_pipeline(
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            objective="thermostability",
            scoring_version="structure_v2",
            dssp="off",
            max_candidates=5,
            out_dir=str(tmp_path / "result"),
        )
    )
    frame = pd.read_csv(result.paths["candidate_csv"])
    for column in (
        "heavy_atom_distance_to_active_site",
        "sasa",
        "relative_sasa",
        "mean_bfactor",
        "bfactor_percentile",
        "cb_contact_count",
        "strategy_label",
        "scoring_version",
    ):
        assert column in frame.columns
    assert set(frame["scoring_version"]) == {"structure_v2"}


def test_invalid_input_leaves_no_output_directory(tmp_path):
    out_dir = tmp_path / "must-not-exist"
    with pytest.raises(ValueError, match="identity mismatch"):
        run_pipeline(
            RunConfig(
                pdb=str(DEMO_PDB),
                active_site="ALA160",
                out_dir=str(out_dir),
            )
        )
    assert not out_dir.exists()


def test_required_dssp_fails_cleanly_when_missing(tmp_path, monkeypatch):
    monkeypatch.setattr("enzypilot.structural_features.shutil.which", lambda _: None)
    with pytest.raises(RuntimeError, match="DSSP was required"):
        run_pipeline(
            RunConfig(
                pdb=str(DEMO_PDB),
                active_site="SER160,ASP206,HIS237",
                dssp="required",
                out_dir=str(tmp_path / "result"),
            )
        )


def test_predicted_structure_disables_bfactor_rigidity(tmp_path):
    result = run_pipeline(
        RunConfig(
            pdb=str(DEMO_PDB),
            active_site="SER160,ASP206,HIS237",
            structure_kind="predicted",
            dssp="off",
            max_candidates=3,
            out_dir=str(tmp_path / "predicted"),
        )
    )
    trace = json.loads(
        Path(result.paths["trace_json"]).read_text(encoding="utf-8")
    )
    assert trace["provenance"]["input_structure"]["sha256"] == sha256_file(DEMO_PDB)
    assert trace["feature_provenance"]["bfactor_semantics"] == "plddt_confidence"
    assert "rigidity" in trace["feature_provenance"]["disabled_scoring_features"]
    assert all(item["rigidity_score"] is None for item in result.candidates)
    limitations = Path(result.paths["limitations"]).read_text(encoding="utf-8")
    assert "pLDDT values are confidence scores" in limitations


def test_structure_kind_detection_uses_explicit_markers(tmp_path):
    predicted = tmp_path / "predicted.pdb"
    predicted.write_text(
        "TITLE     ALPHAFOLD PREDICTED STRUCTURE\nEND\n",
        encoding="ascii",
    )
    assert detect_structure_kind(predicted)[0] == "predicted"
    assert detect_structure_kind(DEMO_PDB)[0] == "experimental"
