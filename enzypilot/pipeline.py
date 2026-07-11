"""End-to-end EnzyPilot run pipeline.

Inputs:
    - A PDB source: a local `.pdb` path, or a 4-letter PDB ID (auto-downloaded).
    - An active-site residue list (numbers + optional names).
    - An objective: thermostability / activity_preservation / solubility / general.

Outputs (written into a per-run output directory):
    - candidate_mutations.csv
    - design_report.md
    - trace.json
    - limitations.md

The pipeline is deterministic and does NOT call any LLM.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from datetime import datetime
from pathlib import Path
from typing import Any

import pandas as pd

from src.goal_parser import parse_goal
from src.pdb_analyzer import (
    compute_distance_to_active_site,
    load_structure,
)
from src.utils import download_pdb

from . import __version__
from .objectives import PROFILES, get_profile
from .provenance import STRUCTURE_KINDS, collect_run_provenance
from .reports import build_limitations_text, build_run_summary
from .residue_input import parse_residue_list
from .scoring import (
    SPECIAL_STRUCTURAL,
    add_features,
    add_structure_v2_scores,
    score_residues,
    strategy_label,
)
from .structural_features import compute_structure_features
from .structure import ResolvedResidue, validate_residue_references


CANDIDATE_COLUMNS = [
    "residue_label",
    "residue_name",
    "residue_number",
    "insertion_code",
    "x",
    "y",
    "z",
    "residue_class",
    "min_distance_to_active_site",
    "heavy_atom_distance_to_active_site",
    "neighbor_count",
    "cb_contact_count",
    "sasa",
    "relative_sasa",
    "mean_bfactor",
    "bfactor_percentile",
    "bfactor_semantics",
    "coordinate_confidence",
    "rigidity_score",
    "secondary_structure",
    "dssp_rsa",
    "min_distance_to_other_chain",
    "min_distance_to_hetero",
    "exposure_score",
    "distance_score",
    "safety_score",
    "candidate_score",
    "risk_level",
    "editable",
    "edit_recommendation",
    "suggested_strategy",
    "strategy_label",
    "feature_warnings",
    "scoring_version",
    "rationale",
    "validation_required",
]


@dataclass
class RunConfig:
    pdb: str
    active_site: str
    objective: str = "general"
    chain: str = "A"
    enzyme_name: str = "user enzyme"
    goal_text: str = ""
    protect_radius: float | None = None
    caution_radius: float | None = None
    max_candidates: int = 12
    out_dir: str | None = None
    data_dir: str = "data"
    distance_scale: float = 20.0
    scoring_version: str = "structure_v2"
    dssp: str = "auto"
    allow_interface_candidates: bool = False
    interface_cutoff: float = 5.0
    hetero_warning_cutoff: float = 4.0
    structure_kind: str = "auto"

    def __post_init__(self) -> None:
        self.objective = self.objective.strip().lower()
        if self.objective not in PROFILES:
            raise ValueError(
                f"objective must be one of {tuple(PROFILES)}, "
                f"got {self.objective!r}"
            )
        if self.max_candidates < 0:
            raise ValueError(
                f"max_candidates must be >= 0, got {self.max_candidates}"
            )
        if self.distance_scale <= 0:
            raise ValueError(
                f"distance_scale must be > 0, got {self.distance_scale}"
            )
        if self.protect_radius is not None and self.protect_radius < 0:
            raise ValueError(
                f"protect_radius must be >= 0, got {self.protect_radius}"
            )
        if self.caution_radius is not None and self.caution_radius < 0:
            raise ValueError(
                f"caution_radius must be >= 0, got {self.caution_radius}"
            )
        if (
            self.protect_radius is not None
            and self.caution_radius is not None
            and self.protect_radius > self.caution_radius
        ):
            raise ValueError(
                "protect_radius must be <= caution_radius "
                f"(got {self.protect_radius} vs {self.caution_radius})"
            )
        if self.scoring_version not in {"baseline", "structure_v2"}:
            raise ValueError(
                "scoring_version must be 'baseline' or 'structure_v2'"
            )
        if self.dssp not in {"auto", "off", "required"}:
            raise ValueError("dssp must be one of: auto, off, required")
        if self.interface_cutoff < 0 or self.hetero_warning_cutoff < 0:
            raise ValueError("interface and hetero cutoffs must be non-negative")
        if self.structure_kind not in STRUCTURE_KINDS:
            raise ValueError(
                f"structure_kind must be one of {STRUCTURE_KINDS}, "
                f"got {self.structure_kind!r}"
            )


@dataclass
class RunResult:
    out_dir: str
    paths: dict[str, str]
    summary: dict[str, Any]
    candidates: list[dict[str, Any]] = field(default_factory=list)
    residues: list[dict[str, Any]] = field(default_factory=list)


def _resolve_pdb_input(pdb_arg: str, data_dir: str) -> tuple[str, str]:
    """Return (pdb_path, source_label)."""
    candidate = Path(pdb_arg)
    if candidate.exists() and candidate.is_file():
        return str(candidate), f"local file: {candidate.name}"

    pdb_id = pdb_arg.strip().upper()
    if len(pdb_id) != 4 or not pdb_id.isalnum():
        raise ValueError(
            f"--pdb must be a local .pdb file path or a 4-character PDB ID, got: {pdb_arg!r}"
        )

    data_path = Path(data_dir)
    data_path.mkdir(parents=True, exist_ok=True)
    target = data_path / f"{pdb_id.lower()}.pdb"
    download_pdb(pdb_id, str(target))
    return str(target), f"RCSB PDB ID: {pdb_id}"


def _build_active_site_metadata(
    resolved: list[ResolvedResidue],
) -> list[dict[str, Any]]:
    return [
        {
            **item.to_dict(),
            "role": "user-specified active-site residue",
        }
        for item in resolved
    ]


def _classify_row(
    row: pd.Series,
    active_site_set: set[tuple[int, str]],
    protect_radius: float,
    caution_radius: float,
    objective: str,
    scoring_version: str,
    allow_interface_candidates: bool,
    interface_cutoff: float,
) -> tuple[str, bool, str, str]:
    """Return (risk_level, editable, edit_recommendation, rationale)."""
    residue_number = int(row["residue_number"])
    residue_identity = (
        residue_number,
        str(row.get("insertion_code", "") or ""),
    )
    distance_column = (
        "heavy_atom_distance_to_active_site"
        if scoring_version == "structure_v2"
        else "min_distance_to_active_site"
    )
    distance = float(row[distance_column])

    if residue_identity in active_site_set:
        return (
            "protected",
            False,
            "locked",
            "User-specified active-site residue; locked out of candidates.",
        )
    if distance <= protect_radius:
        return (
            "high",
            False,
            "locked",
            "Within active-site protect radius; mutation risks disrupting catalysis.",
        )
    if distance <= caution_radius:
        return (
            "medium",
            False,
            "caution",
            "Moderate distance from active site; requires structural review.",
        )
    interface_distance = row.get("min_distance_to_other_chain")
    if (
        scoring_version == "structure_v2"
        and not allow_interface_candidates
        and pd.notna(interface_distance)
        and float(interface_distance) <= interface_cutoff
    ):
        return (
            "interface",
            False,
            "locked",
            "Within the protein-chain interface cutoff; excluded by default.",
        )
    return (
        "lower",
        True,
        "editable",
        (
            f"Outside caution radius by {distance_column}; candidate region for "
            f"{objective}-oriented exploration."
        ),
    )


def _select_candidates(
    feature_df: pd.DataFrame,
    active_site_set: set[tuple[int, str]],
    protect_radius: float,
    caution_radius: float,
    objective: str,
    max_candidates: int,
    scoring_version: str,
    allow_interface_candidates: bool,
    interface_cutoff: float,
    hetero_warning_cutoff: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, Any]] = []
    for _, row in feature_df.iterrows():
        risk_level, editable, edit_recommendation, rationale = _classify_row(
            row,
            active_site_set,
            protect_radius,
            caution_radius,
            objective,
            scoring_version,
            allow_interface_candidates,
            interface_cutoff,
        )
        hetero_distance = row.get("min_distance_to_hetero")
        warnings: list[str] = []
        if (
            pd.notna(hetero_distance)
            and float(hetero_distance) <= hetero_warning_cutoff
        ):
            warnings.append("near_hetero_atom")
        strategy = (
            strategy_label(row)
            if scoring_version == "structure_v2"
            else "conservative_substitution_review"
        )
        rows.append(
            {
                "residue_label": row["residue_label"],
                "residue_name": row["residue_name"],
                "residue_number": int(row["residue_number"]),
                "insertion_code": str(row.get("insertion_code", "")),
                "x": float(row.get("x", 0.0)),
                "y": float(row.get("y", 0.0)),
                "z": float(row.get("z", 0.0)),
                "residue_class": row.get("residue_class", "other"),
                "min_distance_to_active_site": float(row["min_distance_to_active_site"]),
                "heavy_atom_distance_to_active_site": _optional_float(
                    row.get("heavy_atom_distance_to_active_site")
                ),
                "neighbor_count": int(row.get("neighbor_count", 0)),
                "cb_contact_count": int(row.get("cb_contact_count", 0)),
                "sasa": _optional_float(row.get("sasa")),
                "relative_sasa": _optional_float(row.get("relative_sasa")),
                "mean_bfactor": _optional_float(row.get("mean_bfactor")),
                "bfactor_percentile": _optional_float(
                    row.get("bfactor_percentile")
                ),
                "bfactor_semantics": str(row.get("bfactor_semantics", "unknown")),
                "coordinate_confidence": _optional_float(
                    row.get("coordinate_confidence")
                ),
                "rigidity_score": _optional_float(row.get("rigidity_score")),
                "secondary_structure": str(
                    row.get("secondary_structure", "") or ""
                ),
                "dssp_rsa": _optional_float(row.get("dssp_rsa")),
                "min_distance_to_other_chain": _optional_float(
                    row.get("min_distance_to_other_chain")
                ),
                "min_distance_to_hetero": _optional_float(
                    row.get("min_distance_to_hetero")
                ),
                "exposure_score": float(row.get("exposure_score", 0.0)),
                "distance_score": float(row.get("distance_score", 0.0)),
                "safety_score": float(row.get("safety_score", 0.0)),
                "candidate_score": float(row.get("candidate_score", 0.0)),
                "risk_level": risk_level,
                "editable": bool(editable),
                "edit_recommendation": edit_recommendation,
                "suggested_strategy": (
                    "Review this position in 3D using the assigned strategy label; "
                    "choose any substitution only after independent validation."
                ),
                "strategy_label": strategy,
                "feature_warnings": ";".join(warnings),
                "scoring_version": scoring_version,
                "rationale": rationale,
                "validation_required": True,
            }
        )

    classified = pd.DataFrame(rows, columns=CANDIDATE_COLUMNS)
    if classified.empty:
        return classified, classified

    eligible = classified[
        classified["editable"]
        & (~classified["residue_name"].str.upper().isin(SPECIAL_STRUCTURAL))
    ].copy()

    candidates = (
        eligible.sort_values(
            by=["candidate_score", "min_distance_to_active_site", "residue_number"],
            ascending=[False, False, True],
        )
        .head(max_candidates)
        .reset_index(drop=True)
    )
    return candidates, classified


def _optional_float(value: Any) -> float | None:
    if value is None or pd.isna(value):
        return None
    return float(value)


def _format_candidates_markdown(candidates_df: pd.DataFrame) -> str:
    if candidates_df.empty:
        return "_No candidate regions were selected by the current filters._"

    columns = [
        "residue_label",
        "min_distance_to_active_site",
        "heavy_atom_distance_to_active_site",
        "exposure_score",
        "candidate_score",
        "residue_class",
        "risk_level",
        "rationale",
    ]
    available = [c for c in columns if c in candidates_df.columns]
    table = candidates_df[available].copy()
    for col in (
        "min_distance_to_active_site",
        "heavy_atom_distance_to_active_site",
        "exposure_score",
        "candidate_score",
    ):
        if col in table.columns:
            table[col] = table[col].map(
                lambda value: ""
                if value is None or pd.isna(value)
                else round(float(value), 3)
            )

    header = "| " + " | ".join(available) + " |"
    divider = "| " + " | ".join("---" for _ in available) + " |"
    lines = [header, divider]
    for row in table.itertuples(index=False, name=None):
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines)


def _build_design_report(
    parsed_goal: dict[str, Any],
    profile: dict[str, Any],
    summary: dict[str, Any],
    active_site_meta: list[dict[str, Any]],
    candidates_df: pd.DataFrame,
    protect_radius: float,
    caution_radius: float,
    scoring_version: str,
    feature_metadata: dict[str, Any],
) -> str:
    active_lines = [
        f"- {r['label']} ({r['name']}{r['number']}) — {r['role']}"
        for r in active_site_meta
    ]
    active_block = "\n".join(active_lines) if active_lines else "- None provided."

    objectives = parsed_goal.get("objectives") or ["general"]
    constraints = parsed_goal.get("constraints") or ["preserve catalytic activity"]
    objective_bullets = "\n".join(f"- {o}" for o in objectives)
    constraint_bullets = "\n".join(f"- {c}" for c in constraints)

    lines = [
        "# EnzyPilot Design Report",
        "",
        "_This report is a deterministic planning artefact. It does not contain "
        "validated mutation recommendations._",
        "",
        "## Run Summary",
        "",
        f"- Enzyme: **{summary['enzyme']}**",
        f"- Objective: **{summary['objective']}** — {summary['objective_description']}",
        f"- Structure source: **{summary['pdb_source']}**",
        f"- Chain analysed: **{summary['chain_id']}**",
        f"- Residues analysed: **{summary['n_residues_analysed']}**",
        f"- Candidate residues returned: **{summary['n_candidates']}**",
        f"- Scoring version: **{scoring_version}**",
        f"- Structure kind: **{summary['structure_kind']}**",
        f"- Protect radius: {protect_radius:.1f} Å, caution radius: {caution_radius:.1f} Å",
        "",
        "## User Goal",
        "",
        parsed_goal.get("raw_goal") or "_No free-text goal provided._",
        "",
        "**Parsed objectives**",
        objective_bullets,
        "",
        "**Parsed constraints**",
        constraint_bullets,
        "",
        "## Protected Active-Site Residues",
        "",
        active_block,
        "",
        "## Candidate Regions for Further Validation",
        "",
        _format_candidates_markdown(candidates_df),
        "",
        "_These are candidate residue positions for expert review, not validated mutations._",
        "",
        "## Scoring Features (per residue)",
        "",
        "- `min_distance_to_active_site` — minimum C-alpha distance.",
        "- `heavy_atom_distance_to_active_site` — minimum non-hydrogen atom distance in structure_v2.",
        "- `relative_sasa` — Shrake-Rupley SASA divided by a residue reference maximum.",
        "- `cb_contact_count` — C-beta contacts within 10 Angstrom; glycine uses C-alpha.",
        "- `bfactor_percentile` — mean residue B-factor percentile within the selected chain.",
        (
            "- `bfactor_semantics` — whether the field is an experimental "
            "B-factor, predicted confidence, or unknown."
        ),
        "- `min_distance_to_other_chain` / `min_distance_to_hetero` — geometric risk context.",
        "- `safety_score` — 0 for GLY/PRO/CYS, otherwise 1.",
        "- `candidate_score` — weighted blend defined by the chosen objective.",
        "",
        "**Feature provenance**",
        *(f"- {item}" for item in feature_metadata.get("enabled_features", [])),
        *(f"- Note: {item}" for item in feature_metadata.get("notes", [])),
        (
            "- Disabled scoring features: "
            + ", ".join(feature_metadata.get("disabled_scoring_features", []))
            if feature_metadata.get("disabled_scoring_features")
            else "- Disabled scoring features: none"
        ),
        "",
        "## Risk Levels",
        "",
        "- **protected** — user-listed active-site residue, excluded.",
        "- **high** — within protect radius of the active site, excluded.",
        "- **medium** — between protect and caution radius, marked for caution.",
        "- **interface** — near another protein chain, excluded by default.",
        "- **lower** — beyond caution radius, eligible as candidate region.",
        "",
        "## Required Validation Plan",
        "",
        (
            "1. **Verify structural context.** Confirm the biological assembly, "
            "numbering, active-site coverage, ligands, cofactors, interfaces, "
            "and any additional residues that must remain protected."
        ),
        (
            "2. **Choose substitutions independently.** Use conservation, "
            "sequence-family evidence, or a validated sequence-design method; "
            "EnzyPilot ranks positions and does not choose amino acids."
        ),
        (
            "3. **Evaluate structure and stability.** Apply an appropriate "
            "mutation-level method such as FoldX or Rosetta and inspect relaxed "
            "or predicted structures for clashes and local disruption."
        ),
        (
            "4. **Evaluate functional risk.** Check catalytic geometry, substrate "
            "access, ligand interactions, and oligomeric context with methods "
            "appropriate to the enzyme and question."
        ),
        (
            "5. **Validate experimentally.** Measure expression, folding, "
            "stability, kinetics, and relevant controls. Only wet-lab evidence "
            "can support a performance claim."
        ),
        "",
        "## Limitations",
        "",
        "See `limitations.md` for the full statement. In short, this is a heuristic "
        "planning demo, not a validated predictor.",
    ]
    return "\n".join(lines)


def run_pipeline(config: RunConfig) -> RunResult:
    """Execute one EnzyPilot run end to end."""
    parsed_residues = parse_residue_list(config.active_site)
    if not parsed_residues:
        raise ValueError("No active-site residues parsed from --active-site input.")

    pdb_path, pdb_source = _resolve_pdb_input(config.pdb, config.data_dir)
    provenance = collect_run_provenance(
        pdb_path,
        source_label=pdb_source,
        structure_kind=config.structure_kind,
    )
    effective_structure_kind = provenance["input_structure"]["structure_kind"][
        "effective"
    ]

    profile = get_profile(config.objective)
    default_protect = (
        5.0 if config.scoring_version == "structure_v2" else profile["protect_radius"]
    )
    default_caution = (
        10.0
        if config.scoring_version == "structure_v2"
        else profile["caution_radius"]
    )
    protect_radius = (
        config.protect_radius
        if config.protect_radius is not None
        else default_protect
    )
    caution_radius = (
        config.caution_radius
        if config.caution_radius is not None
        else default_caution
    )
    if protect_radius > caution_radius:
        raise ValueError(
            "Effective protect_radius must be <= caution_radius "
            f"(got {protect_radius} vs {caution_radius})."
        )

    structure = load_structure(pdb_path)
    validated_frame, resolved_active = validate_residue_references(
        structure=structure,
        chain_id=config.chain,
        requested=parsed_residues,
    )

    feature_metadata: dict[str, Any]
    if config.scoring_version == "structure_v2":
        structure_df, feature_metadata = compute_structure_features(
            structure=structure,
            pdb_path=pdb_path,
            chain_id=config.chain,
            active_residues=resolved_active,
            dssp_mode=config.dssp,
            structure_kind=effective_structure_kind,
        )
        feature_df = add_features(structure_df)
        feature_df = add_structure_v2_scores(
            feature_df,
            objective=config.objective,
            disabled_features=set(
                feature_metadata.get("disabled_scoring_features", [])
            ),
        )
    else:
        residue_df = validated_frame.drop(columns=["_residue"])
        active_identities = {
            (item.number, item.insertion_code) for item in resolved_active
        }
        active_site_df = residue_df[
            residue_df.apply(
                lambda row: (
                    int(row["residue_number"]),
                    str(row.get("insertion_code", "") or ""),
                )
                in active_identities,
                axis=1,
            )
        ]
        analyzed_df = compute_distance_to_active_site(residue_df, active_site_df)
        feature_df = add_features(analyzed_df)
        feature_df = score_residues(
            feature_df,
            weights=profile["weights"],
            distance_scale=config.distance_scale,
        )
        feature_metadata = {
            "feature_set": "baseline",
            "enabled_features": [
                "ca_active_site_distance",
                "ca_neighbor_density",
                "residue_safety",
            ],
            "optional_features": {"dssp": False},
            "notes": ["Baseline scoring selected."],
        }

    raw_goal = config.goal_text or "(no goal text provided)"
    parsed_goal = parse_goal(
        enzyme_name=config.enzyme_name,
        goal_text=raw_goal,
        constraints_text="Protect user-specified active-site residues.",
        objective=config.objective,
    )

    active_site_meta = _build_active_site_metadata(resolved_active)
    active_identities = {
        (item.number, item.insertion_code) for item in resolved_active
    }
    candidates_df, classified_df = _select_candidates(
        feature_df,
        active_site_set=active_identities,
        protect_radius=protect_radius,
        caution_radius=caution_radius,
        objective=config.objective,
        max_candidates=config.max_candidates,
        scoring_version=config.scoring_version,
        allow_interface_candidates=config.allow_interface_candidates,
        interface_cutoff=config.interface_cutoff,
        hetero_warning_cutoff=config.hetero_warning_cutoff,
    )

    summary = build_run_summary(
        parsed_goal=parsed_goal,
        profile=profile,
        pdb_source=pdb_source,
        chain_id=config.chain,
        active_site_labels=[r["label"] for r in active_site_meta],
        n_residues_analysed=int(len(feature_df)),
        n_candidates=int(len(candidates_df)),
        structure_kind=effective_structure_kind,
    )

    if config.out_dir:
        out_dir = Path(config.out_dir)
    else:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        out_dir = Path("outputs") / f"run_{timestamp}"
    out_dir.mkdir(parents=True, exist_ok=True)

    report_md = _build_design_report(
        parsed_goal=parsed_goal,
        profile=profile,
        summary=summary,
        active_site_meta=active_site_meta,
        candidates_df=candidates_df,
        protect_radius=protect_radius,
        caution_radius=caution_radius,
        scoring_version=config.scoring_version,
        feature_metadata=feature_metadata,
    )
    limitations_md = build_limitations_text(
        enzyme_name=config.enzyme_name,
        objective=profile["name"],
        pdb_source=pdb_source,
        n_active_site=len(active_site_meta),
        scoring_version=config.scoring_version,
        structure_kind=effective_structure_kind,
        bfactor_semantics=str(feature_metadata.get("bfactor_semantics", "not_used")),
    )

    trace = {
        "pipeline_version": f"enzypilot-{__version__}",
        "provenance": provenance,
        "config": asdict(config),
        "parsed_goal": parsed_goal,
        "objective_profile": dict(profile),
        "active_site_residues": active_site_meta,
        "thresholds": {
            "protect_radius": protect_radius,
            "caution_radius": caution_radius,
            "distance_scale": config.distance_scale,
            "max_candidates": config.max_candidates,
            "interface_cutoff": config.interface_cutoff,
            "hetero_warning_cutoff": config.hetero_warning_cutoff,
        },
        "scoring_version": config.scoring_version,
        "feature_provenance": feature_metadata,
        "summary": summary,
        "candidate_residue_labels": [
            str(label) for label in candidates_df.get("residue_label", [])
        ],
        "warnings": [
            "Candidate regions are deterministic heuristics for review, not validated designs.",
            "No biophysical predictor (ΔΔG, Tm, kcat, Km, KD) is computed.",
            "External tools (RFdiffusion, ProteinMPNN, AlphaFold/ColabFold, FoldX/Rosetta, docking, wet-lab) are required before any scientific claim.",
        ],
    }

    candidate_csv = out_dir / "candidate_mutations.csv"
    report_path = out_dir / "design_report.md"
    trace_path = out_dir / "trace.json"
    limitations_path = out_dir / "limitations.md"

    candidates_df.to_csv(candidate_csv, index=False)
    report_path.write_text(report_md, encoding="utf-8")
    trace_path.write_text(json.dumps(trace, indent=2, default=str), encoding="utf-8")
    limitations_path.write_text(limitations_md, encoding="utf-8")

    return RunResult(
        out_dir=str(out_dir),
        paths={
            "candidate_csv": str(candidate_csv),
            "design_report": str(report_path),
            "trace_json": str(trace_path),
            "limitations": str(limitations_path),
        },
        summary=summary,
        candidates=candidates_df.to_dict(orient="records"),
        residues=classified_df.to_dict(orient="records"),
    )
