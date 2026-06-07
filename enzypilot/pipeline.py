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
    get_active_site_coordinates,
    get_residue_ca_coordinates,
    load_structure,
)
from src.utils import download_pdb

from .objectives import get_profile
from .reports import build_limitations_text, build_run_summary
from .residue_input import parse_residue_list, residue_numbers
from .scoring import SPECIAL_STRUCTURAL, add_features, score_residues


CANDIDATE_COLUMNS = [
    "residue_label",
    "residue_name",
    "residue_number",
    "residue_class",
    "min_distance_to_active_site",
    "neighbor_count",
    "exposure_score",
    "distance_score",
    "safety_score",
    "candidate_score",
    "risk_level",
    "editable",
    "edit_recommendation",
    "suggested_strategy",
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

    def __post_init__(self) -> None:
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


@dataclass
class RunResult:
    out_dir: str
    paths: dict[str, str]
    summary: dict[str, Any]
    candidates: list[dict[str, Any]] = field(default_factory=list)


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
    parsed_residues: list[dict[str, object]],
    feature_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Fill in residue names from the structure when only numbers were given."""
    out: list[dict[str, Any]] = []
    by_number = {int(r["residue_number"]): r for _, r in feature_df.iterrows()}
    for item in parsed_residues:
        number = int(item["number"])
        struct_row = by_number.get(number)
        if struct_row is not None:
            resolved_name = str(struct_row["residue_name"]).upper()
        else:
            resolved_name = str(item.get("name") or "UNK").upper()
        label = f"{resolved_name.title()}{number}"
        out.append(
            {
                "name": resolved_name,
                "number": number,
                "label": label,
                "role": "user-specified active-site residue",
            }
        )
    return out


def _classify_row(
    row: pd.Series,
    active_site_set: set[int],
    protect_radius: float,
    caution_radius: float,
    objective: str,
) -> tuple[str, bool, str, str]:
    """Return (risk_level, editable, edit_recommendation, rationale)."""
    residue_number = int(row["residue_number"])
    distance = float(row["min_distance_to_active_site"])

    if residue_number in active_site_set:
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
    return (
        "lower",
        True,
        "editable",
        (
            "Outside caution radius by CA distance; candidate region for "
            f"{objective}-oriented exploration."
        ),
    )


def _select_candidates(
    feature_df: pd.DataFrame,
    active_site_set: set[int],
    protect_radius: float,
    caution_radius: float,
    objective: str,
    max_candidates: int,
) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for _, row in feature_df.iterrows():
        risk_level, editable, edit_recommendation, rationale = _classify_row(
            row, active_site_set, protect_radius, caution_radius, objective
        )
        rows.append(
            {
                "residue_label": row["residue_label"],
                "residue_name": row["residue_name"],
                "residue_number": int(row["residue_number"]),
                "residue_class": row.get("residue_class", "other"),
                "min_distance_to_active_site": float(row["min_distance_to_active_site"]),
                "neighbor_count": int(row.get("neighbor_count", 0)),
                "exposure_score": float(row.get("exposure_score", 0.0)),
                "distance_score": float(row.get("distance_score", 0.0)),
                "safety_score": float(row.get("safety_score", 0.0)),
                "candidate_score": float(row.get("candidate_score", 0.0)),
                "risk_level": risk_level,
                "editable": bool(editable),
                "edit_recommendation": edit_recommendation,
                "suggested_strategy": (
                    "Review the residue in 3D; consider conservative substitutions "
                    "only after structural and computational follow-up."
                ),
                "rationale": rationale,
                "validation_required": True,
            }
        )

    classified = pd.DataFrame(rows, columns=CANDIDATE_COLUMNS)
    if classified.empty:
        return classified

    eligible = classified[
        classified["editable"]
        & (~classified["residue_name"].str.upper().isin(SPECIAL_STRUCTURAL))
    ].copy()

    return (
        eligible.sort_values(
            by=["candidate_score", "min_distance_to_active_site", "residue_number"],
            ascending=[False, False, True],
        )
        .head(max_candidates)
        .reset_index(drop=True)
    )


def _format_candidates_markdown(candidates_df: pd.DataFrame) -> str:
    if candidates_df.empty:
        return "_No candidate regions were selected by the current filters._"

    columns = [
        "residue_label",
        "min_distance_to_active_site",
        "exposure_score",
        "candidate_score",
        "residue_class",
        "risk_level",
        "rationale",
    ]
    available = [c for c in columns if c in candidates_df.columns]
    table = candidates_df[available].copy()
    for col in ("min_distance_to_active_site", "exposure_score", "candidate_score"):
        if col in table.columns:
            table[col] = table[col].map(lambda v: round(float(v), 3))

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
        "- `min_distance_to_active_site` — CA-minimum distance to any active-site residue (Å).",
        "- `neighbor_count` — number of CA atoms within 10 Å (coarse burial proxy).",
        "- `exposure_score` — 1 − normalised neighbour count (higher → more exposed).",
        "- `distance_score` — distance normalised to a 20 Å scale.",
        "- `safety_score` — 0 for GLY/PRO/CYS, otherwise 1.",
        "- `candidate_score` — weighted blend defined by the chosen objective.",
        "",
        "## Risk Levels",
        "",
        "- **protected** — user-listed active-site residue, excluded.",
        "- **high** — within protect radius of the active site, excluded.",
        "- **medium** — between protect and caution radius, marked for caution.",
        "- **lower** — beyond caution radius, eligible as candidate region.",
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

    profile = get_profile(config.objective)
    protect_radius = (
        config.protect_radius
        if config.protect_radius is not None
        else profile["protect_radius"]
    )
    caution_radius = (
        config.caution_radius
        if config.caution_radius is not None
        else profile["caution_radius"]
    )

    structure = load_structure(pdb_path)
    residue_df = get_residue_ca_coordinates(structure, config.chain)

    active_numbers = residue_numbers(parsed_residues)
    active_site_df = get_active_site_coordinates(residue_df, active_numbers)
    found_numbers = set(int(n) for n in active_site_df["residue_number"].tolist())
    missing_numbers = [n for n in active_numbers if int(n) not in found_numbers]
    if missing_numbers:
        raise ValueError(
            f"Active-site residue numbers not found in chain {config.chain!r}: "
            f"{missing_numbers}. Check the PDB numbering against your --active-site input."
        )
    analyzed_df = compute_distance_to_active_site(residue_df, active_site_df)
    feature_df = add_features(analyzed_df)
    feature_df = score_residues(
        feature_df,
        weights=profile["weights"],
        distance_scale=config.distance_scale,
    )

    raw_goal = config.goal_text or "(no goal text provided)"
    parsed_goal = parse_goal(
        enzyme_name=config.enzyme_name,
        goal_text=raw_goal,
        constraints_text="Protect user-specified active-site residues.",
        objective=config.objective,
    )

    active_site_meta = _build_active_site_metadata(parsed_residues, feature_df)
    candidates_df = _select_candidates(
        feature_df,
        active_site_set=set(active_numbers),
        protect_radius=protect_radius,
        caution_radius=caution_radius,
        objective=config.objective,
        max_candidates=config.max_candidates,
    )

    summary = build_run_summary(
        parsed_goal=parsed_goal,
        profile=profile,
        pdb_source=pdb_source,
        chain_id=config.chain,
        active_site_labels=[r["label"] for r in active_site_meta],
        n_residues_analysed=int(len(feature_df)),
        n_candidates=int(len(candidates_df)),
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
    )
    limitations_md = build_limitations_text(
        enzyme_name=config.enzyme_name,
        objective=profile["name"],
        pdb_source=pdb_source,
        n_active_site=len(active_site_meta),
    )

    trace = {
        "pipeline_version": "enzypilot-0.2.0",
        "config": asdict(config),
        "parsed_goal": parsed_goal,
        "objective_profile": dict(profile),
        "active_site_residues": active_site_meta,
        "thresholds": {
            "protect_radius": protect_radius,
            "caution_radius": caution_radius,
            "distance_scale": config.distance_scale,
            "max_candidates": config.max_candidates,
        },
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
    )
