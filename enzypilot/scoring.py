"""Interpretable residue scoring for EnzyPilot.

Features computed per residue:
    - distance_to_active_site: CA-min-distance to provided active-site residues
    - neighbor_count: number of CA atoms within 10 Å (a coarse burial proxy)
    - exposure_score: 1 − (neighbor_count / max neighbor_count in this chain)
      NOTE: this is a per-chain CA-density inverse. It is NOT a real SASA
      calculation, and scores from different runs / different proteins are
      not comparable on the same scale.
    - safety_score: 0 for GLY/PRO/CYS (structurally special), 1 otherwise.
      The pipeline filters these residues out of *candidates*. It does NOT
      surface engineering strategies that *introduce* PRO (loop
      rigidification) or *introduce* CYS (engineered disulfides), even
      though those are common thermostability levers.
    - residue_class: hydrophobic / polar / charged / aromatic / special.
      HIS is labelled polar because its protonation state depends on
      microenvironment; calling it "charged" would be wrong more often
      than right.
    - distance_score: distance / 20 Å, saturating at 1.0. Residues farther
      than 20 Å are indistinguishable in this feature.

These features are deterministic and easy to read. None of them estimate
real biophysical quantities (ΔΔG, Tm, kcat, Km, KD, SASA, expression).
"""

from __future__ import annotations

import pandas as pd


SPECIAL_STRUCTURAL = {"GLY", "PRO", "CYS"}

RESIDUE_CLASS = {
    "ALA": "hydrophobic", "VAL": "hydrophobic", "LEU": "hydrophobic",
    "ILE": "hydrophobic", "MET": "hydrophobic",
    "PHE": "aromatic", "TYR": "aromatic", "TRP": "aromatic",
    "SER": "polar", "THR": "polar", "ASN": "polar", "GLN": "polar",
    "HIS": "polar",
    "LYS": "charged", "ARG": "charged", "ASP": "charged", "GLU": "charged",
    "GLY": "special", "PRO": "special", "CYS": "special",
}

NEIGHBOR_RADIUS = 10.0


def compute_neighbor_counts(residue_df: pd.DataFrame) -> pd.Series:
    """Return CA neighbor counts within NEIGHBOR_RADIUS for each residue.

    A higher count is a coarse proxy for being buried in the protein core;
    a lower count is a coarse proxy for surface exposure. This is NOT a real
    SASA calculation — it is a planning heuristic.
    """
    coords = residue_df[["x", "y", "z"]].to_numpy(dtype=float)
    n = len(coords)
    counts = [0] * n
    radius_sq = NEIGHBOR_RADIUS * NEIGHBOR_RADIUS
    for i in range(n):
        xi, yi, zi = coords[i]
        c = 0
        for j in range(n):
            if j == i:
                continue
            dx = xi - coords[j, 0]
            dy = yi - coords[j, 1]
            dz = zi - coords[j, 2]
            if dx * dx + dy * dy + dz * dz <= radius_sq:
                c += 1
        counts[i] = c
    return pd.Series(counts, index=residue_df.index, name="neighbor_count")


def add_features(residue_df: pd.DataFrame) -> pd.DataFrame:
    """Add interpretable feature columns to a residue DataFrame."""
    required = {"residue_name", "x", "y", "z", "min_distance_to_active_site"}
    missing = required - set(residue_df.columns)
    if missing:
        raise ValueError(f"residue_df missing columns: {sorted(missing)}")

    df = residue_df.copy().reset_index(drop=True)
    df["neighbor_count"] = compute_neighbor_counts(df)

    max_neighbors = max(int(df["neighbor_count"].max()), 1)
    df["exposure_score"] = 1.0 - df["neighbor_count"] / max_neighbors

    df["residue_class"] = df["residue_name"].str.upper().map(RESIDUE_CLASS).fillna("other")
    df["safety_score"] = df["residue_name"].str.upper().apply(
        lambda name: 0.0 if name in SPECIAL_STRUCTURAL else 1.0
    )

    return df


def normalised_distance(distance: float, scale: float = 20.0) -> float:
    """Map a distance (A) to [0, 1] with saturation at `scale`."""
    if distance <= 0:
        return 0.0
    if distance >= scale:
        return 1.0
    return float(distance) / float(scale)


def score_residues(
    feature_df: pd.DataFrame,
    weights: dict[str, float],
    distance_scale: float = 20.0,
) -> pd.DataFrame:
    """Combine features into an interpretable per-residue score.

    Returns a copy of feature_df with `distance_score` and `candidate_score`
    columns added. All weights are normalised to sum to 1 so a profile
    cannot accidentally produce scores outside [0, 1].
    """
    df = feature_df.copy()
    df["distance_score"] = df["min_distance_to_active_site"].apply(
        lambda d: normalised_distance(float(d), distance_scale)
    )

    w_distance = float(weights.get("distance", 0.0))
    w_exposure = float(weights.get("exposure", 0.0))
    w_safety = float(weights.get("safety", 0.0))
    total = w_distance + w_exposure + w_safety
    if total <= 0:
        total = 1.0
    w_distance, w_exposure, w_safety = (
        w_distance / total,
        w_exposure / total,
        w_safety / total,
    )

    df["candidate_score"] = (
        w_distance * df["distance_score"]
        + w_exposure * df["exposure_score"]
        + w_safety * df["safety_score"]
    )
    return df


STRUCTURE_V2_WEIGHTS = {
    "thermostability": {
        "distance": 0.30,
        "exposure": 0.30,
        "rigidity": 0.20,
        "safety": 0.20,
    },
    "activity_preservation": {
        "distance": 0.55,
        "exposure": 0.20,
        "rigidity": 0.15,
        "safety": 0.10,
    },
    "solubility": {
        "distance": 0.20,
        "exposure": 0.55,
        "rigidity": 0.15,
        "safety": 0.10,
    },
    "general": {
        "distance": 0.35,
        "exposure": 0.30,
        "rigidity": 0.20,
        "safety": 0.15,
    },
}


def add_structure_v2_scores(
    feature_df: pd.DataFrame,
    objective: str,
    disabled_features: set[str] | None = None,
) -> pd.DataFrame:
    """Score structure_v2 features with explicit, inspectable weights."""
    disabled = disabled_features or set()
    df = feature_df.copy()
    weights = dict(
        STRUCTURE_V2_WEIGHTS.get(objective, STRUCTURE_V2_WEIGHTS["general"])
    )

    df["distance_score"] = (
        df["heavy_atom_distance_to_active_site"].astype(float) / 15.0
    ).clip(lower=0.0, upper=1.0)
    df["exposure_score"] = df["relative_sasa"].astype(float).clip(0.0, 1.0)
    df["rigidity_score"] = (
        1.0 - df["bfactor_percentile"].astype(float)
    ).clip(0.0, 1.0)
    if "rigidity" in disabled:
        df["rigidity_score"] = float("nan")
    df["safety_score"] = df["residue_name"].str.upper().apply(
        lambda name: 0.0 if name in SPECIAL_STRUCTURAL else 1.0
    )

    feature_columns = {
        "distance": "distance_score",
        "exposure": "exposure_score",
        "rigidity": "rigidity_score",
        "safety": "safety_score",
    }
    active_weights = {
        name: weight
        for name, weight in weights.items()
        if name not in disabled and weight > 0
    }
    total = sum(active_weights.values()) or 1.0
    df["candidate_score"] = 0.0
    for name, weight in active_weights.items():
        df["candidate_score"] += (
            weight / total
        ) * df[feature_columns[name]].astype(float)
    return df


def strategy_label(row: pd.Series) -> str:
    """Assign a review strategy without proposing a concrete substitution."""
    secondary = str(row.get("secondary_structure", "") or "")
    relative_sasa = float(row.get("relative_sasa", 0.0) or 0.0)
    bfactor = float(row.get("bfactor_percentile", 0.0) or 0.0)
    rigidity_available = bool(row.get("rigidity_available", True))
    residue_class = str(row.get("residue_class", "other"))

    if relative_sasa >= 0.45 and residue_class in {"charged", "polar"}:
        return "surface_charge_review"
    if (rigidity_available and bfactor >= 0.70) or secondary in {"-", "S", "T"}:
        return "flexible_loop_review"
    if relative_sasa <= 0.20:
        return "core_packing_review"
    return "conservative_substitution_review"
