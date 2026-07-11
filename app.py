"""Streamlit interface for EnzyPilot."""

from __future__ import annotations

import atexit
import hashlib
import io
import json
import shutil
import tempfile
import uuid
import zipfile
from pathlib import Path
from typing import Any

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from enzypilot import __version__
from enzypilot.benchmark import BenchmarkConfig, run_benchmark
from enzypilot.denovo import DenovoConfig, run_denovo
from enzypilot.pipeline import RunConfig, run_pipeline
from enzypilot.structure import available_chains
from src.pdb_analyzer import load_structure


PROJECT_ROOT = Path(__file__).resolve().parent
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"
REFERENCE_BENCHMARK = PROJECT_ROOT / "benchmarks" / "reference_results.json"
BENCHMARK_TARGET_LABELS = {
    "ispetase_5xjh": "IsPETase (5XJH)",
    "phl7_7nei": "PHL7 (7NEI)",
    "lcc_4eb0": "LCC (4EB0)",
    "rml_3tgl": "RML (3TGL)",
}


def _session_root() -> Path:
    """Return one disposable directory for the current Streamlit session."""
    state_key = "enzypilot-runtime-root"
    existing = st.session_state.get(state_key)
    if existing:
        return Path(existing)

    root = Path(tempfile.mkdtemp(prefix="enzypilot-session-"))
    st.session_state[state_key] = str(root)
    atexit.register(shutil.rmtree, root, ignore_errors=True)
    return root


def _new_run_dir(prefix: str) -> Path:
    path = _session_root() / "runs" / f"{prefix}-{uuid.uuid4().hex[:10]}"
    path.mkdir(parents=True, exist_ok=False)
    return path


def _upload_digest(uploaded: object | None) -> str | None:
    if uploaded is None:
        return None
    return hashlib.sha256(uploaded.getvalue()).hexdigest()


def _uploaded_pdb(uploaded: object, namespace: str) -> Path:
    """Materialise an upload once per content hash for previews and runs."""
    digest = _upload_digest(uploaded)
    assert digest is not None
    upload_dir = _session_root() / "uploads"
    upload_dir.mkdir(parents=True, exist_ok=True)
    path = upload_dir / f"{namespace}-{digest[:16]}.pdb"
    if not path.exists():
        path.write_bytes(uploaded.getvalue())
    return path


def _fingerprint(payload: dict[str, Any]) -> str:
    encoded = json.dumps(payload, sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _zip_paths(paths: dict[str, str]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in paths.values():
            candidate = Path(path)
            if candidate.exists() and candidate.is_file():
                archive.write(candidate, candidate.name)
    return buffer.getvalue()


def _chain_choices(pdb_path: Path) -> list[str]:
    try:
        return available_chains(load_structure(str(pdb_path)))
    except Exception:
        return ["A"]


def _read_json(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _display_label(value: object) -> str:
    return str(value).replace("_", " ").strip().title()


def _metric_rate(value: object) -> str:
    if value is None or pd.isna(value):
        return "n/a"
    return f"{float(value):.2f}"


def _stored_result(state_key: str, fingerprint: str) -> Any | None:
    stored = st.session_state.get(state_key)
    if not isinstance(stored, dict) or "result" not in stored:
        return None
    if stored.get("fingerprint") != fingerprint:
        st.warning("Inputs changed. Run the workflow again to refresh the results.")
        return None
    return stored["result"]


def _download_artifacts(paths: dict[str, str], key_prefix: str) -> None:
    available = {
        label: Path(path)
        for label, path in paths.items()
        if Path(path).exists() and Path(path).is_file()
    }
    if not available:
        return

    st.download_button(
        "Download run bundle",
        data=_zip_paths(paths),
        file_name=f"{key_prefix}_artefacts.zip",
        mime="application/zip",
        key=f"{key_prefix}-zip",
    )
    columns = st.columns(min(len(available), 3))
    for index, (label, candidate) in enumerate(available.items()):
        columns[index % len(columns)].download_button(
            _display_label(label),
            data=candidate.read_bytes(),
            file_name=candidate.name,
            key=f"{key_prefix}-{label}",
        )


def _candidate_table(candidates: pd.DataFrame) -> pd.DataFrame:
    columns = {
        "residue_label": "Residue",
        "candidate_score": "Score",
        "strategy_label": "Review strategy",
        "heavy_atom_distance_to_active_site": "Active-site distance (Angstrom)",
        "relative_sasa": "Relative SASA",
        "min_distance_to_other_chain": "Interface distance (Angstrom)",
        "feature_warnings": "Warnings",
    }
    table = candidates[list(columns)].copy().rename(columns=columns)
    table.insert(0, "Rank", range(1, len(table) + 1))
    for column in (
        "Score",
        "Active-site distance (Angstrom)",
        "Relative SASA",
        "Interface distance (Angstrom)",
    ):
        table[column] = pd.to_numeric(table[column], errors="coerce").round(3)
    table["Review strategy"] = table["Review strategy"].map(_display_label)
    table["Warnings"] = table["Warnings"].replace("", "None").map(_display_label)
    return table


def _structure_figure(
    residues: pd.DataFrame,
    candidate_labels: set[str],
) -> go.Figure:
    frame = residues.dropna(subset=["x", "y", "z"]).copy()
    frame["context"] = "Eligible context"
    frame.loc[~frame["editable"], "context"] = "Excluded by safeguard"
    frame.loc[frame["risk_level"] == "protected", "context"] = "Active site"
    frame.loc[
        frame["residue_label"].isin(candidate_labels),
        "context",
    ] = "Selected candidate"
    frame["hover"] = frame.apply(
        lambda row: (
            f"{row['residue_label']}<br>Risk: {_display_label(row['risk_level'])}"
            f"<br>Score: {float(row['candidate_score']):.3f}"
        ),
        axis=1,
    )

    figure = go.Figure()
    figure.add_trace(
        go.Scatter3d(
            x=frame["x"],
            y=frame["y"],
            z=frame["z"],
            mode="lines",
            line={"color": "#B8C0C8", "width": 3},
            hoverinfo="skip",
            name="Backbone trace",
        )
    )
    styles = {
        "Eligible context": ("#6F7B86", 3),
        "Excluded by safeguard": ("#D18B00", 5),
        "Active site": ("#C63D3D", 8),
        "Selected candidate": ("#16805B", 7),
    }
    for group, (color, size) in styles.items():
        subset = frame[frame["context"] == group]
        if subset.empty:
            continue
        figure.add_trace(
            go.Scatter3d(
                x=subset["x"],
                y=subset["y"],
                z=subset["z"],
                mode="markers",
                marker={"color": color, "size": size, "opacity": 0.9},
                text=subset["hover"],
                hovertemplate="%{text}<extra></extra>",
                name=group,
            )
        )
    figure.update_layout(
        height=560,
        margin={"l": 0, "r": 0, "t": 10, "b": 0},
        legend={"orientation": "h", "y": 1.02, "x": 0},
        scene={
            "aspectmode": "data",
            "xaxis_title": "X",
            "yaxis_title": "Y",
            "zaxis_title": "Z",
        },
    )
    return figure


def _mutation_audit(result: Any, residues: pd.DataFrame) -> None:
    trace = _read_json(result.paths["trace_json"])
    provenance = trace.get("provenance", {})
    structure = provenance.get("input_structure", {})
    kind = structure.get("structure_kind", {})
    features = trace.get("feature_provenance", {})

    risk_order = ["protected", "high", "medium", "interface", "lower"]
    counts = residues["risk_level"].value_counts()
    risk_table = pd.DataFrame(
        {
            "Risk class": [_display_label(item) for item in risk_order],
            "Residues": [int(counts.get(item, 0)) for item in risk_order],
            "Candidate eligible": [False, False, False, False, True],
        }
    )
    left, right = st.columns([2, 3])
    left.dataframe(risk_table, hide_index=True, width="stretch")
    right.dataframe(
        pd.DataFrame(
            [
                {"Field": "Input source", "Value": structure.get("source")},
                {
                    "Field": "SHA-256 prefix",
                    "Value": str(structure.get("sha256") or "")[:16],
                },
                {"Field": "Detected structure", "Value": kind.get("detected")},
                {"Field": "Effective structure", "Value": kind.get("effective")},
                {
                    "Field": "B-factor semantics",
                    "Value": features.get("bfactor_semantics", "not used"),
                },
                {
                    "Field": "Disabled scoring features",
                    "Value": ", ".join(
                        features.get("disabled_scoring_features", [])
                    )
                    or "None",
                },
                {
                    "Field": "EnzyPilot version",
                    "Value": provenance.get("software", {}).get("enzypilot"),
                },
            ]
        ),
        hide_index=True,
        width="stretch",
    )


def _mutation_results(result: Any) -> None:
    residues = pd.DataFrame(result.residues)
    candidates = pd.DataFrame(result.candidates)
    excluded = int((~residues["editable"]).sum()) if not residues.empty else 0

    metrics = st.columns(4)
    metrics[0].metric("Residues analysed", result.summary["n_residues_analysed"])
    metrics[1].metric("Candidates", result.summary["n_candidates"])
    metrics[2].metric("Safeguard exclusions", excluded)
    metrics[3].metric("Structure", _display_label(result.summary["structure_kind"]))

    candidate_view, structure_view, audit_view = st.tabs(
        ["Candidates", "Structure context", "Audit trail"]
    )
    with candidate_view:
        if candidates.empty:
            st.info("No candidate positions passed the current safeguards.")
        else:
            chart_candidates = candidates.assign(
                display_strategy=candidates["strategy_label"].map(_display_label)
            )
            st.dataframe(
                _candidate_table(candidates),
                hide_index=True,
                width="stretch",
            )
            chart = px.scatter(
                chart_candidates,
                x="heavy_atom_distance_to_active_site",
                y="candidate_score",
                color="display_strategy",
                hover_name="residue_label",
                labels={
                    "heavy_atom_distance_to_active_site": (
                        "Active-site distance (Angstrom)"
                    ),
                    "candidate_score": "Candidate score",
                    "display_strategy": "Review strategy",
                },
                color_discrete_sequence=px.colors.qualitative.Safe,
            )
            chart.update_traces(marker={"size": 10, "opacity": 0.85})
            chart.update_layout(height=390, margin={"t": 20, "b": 20})
            st.plotly_chart(chart, width="stretch")
    with structure_view:
        st.plotly_chart(
            _structure_figure(
                residues,
                set(candidates.get("residue_label", [])),
            ),
            width="stretch",
        )
    with audit_view:
        _mutation_audit(result, residues)

    st.divider()
    _download_artifacts(result.paths, "mutation")


def _mutation_tab() -> None:
    st.subheader("Mutation planning")
    st.caption("Maturity: deterministic heuristic for expert review")

    source = st.radio(
        "Structure source",
        ["Bundled PETase demo", "PDB ID", "Upload PDB"],
        horizontal=True,
        key="mutation-source",
    )
    uploaded = None
    pdb_value = str(DEMO_PDB)
    upload_hash = None
    if source == "PDB ID":
        pdb_value = st.text_input("PDB ID", "5XJH", key="mutation-pdb-id")
    elif source == "Upload PDB":
        uploaded = st.file_uploader(
            "Upload a PDB file",
            type=["pdb"],
            key="mutation-upload",
        )
        upload_hash = _upload_digest(uploaded)

    if source == "Bundled PETase demo":
        chain = st.selectbox(
            "Chain",
            _chain_choices(DEMO_PDB),
            key="mutation-chain-demo",
        )
    elif source == "Upload PDB" and uploaded is not None:
        preview_path = _uploaded_pdb(uploaded, "mutation")
        chain_options = _chain_choices(preview_path)
        chain = st.selectbox(
            "Chain",
            chain_options,
            key="mutation-chain-upload",
        )
    else:
        chain = st.text_input("Chain", "A", key="mutation-chain-id")

    active_site = st.text_input(
        "Protected active-site residues",
        "SER160,ASP206,HIS237",
        help="Use SER160^A when a PDB insertion code is required.",
        key="mutation-active-site",
    )

    with st.expander("Analysis settings"):
        first, second, third = st.columns(3)
        objective = first.selectbox(
            "Objective",
            ["thermostability", "activity_preservation", "solubility", "general"],
            key="mutation-objective",
        )
        scoring_version = second.selectbox(
            "Scoring model",
            ["structure_v2", "baseline"],
            key="mutation-scoring",
        )
        structure_label = third.selectbox(
            "Structure type",
            ["Auto detect", "Experimental", "Predicted"],
            help=(
                "Predicted structures treat the PDB B-factor field as coordinate "
                "confidence rather than experimental flexibility."
            ),
            key="mutation-structure-kind",
        )
        dssp = first.selectbox(
            "DSSP policy",
            ["auto", "off", "required"],
            key="mutation-dssp",
        )
        max_candidates = second.slider(
            "Maximum candidates",
            1,
            50,
            12,
            key="mutation-max-candidates",
        )
        allow_interface = third.checkbox(
            "Allow interface candidates",
            key="mutation-interface",
        )

    structure_kind = {
        "Auto detect": "auto",
        "Experimental": "experimental",
        "Predicted": "predicted",
    }[structure_label]
    current_fingerprint = _fingerprint(
        {
            "source": source,
            "pdb": pdb_value.strip().upper() if source == "PDB ID" else pdb_value,
            "upload_sha256": upload_hash,
            "chain": chain,
            "active_site": active_site,
            "objective": objective,
            "scoring_version": scoring_version,
            "structure_kind": structure_kind,
            "dssp": dssp,
            "max_candidates": max_candidates,
            "allow_interface": allow_interface,
        }
    )

    if st.button("Run mutation analysis", type="primary", key="mutation-run"):
        run_dir = _new_run_dir("mutation")
        try:
            if source == "Upload PDB":
                if uploaded is None:
                    raise ValueError("Upload a PDB file before running.")
                pdb_value = str(_uploaded_pdb(uploaded, "mutation"))
            with st.spinner("Analysing structure and applying safeguards..."):
                result = run_pipeline(
                    RunConfig(
                        pdb=pdb_value,
                        active_site=active_site,
                        objective=objective,
                        chain=chain,
                        enzyme_name="User target",
                        max_candidates=max_candidates,
                        out_dir=str(run_dir / "outputs"),
                        data_dir=str(run_dir / "data"),
                        scoring_version=scoring_version,
                        dssp=dssp,
                        allow_interface_candidates=allow_interface,
                        structure_kind=structure_kind,
                    )
                )
        except Exception as exc:
            st.error(str(exc))
        else:
            st.session_state["mutation-result"] = {
                "fingerprint": current_fingerprint,
                "result": result,
            }

    result = _stored_result("mutation-result", current_fingerprint)
    if result is not None:
        _mutation_results(result)


def _reference_benchmark() -> dict[str, Any] | None:
    if not REFERENCE_BENCHMARK.exists():
        return None
    return _read_json(REFERENCE_BENCHMARK)


def _benchmark_results(
    rows: list[dict[str, Any]],
    summary: dict[str, Any],
    paths: dict[str, str] | None,
    key_prefix: str,
) -> None:
    metrics = st.columns(4)
    metrics[0].metric(
        "Run status",
        "Complete" if summary.get("complete") else "Incomplete",
    )
    metrics[1].metric(
        "Raw recall@20",
        _metric_rate(summary.get("pet_macro_raw_recall_at_20")),
    )
    metrics[2].metric(
        "Safety-filtered recall@20",
        _metric_rate(summary.get("pet_macro_recall_at_20")),
    )
    metrics[3].metric(
        "Eligible-only recall@20",
        _metric_rate(summary.get("pet_macro_conditional_recall_at_20")),
    )
    conditional_targets = summary.get("pet_conditional_targets")
    scored_targets = summary.get("pet_targets_scored")
    if conditional_targets is not None and scored_targets is not None:
        st.caption(
            "Eligible-only macro includes "
            f"{conditional_targets} of {scored_targets} PET targets; targets "
            "with no eligible literature labels are reported as n/a."
        )

    frame = pd.DataFrame(rows)
    if frame.empty:
        st.info("No benchmark rows are available.")
        return

    display_frame = frame.assign(
        display_target=frame["target_id"].map(BENCHMARK_TARGET_LABELS).fillna(
            frame["target_id"]
        ),
        display_model=frame["scoring_version"].map(_display_label),
        display_status=frame["status"].map(_display_label),
    )
    for source, destination in (
        ("raw_recall_at_20", "display_raw_recall"),
        ("recall_at_20", "display_filtered_recall"),
        ("conditional_recall_at_20", "display_conditional_recall"),
        ("safety_conflict_rate", "display_safety_conflict"),
    ):
        display_frame[destination] = display_frame[source].map(_metric_rate)

    columns = {
        "display_target": "Target",
        "display_model": "Scoring model",
        "n_labels": "Labels",
        "n_eligible_labels": "Eligible labels",
        "display_raw_recall": "Raw recall@20",
        "display_filtered_recall": "Safety-filtered recall@20",
        "display_conditional_recall": "Eligible-only recall@20",
        "display_safety_conflict": "Safety conflict rate",
        "display_status": "Status",
    }
    st.dataframe(
        display_frame[list(columns)].rename(columns=columns),
        hide_index=True,
        width="stretch",
    )

    metric_options = {
        "Raw recall@20": "raw_recall_at_20",
        "Safety-filtered recall@20": "recall_at_20",
        "Eligible-only recall@20": "conditional_recall_at_20",
    }
    metric_label = st.radio(
        "Chart metric",
        list(metric_options),
        horizontal=True,
        key=f"{key_prefix}-chart-metric",
    )
    metric_column = metric_options[metric_label]
    chart_data = display_frame[
        (frame["status"] == "ok") & frame[metric_column].notna()
    ]
    if not chart_data.empty:
        chart = px.bar(
            chart_data,
            x="display_target",
            y=metric_column,
            color="display_model",
            barmode="group",
            labels={
                "display_target": "Target",
                metric_column: metric_label,
                "display_model": "Scoring model",
            },
            color_discrete_sequence=["#64748B", "#16805B"],
        )
        chart.update_layout(height=390, margin={"t": 20, "b": 20})
        st.plotly_chart(chart, width="stretch")

    errors = frame[frame["status"] == "error"]
    if not errors.empty:
        st.error(f"{len(errors)} benchmark runs failed. See the error column below.")
        st.dataframe(
            errors[["target_id", "scoring_version", "error"]],
            hide_index=True,
            width="stretch",
        )
    if paths:
        st.divider()
        _download_artifacts(paths, key_prefix)


def _benchmark_tab() -> None:
    st.subheader("Evidence")
    st.caption("Maturity: small literature position-recovery panel")

    reference = _reference_benchmark()
    if reference is not None:
        st.markdown("**Bundled reproducibility snapshot**")
        _benchmark_results(
            rows=reference["rows"],
            summary=reference["summary"],
            paths=None,
            key_prefix="benchmark-reference",
        )

    with st.expander("Run benchmark locally"):
        st.warning(
            "This downloads public PDB structures when they are not cached and "
            "can take several minutes."
        )
        dssp = st.selectbox(
            "DSSP policy",
            ["auto", "off", "required"],
            key="benchmark-dssp",
        )
        current_fingerprint = _fingerprint({"dssp": dssp})
        if st.button("Run literature benchmark", key="benchmark-run"):
            run_dir = _new_run_dir("benchmark")
            try:
                with st.spinner("Running the literature panel..."):
                    result = run_benchmark(
                        BenchmarkConfig(
                            out_dir=str(run_dir / "outputs"),
                            data_dir=str(run_dir / "data"),
                            dssp=dssp,
                        )
                    )
            except Exception as exc:
                st.error(str(exc))
            else:
                st.session_state["benchmark-result"] = {
                    "fingerprint": current_fingerprint,
                    "result": result,
                }

        result = _stored_result("benchmark-result", current_fingerprint)
        if result is not None:
            st.markdown("**Current local run**")
            _benchmark_results(
                rows=result.rows,
                summary=result.summary,
                paths=result.paths,
                key_prefix="benchmark-local",
            )


def _denovo_results(result: Any) -> None:
    st.info(
        "Motif validated and planning artefacts generated. No backbone or "
        "sequence was produced."
    )
    metrics = st.columns(4)
    metrics[0].metric("Backbone plans", result.summary["num_designs"])
    metrics[1].metric(
        "Sequence plans",
        result.summary["num_designs"] * result.summary["num_seq_per_backbone"],
    )
    metrics[2].metric("External runs", 0)
    metrics[3].metric("Mode", "Dry run")

    stage_status = (
        (
            "RFdiffusion",
            result.summary["rfdiffusion_available"],
            "Command template; verify the installed upstream release",
        ),
        (
            "ProteinMPNN",
            result.summary["proteinmpnn_available"],
            "Blocked until generated-backbone residue mapping",
        ),
        (
            "Validation",
            result.validation["status"]["available"],
            "Informational checklist only",
        ),
    )
    st.markdown("**Stage status**")
    for stage, detected, contract in stage_status:
        detected_label = "Yes" if detected else "No"
        st.markdown(
            f"**{stage}**  \n"
            f"Contract: {contract}. Tool detected: {detected_label}. "
            "Executed: No."
        )
    st.warning(
        "ProteinMPNN is blocked until RFdiffusion .trb mappings are converted "
        "into generated-backbone fixed-position JSONL files."
    )
    with st.expander("Protocol preview"):
        st.markdown(Path(result.paths["protocol"]).read_text(encoding="utf-8"))
    _download_artifacts(result.paths, "denovo")


def _denovo_tab() -> None:
    st.subheader("Experimental protocol")
    st.caption("Maturity: dry-run contract generation only")
    st.warning("This workflow does not execute RFdiffusion or ProteinMPNN.")

    use_demo = st.checkbox(
        "Use bundled PETase structure",
        value=True,
        key="denovo-use-demo",
    )
    uploaded = st.file_uploader(
        "Motif PDB",
        type=["pdb"],
        key="denovo-upload",
        disabled=use_demo,
    )
    first, second = st.columns(2)
    chain = first.text_input("Motif chain", "A", key="denovo-chain")
    motif = second.text_input(
        "Motif residues",
        "SER160,ASP206,HIS237",
        key="denovo-motif",
    )
    scaffold = first.text_input(
        "Scaffold length",
        "120-180",
        key="denovo-scaffold",
    )
    designs = second.number_input(
        "Backbone plans",
        1,
        100,
        8,
        key="denovo-designs",
    )
    with st.expander("Protocol settings"):
        left, right, third = st.columns(3)
        sequences = left.number_input(
            "Sequences per backbone",
            1,
            100,
            4,
            key="denovo-sequences",
        )
        flank = right.number_input(
            "Minimum flexible flank",
            1,
            100,
            20,
            key="denovo-flank",
        )
        temperature = third.number_input(
            "ProteinMPNN temperature",
            min_value=0.01,
            max_value=1.0,
            value=0.1,
            step=0.01,
            key="denovo-temperature",
        )

    current_fingerprint = _fingerprint(
        {
            "use_demo": use_demo,
            "upload_sha256": _upload_digest(uploaded),
            "chain": chain,
            "motif": motif,
            "scaffold": scaffold,
            "designs": int(designs),
            "sequences": int(sequences),
            "flank": int(flank),
            "temperature": float(temperature),
        }
    )
    if st.button(
        "Validate motif and generate plan",
        key="denovo-run",
    ):
        run_dir = _new_run_dir("denovo")
        try:
            if use_demo:
                pdb_path = DEMO_PDB
            elif uploaded is not None:
                pdb_path = _uploaded_pdb(uploaded, "denovo")
            else:
                raise ValueError("Upload a motif PDB or select the bundled demo.")
            result = run_denovo(
                DenovoConfig(
                    motif_pdb=str(pdb_path),
                    motif_residues=motif,
                    chain=chain,
                    scaffold_length=scaffold,
                    num_designs=int(designs),
                    num_seq_per_backbone=int(sequences),
                    flank_residues=int(flank),
                    temperature=float(temperature),
                    out_dir=str(run_dir / "outputs"),
                    dry_run=True,
                )
            )
        except Exception as exc:
            st.error(str(exc))
        else:
            st.session_state["denovo-result"] = {
                "fingerprint": current_fingerprint,
                "result": result,
            }

    result = _stored_result("denovo-result", current_fingerprint)
    if result is not None:
        _denovo_results(result)


def main() -> None:
    st.set_page_config(
        page_title=f"EnzyPilot {__version__}",
        page_icon="EP",
        layout="wide",
    )
    st.title("EnzyPilot")
    st.caption(f"Version {__version__} | deterministic research-planning build")
    st.warning(
        "Research planning only. Outputs are not validated enzyme designs or "
        "experimental predictions."
    )
    with st.expander("Scientific scope / 科学边界"):
        st.markdown(
            "EnzyPilot ranks residue positions for expert review, audits its own "
            "heuristic against a small literature panel, and generates dry-run "
            "protocol contracts. Every output requires independent structural, "
            "computational, and wet-lab validation.\n\n"
            "EnzyPilot 用于候选位点筛选、证据审计和实验性流程规划；所有输出均需经过"
            "独立的结构分析、计算验证和湿实验验证。"
        )

    planning, evidence, experimental = st.tabs(
        ["Plan", "Evidence", "Experimental"]
    )
    with planning:
        _mutation_tab()
    with evidence:
        _benchmark_tab()
    with experimental:
        _denovo_tab()


if __name__ == "__main__":
    main()
