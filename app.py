"""Unified Streamlit interface for EnzyPilot 0.3."""

from __future__ import annotations

import io
import tempfile
import zipfile
from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

from enzypilot.benchmark import BenchmarkConfig, run_benchmark
from enzypilot.denovo import DenovoConfig, run_denovo
from enzypilot.pipeline import RunConfig, run_pipeline
from enzypilot.structure import available_chains
from src.pdb_analyzer import load_structure


PROJECT_ROOT = Path(__file__).resolve().parent
DEMO_PDB = PROJECT_ROOT / "data" / "5xjh.pdb"


def _new_run_dir(prefix: str) -> Path:
    return Path(tempfile.mkdtemp(prefix=f"enzypilot-{prefix}-"))


def _uploaded_pdb(uploaded: object, run_dir: Path) -> Path:
    path = run_dir / "uploaded.pdb"
    path.write_bytes(uploaded.getvalue())
    return path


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


def _download_artifacts(paths: dict[str, str], key_prefix: str) -> None:
    st.download_button(
        "Download all artefacts (.zip)",
        data=_zip_paths(paths),
        file_name=f"{key_prefix}_artefacts.zip",
        mime="application/zip",
        key=f"{key_prefix}-zip",
    )
    columns = st.columns(min(len(paths), 3))
    for index, (label, path) in enumerate(paths.items()):
        candidate = Path(path)
        if not candidate.exists() or not candidate.is_file():
            continue
        columns[index % len(columns)].download_button(
            label.replace("_", " ").title(),
            data=candidate.read_bytes(),
            file_name=candidate.name,
            key=f"{key_prefix}-{label}",
        )


def _mutation_tab() -> None:
    st.subheader("Mutation-position planning")
    st.caption(
        "Ranks residue positions for expert review. It does not propose a "
        "specific amino-acid substitution or predict experimental success."
    )

    source = st.radio(
        "Structure source",
        ["Bundled PETase demo", "PDB ID", "Upload PDB"],
        horizontal=True,
        key="mutation-source",
    )
    uploaded = None
    pdb_value = str(DEMO_PDB)
    if source == "PDB ID":
        pdb_value = st.text_input("PDB ID", "5XJH", key="mutation-pdb-id")
    elif source == "Upload PDB":
        uploaded = st.file_uploader(
            "Upload a PDB file",
            type=["pdb"],
            key="mutation-upload",
        )

    if source == "Bundled PETase demo":
        chain_options = _chain_choices(DEMO_PDB)
        chain = st.selectbox("Chain", chain_options, key="mutation-chain-demo")
    elif source == "Upload PDB" and uploaded is not None:
        preview_dir = _new_run_dir("upload-preview")
        preview_path = _uploaded_pdb(uploaded, preview_dir)
        chain_options = _chain_choices(preview_path)
        chain = st.selectbox("Chain", chain_options, key="mutation-chain-upload")
        st.caption(f"Detected chains: {', '.join(chain_options)}")
    else:
        chain = st.text_input(
            "Chain",
            "A",
            help="The selected PDB ID is validated when the analysis starts.",
            key="mutation-chain-id",
        )
    active_site = st.text_input(
        "Protected active-site residues",
        "SER160,ASP206,HIS237",
        help="Use SER160^A when a PDB insertion code is required.",
    )
    left, right = st.columns(2)
    objective = left.selectbox(
        "Objective",
        ["thermostability", "activity_preservation", "solubility", "general"],
    )
    scoring_version = right.selectbox(
        "Scoring version",
        ["structure_v2", "baseline"],
    )
    dssp = left.selectbox("DSSP", ["auto", "off", "required"])
    allow_interface = right.checkbox("Allow chain-interface candidates")
    max_candidates = st.slider("Maximum candidates", 1, 50, 12)

    if st.button("Run mutation analysis", type="primary"):
        run_dir = _new_run_dir("mutation")
        try:
            if source == "Upload PDB":
                if uploaded is None:
                    raise ValueError("Upload a PDB file before running.")
                pdb_value = str(_uploaded_pdb(uploaded, run_dir))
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
                )
            )
        except Exception as exc:
            st.error(str(exc))
            return

        st.session_state["mutation-result"] = result

    result = st.session_state.get("mutation-result")
    if result is None:
        return

    metric_columns = st.columns(3)
    metric_columns[0].metric("Residues analysed", result.summary["n_residues_analysed"])
    metric_columns[1].metric("Candidates", result.summary["n_candidates"])
    metric_columns[2].metric(
        "Scoring",
        result.residues[0]["scoring_version"] if result.residues else "n/a",
    )

    candidates = pd.DataFrame(result.candidates)
    if candidates.empty:
        st.info("No candidate positions passed the current safeguards.")
    else:
        st.dataframe(
            candidates[
                [
                    "residue_label",
                    "candidate_score",
                    "strategy_label",
                    "heavy_atom_distance_to_active_site",
                    "relative_sasa",
                    "feature_warnings",
                ]
            ],
            hide_index=True,
            width="stretch",
        )
        st.plotly_chart(
            px.scatter(
                candidates,
                x="heavy_atom_distance_to_active_site",
                y="candidate_score",
                color="strategy_label",
                hover_name="residue_label",
                title="Candidate score versus active-site distance",
            ),
            width="stretch",
        )

    residues = pd.DataFrame(result.residues)
    if not residues.empty:
        residues["display_group"] = residues["editable"].map(
            {True: "eligible", False: "protected/risk"}
        )
        st.plotly_chart(
            px.scatter_3d(
                residues,
                x="x",
                y="y",
                z="z",
                color="display_group",
                hover_name="residue_label",
                title="Residue C-alpha map",
            ),
            width="stretch",
        )
    _download_artifacts(result.paths, "mutation")


def _denovo_tab() -> None:
    st.subheader("De novo protocol generator")
    st.caption(
        "Validates a motif and writes dry-run RFdiffusion/ProteinMPNN plans. "
        "No backbone, sequence, or structure is generated."
    )
    uploaded = st.file_uploader("Motif PDB", type=["pdb"], key="denovo-upload")
    use_demo = st.checkbox("Use bundled PETase structure", value=True)
    chain = st.text_input("Motif chain", "A")
    motif = st.text_input("Motif residues", "SER160,ASP206,HIS237")
    scaffold = st.text_input("Scaffold length", "120-180")
    designs = st.number_input("Backbone plans", 1, 100, 8)

    if st.button("Generate de novo protocol"):
        run_dir = _new_run_dir("denovo")
        try:
            if use_demo:
                pdb_path = DEMO_PDB
            elif uploaded is not None:
                pdb_path = _uploaded_pdb(uploaded, run_dir)
            else:
                raise ValueError("Upload a motif PDB or select the bundled demo.")
            result = run_denovo(
                DenovoConfig(
                    motif_pdb=str(pdb_path),
                    motif_residues=motif,
                    chain=chain,
                    scaffold_length=scaffold,
                    num_designs=int(designs),
                    out_dir=str(run_dir / "outputs"),
                    dry_run=True,
                )
            )
        except Exception as exc:
            st.error(str(exc))
            return
        st.session_state["denovo-result"] = result

    result = st.session_state.get("denovo-result")
    if result is None:
        return
    st.success("Motif validated and protocol files generated.")
    status = pd.DataFrame(
        [
            {
                "tool": "RFdiffusion",
                "available": result.summary["rfdiffusion_available"],
                "executed": result.rfdiffusion["executed"],
            },
            {
                "tool": "ProteinMPNN",
                "available": result.summary["proteinmpnn_available"],
                "executed": result.proteinmpnn["executed"],
            },
        ]
    )
    st.dataframe(status, hide_index=True)
    st.code(Path(result.paths["protocol"]).read_text(encoding="utf-8"), language="markdown")
    _download_artifacts(result.paths, "denovo")


def _benchmark_tab() -> None:
    st.subheader("Literature position-recovery benchmark")
    st.caption(
        "Compares baseline and structure_v2 rankings. Experimental effect "
        "sizes from different papers are not pooled."
    )
    st.warning(
        "The first run downloads public PDB structures and may take several minutes."
    )
    dssp = st.selectbox("Benchmark DSSP policy", ["auto", "off", "required"])
    if st.button("Run literature benchmark"):
        run_dir = _new_run_dir("benchmark")
        try:
            result = run_benchmark(
                BenchmarkConfig(
                    out_dir=str(run_dir / "outputs"),
                    data_dir=str(run_dir / "data"),
                    dssp=dssp,
                )
            )
        except Exception as exc:
            st.error(str(exc))
            return
        st.session_state["benchmark-result"] = result

    result = st.session_state.get("benchmark-result")
    if result is None:
        return
    st.metric(
        "PET-hydrolase macro recall@20",
        result.summary["pet_macro_recall_at_20"],
    )
    frame = pd.DataFrame(result.rows)
    st.dataframe(frame, hide_index=True, width="stretch")
    chart_data = frame[
        (frame["status"] == "ok") & frame["recall_at_20"].notna()
    ]
    if not chart_data.empty:
        st.plotly_chart(
            px.bar(
                chart_data,
                x="target_id",
                y="recall_at_20",
                color="scoring_version",
                barmode="group",
            ),
            width="stretch",
        )
    _download_artifacts(result.paths, "benchmark")


def main() -> None:
    st.set_page_config(page_title="EnzyPilot 0.3", page_icon="EP", layout="wide")
    st.title("EnzyPilot 0.3")
    st.warning(
        "Planning and protocol-generation software only. Outputs are not "
        "validated enzyme designs or experimental predictions."
    )
    with st.expander("中文说明"):
        st.markdown(
            "本工具用于酶工程候选位置筛选和流程规划，不会预测实验结果，"
            "也不会自动生成经过验证的突变。所有输出都需要结构审查、"
            "专业计算和湿实验验证。"
        )
    mutation, denovo, benchmark = st.tabs(["Mutation", "De Novo", "Benchmark"])
    with mutation:
        _mutation_tab()
    with denovo:
        _denovo_tab()
    with benchmark:
        _benchmark_tab()


if __name__ == "__main__":
    main()
