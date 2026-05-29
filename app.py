"""Streamlit entry point for EnzyPilot.

This demo is a traceable workflow planner for enzyme redesign tasks. It does
not perform or claim experimentally validated enzyme design.
"""

from pathlib import Path

import pandas as pd
import streamlit as st

from src.goal_parser import parse_goal
from src.mutation_planner import plan_candidate_regions
from src.pdb_analyzer import analyze_pdb
from src.report_writer import (
    build_trace,
    build_validation_plan,
    generate_markdown_report,
    save_outputs,
)
from src.utils import DATA_DIR, OUTPUTS_DIR, download_pdb, load_json


DEFAULT_GOAL = "Improve thermostability while preserving catalytic activity"
METADATA_PATH = DATA_DIR / "petase_metadata.json"
PROTECT_RADIUS = 8.0
CAUTION_RADIUS = 14.0
MAX_CANDIDATES = 12


def _active_site_numbers(metadata: dict) -> list[int]:
    """Return active-site residue numbers from metadata."""
    return [
        int(residue["number"])
        for residue in metadata.get("active_site_residues", [])
    ]


def _active_site_labels(metadata: dict) -> str:
    """Return a readable catalytic-residue label string."""
    labels = [
        residue["label"]
        for residue in metadata.get("active_site_residues", [])
    ]
    return ", ".join(labels)


def _render_risk_explanation() -> None:
    """Show concise risk-level definitions used by the planner."""
    st.subheader("Risk Level Notes")
    st.markdown(
        """
- **protected:** catalytic triad residues; excluded from candidate regions.
- **high:** within the protected radius of the active site; excluded from candidate regions.
- **medium:** moderate CA-distance from the active site; requires careful review.
- **lower:** farther from the active site by CA-distance approximation; may be shown as a candidate region for further validation.
        """.strip()
    )


def _render_validation_plan(validation_plan: list[dict[str, str]]) -> None:
    """Show the cautious validation plan."""
    st.subheader("Validation Plan Placeholder")
    st.dataframe(
        pd.DataFrame(validation_plan),
        hide_index=True,
        use_container_width=True,
    )


def _render_download_buttons(saved_paths: dict[str, str]) -> None:
    """Render download buttons for saved EnzyPilot artifacts."""
    st.subheader("Download Outputs")

    candidate_path = Path(saved_paths["candidate_csv"])
    report_path = Path(saved_paths["markdown_report"])
    trace_path = Path(saved_paths["json_trace"])

    col1, col2, col3 = st.columns(3)
    with col1:
        st.download_button(
            "Download candidate_mutations.csv",
            data=candidate_path.read_bytes(),
            file_name="candidate_mutations.csv",
            mime="text/csv",
        )
    with col2:
        st.download_button(
            "Download design_report.md",
            data=report_path.read_text(encoding="utf-8"),
            file_name="design_report.md",
            mime="text/markdown",
        )
    with col3:
        st.download_button(
            "Download trace.json",
            data=trace_path.read_text(encoding="utf-8"),
            file_name="trace.json",
            mime="application/json",
        )


def main() -> None:
    st.set_page_config(page_title="EnzyPilot", page_icon="EP", layout="wide")

    st.title("EnzyPilot: Traceable Enzyme Redesign Planning Agent")
    st.warning(
        "This demo generates redesign hypotheses for further validation; "
        "it does not produce experimentally validated enzyme designs."
    )

    st.caption(
        "PETase demo workflow using structured metadata, local PDB analysis, "
        "and deterministic candidate-region planning."
    )

    goal_text = st.text_area("Redesign goal", DEFAULT_GOAL, height=100)
    run_demo = st.button("Run EnzyPilot Demo", type="primary")

    if not run_demo:
        st.info("Click **Run EnzyPilot Demo** to load metadata, analyze PDB 5XJH, and generate candidate regions for further validation.")
        return

    try:
        with st.spinner("Running EnzyPilot demo workflow..."):
            metadata = load_json(METADATA_PATH)
            pdb_id = metadata["pdb_id"]
            chain_id = metadata.get("chain_id", "A")
            active_site_numbers = _active_site_numbers(metadata)
            active_site_labels = _active_site_labels(metadata)

            pdb_path = DATA_DIR / f"{pdb_id.lower()}.pdb"
            resolved_pdb_path = download_pdb(pdb_id, str(pdb_path))

            parsed_goal = parse_goal(
                enzyme_name=metadata["enzyme_name"],
                goal_text=goal_text,
                constraints_text=(
                    f"Preserve catalytic activity and protect active site residues: "
                    f"{active_site_labels}."
                ),
            )
            residue_df = analyze_pdb(
                pdb_path=resolved_pdb_path,
                chain_id=chain_id,
                active_site_numbers=active_site_numbers,
            )
            parameters = {
                "objective": "thermostability",
                "protect_radius": PROTECT_RADIUS,
                "caution_radius": CAUTION_RADIUS,
                "max_candidates": MAX_CANDIDATES,
                "distance_method": "minimum CA-to-CA distance to active-site residues",
            }
            candidates_df = plan_candidate_regions(
                residue_df=residue_df,
                active_site_numbers=active_site_numbers,
                objective=parameters["objective"],
                protect_radius=PROTECT_RADIUS,
                caution_radius=CAUTION_RADIUS,
                max_candidates=MAX_CANDIDATES,
            )
            validation_plan = build_validation_plan()
            report_md = generate_markdown_report(
                parsed_goal=parsed_goal,
                metadata=metadata,
                candidates_df=candidates_df,
                validation_plan=validation_plan,
            )
            trace_dict = build_trace(
                parsed_goal=parsed_goal,
                metadata=metadata,
                candidates_df=candidates_df,
                parameters=parameters,
            )

            try:
                saved_paths = save_outputs(
                    report_md=report_md,
                    trace_dict=trace_dict,
                    candidates_df=candidates_df,
                    output_dir=str(OUTPUTS_DIR),
                )
            except Exception as exc:
                st.error(f"Saving EnzyPilot outputs failed: {exc}")
                return

        st.success("Demo workflow completed.")

        left, right = st.columns([1, 1])

        with left:
            st.subheader("Parsed Goal")
            st.json(parsed_goal)

        with right:
            st.subheader("Protected Catalytic Residues")
            st.dataframe(
                pd.DataFrame(metadata["active_site_residues"]),
                hide_index=True,
                use_container_width=True,
            )

        st.subheader("Candidate Regions for Further Validation")
        if candidates_df.empty:
            st.info("No lower-risk candidate regions were selected by the current deterministic filters.")
        else:
            st.dataframe(candidates_df, hide_index=True, use_container_width=True)

        _render_risk_explanation()
        _render_validation_plan(validation_plan)

        st.subheader("Saved Output Files")
        st.json(saved_paths)
        _render_download_buttons(saved_paths)

        st.subheader("Limitations")
        for limitation in metadata.get("limitations", []):
            st.markdown(f"- {limitation}")
        st.markdown(
            "- Candidate residues are planning hypotheses only and are not final mutation recommendations."
        )

    except Exception as exc:
        st.error(f"EnzyPilot demo failed: {exc}")


if __name__ == "__main__":
    main()
