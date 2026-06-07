"""EnzyPilot command-line interface.

Usage:
    python -m enzypilot run --pdb 5XJH --active-site SER160,ASP206,HIS237 \
        --objective thermostability

    python -m enzypilot run-denovo --motif-pdb data/5xjh.pdb \
        --motif-residues SER160,ASP206,HIS237 --objective enzyme_scaffold --dry-run
"""

from __future__ import annotations

import argparse
import sys
from typing import Sequence

from . import __version__
from .denovo import DenovoConfig, run_denovo
from .pipeline import RunConfig, run_pipeline


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="enzypilot",
        description=(
            "EnzyPilot — deterministic enzyme mutation planning and de novo "
            "protocol generation. Outputs are heuristic plans only; not "
            "validated designs."
        ),
    )
    parser.add_argument("--version", action="version", version=f"enzypilot {__version__}")

    subparsers = parser.add_subparsers(dest="command", required=True)

    _add_run_parser(subparsers)
    _add_run_denovo_parser(subparsers)

    return parser


def _add_run_parser(subparsers: argparse._SubParsersAction) -> None:
    run = subparsers.add_parser("run", help="Run a single mutation-planning analysis.")
    run.add_argument(
        "--pdb",
        required=True,
        help="Path to a local .pdb file OR a 4-character PDB ID (auto-downloaded).",
    )
    run.add_argument(
        "--active-site",
        required=True,
        help=(
            "Active-site residues, comma- or whitespace-separated. "
            "Each token may be three-letter (SER160), one-letter (S160), "
            "or number-only (160)."
        ),
    )
    run.add_argument(
        "--objective",
        default="general",
        choices=["thermostability", "activity_preservation", "solubility", "general"],
        help="Planning objective profile (controls scoring weights).",
    )
    run.add_argument("--chain", default="A", help="PDB chain ID to analyse (default: A).")
    run.add_argument(
        "--enzyme-name",
        default="user enzyme",
        help="Free-text enzyme name for the report (default: 'user enzyme').",
    )
    run.add_argument(
        "--goal-text",
        default="",
        help="Optional natural-language goal text for the report.",
    )
    run.add_argument(
        "--protect-radius",
        type=float,
        default=None,
        help="CA-distance (Å) below which residues are flagged high risk. Overrides the objective default.",
    )
    run.add_argument(
        "--caution-radius",
        type=float,
        default=None,
        help="CA-distance (Å) below which residues are flagged medium risk. Overrides the objective default.",
    )
    run.add_argument(
        "--max-candidates",
        type=int,
        default=12,
        help="Maximum number of candidate residues returned (default: 12).",
    )
    run.add_argument(
        "--out-dir",
        default=None,
        help="Output directory for run artefacts (default: outputs/run_<timestamp>).",
    )
    run.add_argument(
        "--data-dir",
        default="data",
        help="Directory used to cache downloaded PDB files (default: data).",
    )


def _add_run_denovo_parser(subparsers: argparse._SubParsersAction) -> None:
    rd = subparsers.add_parser(
        "run-denovo",
        help=(
            "Generate a dry-run de novo protocol (RFdiffusion + ProteinMPNN-style "
            "configs and command plans). No external tool is invoked."
        ),
    )
    rd.add_argument(
        "--motif-pdb",
        required=True,
        help="Path to a local .pdb file holding the motif (active-site geometry).",
    )
    rd.add_argument(
        "--motif-residues",
        required=True,
        help="Motif residues, e.g. 'SER160,ASP206,HIS237'.",
    )
    rd.add_argument(
        "--objective",
        default="enzyme_scaffold",
        choices=["enzyme_scaffold", "binder_scaffold", "stable_scaffold", "general"],
        help="De novo design objective (informational; mapped per tool).",
    )
    rd.add_argument("--chain", default="A", help="Chain ID of the motif (default: A).")
    rd.add_argument(
        "--enzyme-name",
        default="user motif",
        help="Free-text enzyme/motif name for the report (default: 'user motif').",
    )
    rd.add_argument(
        "--scaffold-length",
        default="120-180",
        help="Scaffold length or range (e.g. '120-180' or '150').",
    )
    rd.add_argument(
        "--num-designs",
        type=int,
        default=8,
        help="Backbone designs requested per run (default: 8).",
    )
    rd.add_argument(
        "--num-seq-per-backbone",
        type=int,
        default=4,
        help="Sequences per backbone for ProteinMPNN-style step (default: 4).",
    )
    rd.add_argument(
        "--flank-residues",
        type=int,
        default=20,
        help="Flank length per motif residue in the contig (default: 20).",
    )
    rd.add_argument(
        "--temperature",
        type=float,
        default=0.1,
        help="Sampling temperature for the ProteinMPNN-style step (default: 0.1).",
    )
    rd.add_argument(
        "--dry-run",
        action="store_true",
        default=True,
        help="Dry-run mode (default; no external tool is invoked).",
    )
    rd.add_argument(
        "--out-dir",
        default=None,
        help="Output directory (default: outputs/denovo_<timestamp>).",
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "run":
        config = RunConfig(
            pdb=args.pdb,
            active_site=args.active_site,
            objective=args.objective,
            chain=args.chain,
            enzyme_name=args.enzyme_name,
            goal_text=args.goal_text,
            protect_radius=args.protect_radius,
            caution_radius=args.caution_radius,
            max_candidates=args.max_candidates,
            out_dir=args.out_dir,
            data_dir=args.data_dir,
        )
        result = run_pipeline(config)
        print(f"EnzyPilot run complete. Output directory: {result.out_dir}")
        for label, path in result.paths.items():
            print(f"  {label}: {path}")
        print(
            f"  candidates: {result.summary['n_candidates']} of "
            f"{result.summary['n_residues_analysed']} residues analysed"
        )
        return 0

    if args.command == "run-denovo":
        config = DenovoConfig(
            motif_pdb=args.motif_pdb,
            motif_residues=args.motif_residues,
            objective=args.objective,
            chain=args.chain,
            enzyme_name=args.enzyme_name,
            scaffold_length=args.scaffold_length,
            num_designs=args.num_designs,
            num_seq_per_backbone=args.num_seq_per_backbone,
            flank_residues=args.flank_residues,
            temperature=args.temperature,
            dry_run=bool(args.dry_run),
            out_dir=args.out_dir,
        )
        result = run_denovo(config)
        print(
            f"EnzyPilot-DeNovo dry-run complete. Output directory: {result.out_dir}"
        )
        for label, path in result.paths.items():
            print(f"  {label}: {path}")
        print(
            f"  rfdiffusion: available={result.summary['rfdiffusion_available']}, "
            f"executed={result.rfdiffusion['executed']}"
        )
        print(
            f"  proteinmpnn: available={result.summary['proteinmpnn_available']}, "
            f"executed={result.proteinmpnn['executed']}"
        )
        return 0

    parser.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
