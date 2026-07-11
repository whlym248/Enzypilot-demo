"""Command-line interface for EnzyPilot."""

from __future__ import annotations

import argparse
import json
import sys
from typing import Sequence

from . import __version__
from .benchmark import BenchmarkConfig, run_benchmark
from .denovo import DenovoConfig, run_denovo
from .doctor import collect_diagnostics, render_diagnostics
from .pipeline import RunConfig, run_pipeline


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="enzypilot",
        description=(
            "Deterministic enzyme mutation planning and de novo protocol "
            "generation. Outputs are unvalidated planning hypotheses."
        ),
    )
    parser.add_argument("--version", action="version", version=f"enzypilot {__version__}")
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Show full tracebacks for unexpected errors.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    _add_run_parser(subparsers)
    _add_run_denovo_parser(subparsers)
    _add_doctor_parser(subparsers)
    _add_benchmark_parser(subparsers)
    return parser


def _add_run_parser(subparsers: argparse._SubParsersAction) -> None:
    run = subparsers.add_parser("run", help="Run mutation-position planning.")
    run.add_argument(
        "--pdb",
        required=True,
        help="Local PDB path or 4-character PDB ID.",
    )
    run.add_argument(
        "--active-site",
        required=True,
        help=(
            "Residues such as SER160,S160,160. Use SER160^A for insertion "
            "code A."
        ),
    )
    run.add_argument(
        "--objective",
        default="general",
        choices=["thermostability", "activity_preservation", "solubility", "general"],
    )
    run.add_argument("--chain", default="A")
    run.add_argument("--enzyme-name", default="user enzyme")
    run.add_argument("--goal-text", default="")
    run.add_argument("--protect-radius", type=float, default=None)
    run.add_argument("--caution-radius", type=float, default=None)
    run.add_argument("--max-candidates", type=int, default=12)
    run.add_argument("--out-dir", default=None)
    run.add_argument("--data-dir", default="data")
    run.add_argument(
        "--scoring-version",
        choices=["baseline", "structure_v2"],
        default="structure_v2",
    )
    run.add_argument(
        "--dssp",
        choices=["auto", "off", "required"],
        default="auto",
    )
    run.add_argument(
        "--structure-kind",
        choices=["auto", "experimental", "predicted"],
        default="auto",
        help=(
            "Interpret structure metadata automatically, as experimental "
            "B-factors, or as predicted-structure confidence."
        ),
    )
    run.add_argument(
        "--allow-interface-candidates",
        action="store_true",
        help="Do not exclude residues within 5 Angstrom of another chain.",
    )


def _add_run_denovo_parser(subparsers: argparse._SubParsersAction) -> None:
    rd = subparsers.add_parser(
        "run-denovo",
        help="Generate dry-run RFdiffusion and ProteinMPNN protocol files.",
    )
    rd.add_argument("--motif-pdb", required=True)
    rd.add_argument(
        "--motif-residues",
        required=True,
        help="Motif residues such as SER160,ASP206,HIS237.",
    )
    rd.add_argument(
        "--objective",
        default="enzyme_scaffold",
        choices=["enzyme_scaffold", "binder_scaffold", "stable_scaffold", "general"],
    )
    rd.add_argument("--chain", default="A")
    rd.add_argument("--enzyme-name", default="user motif")
    rd.add_argument("--scaffold-length", default="120-180")
    rd.add_argument("--num-designs", type=int, default=8)
    rd.add_argument("--num-seq-per-backbone", type=int, default=4)
    rd.add_argument("--flank-residues", type=int, default=20)
    rd.add_argument("--temperature", type=float, default=0.1)
    rd.add_argument(
        "--dry-run",
        action="store_true",
        default=True,
        help="No external tool is invoked (always true in this release).",
    )
    rd.add_argument("--out-dir", default=None)


def _add_doctor_parser(subparsers: argparse._SubParsersAction) -> None:
    doctor = subparsers.add_parser(
        "doctor",
        help="Inspect dependencies and optional external tools.",
    )
    doctor.add_argument("--json", action="store_true")


def _add_benchmark_parser(subparsers: argparse._SubParsersAction) -> None:
    benchmark = subparsers.add_parser(
        "benchmark",
        help="Compare baseline and structure_v2 on the literature panel.",
    )
    benchmark.add_argument("--manifest", default=None)
    benchmark.add_argument("--out-dir", default="outputs/benchmark")
    benchmark.add_argument("--data-dir", default="data/benchmark")
    benchmark.add_argument(
        "--dssp",
        choices=["auto", "off", "required"],
        default="auto",
    )


def _configure_console() -> None:
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(errors="replace")
            except (AttributeError, ValueError):
                pass


def _run_command(args: argparse.Namespace) -> int:
    if args.command == "doctor":
        diagnostics = collect_diagnostics()
        print(
            json.dumps(diagnostics, indent=2)
            if args.json
            else render_diagnostics(diagnostics)
        )
        return 0

    if args.command == "run":
        result = run_pipeline(
            RunConfig(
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
                scoring_version=args.scoring_version,
                dssp=args.dssp,
                allow_interface_candidates=args.allow_interface_candidates,
                structure_kind=args.structure_kind,
            )
        )
        print(f"EnzyPilot run complete. Output directory: {result.out_dir}")
        for label, path in result.paths.items():
            print(f"  {label}: {path}")
        print(
            f"  candidates: {result.summary['n_candidates']} of "
            f"{result.summary['n_residues_analysed']} residues analysed"
        )
        return 0

    if args.command == "run-denovo":
        result = run_denovo(
            DenovoConfig(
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
                dry_run=True,
                out_dir=args.out_dir,
            )
        )
        print(f"EnzyPilot-DeNovo dry-run complete. Output directory: {result.out_dir}")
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

    if args.command == "benchmark":
        kwargs = {
            "out_dir": args.out_dir,
            "data_dir": args.data_dir,
            "dssp": args.dssp,
        }
        if args.manifest:
            kwargs["manifest"] = args.manifest
        result = run_benchmark(BenchmarkConfig(**kwargs))
        print(f"Benchmark complete. Output directory: {result.out_dir}")
        for label, path in result.paths.items():
            print(f"  {label}: {path}")
        print(
            "  PET-hydrolase macro recall@20: "
            f"{result.summary['pet_macro_recall_at_20']}"
        )
        if result.summary["failed_runs"]:
            print(
                f"error: {result.summary['failed_runs']} benchmark run(s) failed; "
                "inspect benchmark_results.csv for details.",
                file=sys.stderr,
            )
            return 1
        return 0

    return 2


def main(argv: Sequence[str] | None = None) -> int:
    _configure_console()
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        return _run_command(args)
    except Exception as exc:
        if args.debug:
            raise
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
