"""Environment diagnostics for local EnzyPilot installations."""

from __future__ import annotations

import importlib
import platform
import shutil
import sys
from importlib.metadata import PackageNotFoundError, version
from typing import Any

from . import __version__


DEPENDENCIES = {
    "biopython": "Bio",
    "numpy": "numpy",
    "pandas": "pandas",
    "plotly": "plotly",
    "python-dotenv": "dotenv",
    "requests": "requests",
    "streamlit": "streamlit",
}
EXECUTABLES = {
    "dssp": ("mkdssp", "dssp"),
    "rfdiffusion": ("run_inference.py", "rfdiffusion", "RFdiffusion"),
    "proteinmpnn": ("protein_mpnn_run.py", "proteinmpnn", "ProteinMPNN"),
}


def collect_diagnostics() -> dict[str, Any]:
    packages: dict[str, dict[str, Any]] = {}
    for package, module in DEPENDENCIES.items():
        try:
            package_version = version(package)
            available = True
        except PackageNotFoundError:
            package_version = None
            available = importlib.util.find_spec(module) is not None
        packages[package] = {
            "available": available,
            "version": package_version,
        }

    tools: dict[str, dict[str, Any]] = {}
    for label, candidates in EXECUTABLES.items():
        found = next(
            (
                {"executable": candidate, "path": shutil.which(candidate)}
                for candidate in candidates
                if shutil.which(candidate)
            ),
            None,
        )
        tools[label] = {
            "available": found is not None,
            "executable": found["executable"] if found else None,
            "path": found["path"] if found else None,
        }

    return {
        "enzypilot_version": __version__,
        "python": {
            "version": platform.python_version(),
            "executable": sys.executable,
            "supported": sys.version_info >= (3, 11),
        },
        "platform": platform.platform(),
        "packages": packages,
        "external_tools": tools,
    }


def render_diagnostics(data: dict[str, Any]) -> str:
    lines = [
        f"EnzyPilot doctor {data['enzypilot_version']}",
        f"Python: {data['python']['version']} ({data['python']['executable']})",
        f"Platform: {data['platform']}",
        "",
        "Python packages:",
    ]
    for name, info in data["packages"].items():
        state = "ok" if info["available"] else "missing"
        suffix = f" {info['version']}" if info["version"] else ""
        lines.append(f"  {name}: {state}{suffix}")
    lines.extend(["", "Optional external tools:"])
    for name, info in data["external_tools"].items():
        state = info["path"] if info["available"] else "not found"
        lines.append(f"  {name}: {state}")
    lines.extend(
        [
            "",
            "External tools are optional. Missing tools do not prevent dry-run mode.",
        ]
    )
    return "\n".join(lines)
