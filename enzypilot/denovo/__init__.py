"""De novo protein-design protocol generation.

This subpackage does NOT train models, does NOT run RFdiffusion or
ProteinMPNN, and does NOT produce protein structures or sequences.

It is a reproducible *protocol generator*: given a motif PDB and a list
of motif residues, it emits the configs and command plans that an
experienced user (with the external tools installed locally) would need
to actually run the design pipeline.

If a required external tool is not found on the system, the adapter
records `available=False` and refuses to mark a step as executed.
"""

from __future__ import annotations

__all__ = [
    "DenovoConfig",
    "DenovoResult",
    "run_denovo",
    "RFdiffusionAdapter",
    "ProteinMPNNAdapter",
    "ValidationAdapter",
]

from .adapters import ProteinMPNNAdapter, RFdiffusionAdapter, ValidationAdapter
from .protocol import DenovoConfig, DenovoResult, run_denovo
