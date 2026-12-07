"""Verified Target-Triage Open Computational Pharmacology & 3D SASA/Docking Toolkit."""

__version__ = "2026.12.7"

from .openfda_client import fetch_openfda_json, haldane_or_ci95
from .sasa_fibonacci import compute_atom_sasa, fibonacci_sphere
from .preprint_pdf_css import ACADEMIC_PRINT_CSS, fmt_minus, nowrap_ci, nowrap_sci
from .docking_3d import compute_heavy_atom_rmsd, generate_3d_conformers_rdkit, parse_pdb_atoms, run_autodock_vina, score_complex_vina_empirical

__all__ = [
    "fetch_openfda_json",
    "haldane_or_ci95",
    "compute_atom_sasa",
    "fibonacci_sphere",
    "ACADEMIC_PRINT_CSS",
    "fmt_minus",
    "nowrap_ci",
    "nowrap_sci",
    "parse_pdb_atoms",
    "compute_heavy_atom_rmsd",
    "score_complex_vina_empirical",
    "generate_3d_conformers_rdkit",
    "run_autodock_vina",
]
