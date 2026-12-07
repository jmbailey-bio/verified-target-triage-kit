"""Verified Target-Triage Open Computational Pharmacology & 3D SASA Toolkit."""

__version__ = "2026.12.6"

from .openfda_client import fetch_openfda_json, haldane_or_ci95
from .sasa_fibonacci import compute_atom_sasa, fibonacci_sphere
from .preprint_pdf_css import ACADEMIC_PRINT_CSS, fmt_minus, nowrap_ci, nowrap_sci

__all__ = [
    "fetch_openfda_json",
    "haldane_or_ci95",
    "compute_atom_sasa",
    "fibonacci_sphere",
    "ACADEMIC_PRINT_CSS",
    "fmt_minus",
    "nowrap_ci",
    "nowrap_sci",
]
