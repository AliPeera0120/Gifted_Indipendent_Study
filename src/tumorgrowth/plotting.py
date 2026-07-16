"""
plotting.py
===========

Consistent Matplotlib styling and small helpers shared by the figure scripts.
Kept intentionally light so the analysis scripts own the figure logic.

Author: Alijawad Peera — Gifted Independent Study, 2025-2026.
"""
from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt

# A clean, publication-oriented palette (color-blind friendly, Okabe-Ito).
PALETTE = {
    "exponential": "#E69F00",
    "power_law": "#56B4E9",
    "logistic": "#009E73",
    "gompertz": "#D55E00",
    "von_bertalanffy": "#CC79A7",
    "data": "#333333",
    "treatment": "#0072B2",
    "accent": "#D55E00",
}


def set_style():
    """Apply a consistent, print-friendly rcParams style."""
    mpl.rcParams.update({
        "figure.dpi": 140,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "font.size": 11,
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.6,
        "legend.frameon": False,
        "lines.linewidth": 2.0,
        "figure.autolayout": False,
    })


def savefig(fig, path):
    """Save and close a figure, returning the path."""
    fig.savefig(path)
    plt.close(fig)
    return path
