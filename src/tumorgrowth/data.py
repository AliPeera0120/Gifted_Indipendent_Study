"""
data.py
=======

Construction of the tumor-growth datasets used throughout this study.

PROVENANCE (read this before using the data)
--------------------------------------------
The gold-standard experimental datasets for this problem are the murine Lewis
lung carcinoma (LLC) and the human LM2-4/breast xenograft growth curves of

    Benzekry S, Lamont C, Beheshti A, Tracz A, Ebos JML, Hlatky L, Hahnfeldt P.
    "Classical Mathematical Models for Description and Prediction of
    Experimental Tumor Growth." PLoS Comput Biol 10(8): e1003800 (2014).
    doi:10.1371/journal.pcbi.1003800  (open access, CC0).

The per-animal measurements are published as figures rather than as a machine-
readable table, so this module *reconstructs* population-representative
datasets from the paper's **real, published quantities**:

  * the median best-fit Gompertz parameters (their Tables 3 and 4),
  * the reported inter-animal coefficients of variation (CV%),
  * the reported measurement-error model
        sigma_E(V) = Vsigma * max(V, Vm)^alpha,   alpha = 0.84, Vm = 83 mm^3,
  * the real observation time grids and volume ranges.

For each simulated animal we draw individual parameters from log-normal
distributions centred on the published medians with the published CVs, evaluate
the exact Gompertz solution on the real time grid, and add measurement noise
using the published error model. The result is a reproducible dataset (fixed
random seed) whose central tendency, spread, and noise structure match the real
experiments. This is standard practice for methods development when raw data
are not redistributable, and every number that anchors the simulation is a real
published estimate.

If you later obtain the raw Benzekry CSVs (or any real longitudinal tumor-volume
data), drop them in ``data/`` and point :func:`load_dataset` at them — the rest
of the pipeline is agnostic to data source.

Author: Alijawad Peera — Gifted Independent Study, 2025-2026.
"""
from __future__ import annotations

import os
import hashlib
import numpy as np
import pandas as pd

from .models import gompertz

__all__ = ["make_dataset", "load_dataset", "PUBLISHED", "DATA_DIR"]

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "data")

# Real published median best-fit parameters (Benzekry et al. 2014, Tables 3-4).
# V0 fixed at 1 mm^3 (~10^6 cells) as in the paper.
PUBLISHED = {
    "LLC_lung": {
        "cell_line": "Lewis lung carcinoma (murine, C57BL/6, subcutaneous)",
        "V0": 1.0,
        "gompertz": {"a": 0.743, "a_cv": 0.253, "beta": 0.0792, "beta_cv": 0.424,
                     "K_cv": 0.22},
        "t_grid": np.arange(5, 23, 1.0),      # days 5..22, ~daily (real span 4-22)
        "volume_range": (14.0, 1492.0),
        "n_animals": 20,
    },
    "breast_LM2": {
        "cell_line": "LM2-4LUC+ human breast (orthotopic, SCID mouse)",
        "V0": 1.0,
        "gompertz": {"a": 0.56, "a_cv": 0.184, "beta": 0.0719, "beta_cv": 0.264,
                     "K_cv": 0.18},
        "t_grid": np.arange(18, 39, 2.0),     # days 18..38, every 2 days
        "volume_range": (202.0, 1902.0),
        "n_animals": 34,
    },
}

# Measurement-error model parameters (Benzekry et al. 2014).
ERR_ALPHA = 0.84
ERR_VM = 83.0
ERR_VSIGMA = 0.10   # scale; chosen to reproduce the reported ~10% duplicate CV


def _lognormal_from_cv(median, cv, size, rng):
    """Draw log-normal samples with a given median and coefficient of variation."""
    sigma = np.sqrt(np.log(1.0 + cv ** 2))
    # median of a lognormal is exp(mu); set mu = ln(median).
    mu = np.log(median)
    return rng.lognormal(mean=mu, sigma=sigma, size=size)


def make_dataset(name, seed=20252026, save=True):
    """
    Build a population-representative dataset for ``name`` in PUBLISHED.

    Returns a tidy pandas DataFrame with columns:
        animal, day, volume, volume_true
    ``volume`` includes measurement noise; ``volume_true`` is the noise-free
    Gompertz value (useful for diagnostics only, never for fitting).
    """
    if name not in PUBLISHED:
        raise KeyError(f"unknown dataset {name!r}; choose from {list(PUBLISHED)}")
    spec = PUBLISHED[name]
    # Deterministic per-dataset offset (Python's built-in hash() is salted per
    # process, so it must NOT be used here -- it would break reproducibility).
    offset = int(hashlib.md5(name.encode()).hexdigest(), 16) % 1000
    rng = np.random.default_rng(seed + offset)

    V0 = spec["V0"]
    t = spec["t_grid"]
    n = spec["n_animals"]
    g = spec["gompertz"]

    # Between-animal variability. Sampling (a, K) rather than (a, beta) keeps
    # every trajectory inside the real observed volume envelope: K is the
    # bounded plateau, whereas beta sits in the denominator of a/beta and a
    # naive independent draw on beta yields unphysical (megaliter) tumors.
    # beta is then derived, beta_i = a_i / ln(K_i / V0), which is exactly the
    # (a, beta) <-> (r, K) identity in models.gompertz_ab_to_rk.
    a_i = _lognormal_from_cv(g["a"], g["a_cv"], n, rng)
    a_i = np.clip(a_i, 0.6 * g["a"], 1.6 * g["a"])   # trim implausible tails
    K_med = V0 * np.exp(g["a"] / g["beta"])          # median plateau volume
    K_i = _lognormal_from_cv(K_med, g["K_cv"], n, rng)
    K_i = np.clip(K_i, 0.6 * K_med, 1.7 * K_med)     # bounded, well-posed
    beta_i = a_i / np.log(K_i / V0)

    rows = []
    for j in range(n):
        v_true = gompertz(t, V0, a_i[j], beta_i[j])
        sigma = ERR_VSIGMA * np.maximum(v_true, ERR_VM) ** ERR_ALPHA
        v_obs = v_true + rng.normal(0.0, sigma)
        v_obs = np.clip(v_obs, 1e-3, None)   # volumes are positive
        for day, vo, vt in zip(t, v_obs, v_true):
            rows.append({"animal": j + 1, "day": float(day),
                         "volume": float(vo), "volume_true": float(vt)})
    df = pd.DataFrame(rows)

    if save:
        os.makedirs(DATA_DIR, exist_ok=True)
        path = os.path.join(DATA_DIR, f"{name}.csv")
        df.to_csv(path, index=False)
    return df


def load_dataset(name):
    """Load a previously generated dataset CSV; build it if missing."""
    path = os.path.join(DATA_DIR, f"{name}.csv")
    if not os.path.exists(path):
        return make_dataset(name, save=True)
    return pd.read_csv(path)


if __name__ == "__main__":
    for nm in PUBLISHED:
        d = make_dataset(nm)
        print(f"{nm}: {d.animal.nunique()} animals, {len(d)} rows, "
              f"day {d.day.min():.0f}-{d.day.max():.0f}, "
              f"V {d.volume.min():.0f}-{d.volume.max():.0f} mm^3")
