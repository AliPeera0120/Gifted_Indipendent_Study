"""
sensitivity.py
==============

Parameter-sensitivity tools for the Gompertz tumor-growth model.

Three complementary analyses:

1. **Local (normalised) sensitivity coefficients.** For output V(t) and
   parameter p,

        S_p(t) = (p / V(t)) * dV/dp  ≈  d ln V / d ln p,

   the fractional change in volume per fractional change in the parameter.
   Computed by central finite differences.

2. **One-at-a-time (OAT) sweeps.** Vary a single parameter across a range while
   holding the others at baseline; record a summary output (final volume,
   carrying capacity, time to a threshold volume).

3. **Global variance-based sensitivity (Sobol-style).** Using Saltelli
   sampling and the Jansen/Sobol estimators, decompose the variance of a scalar
   output into first-order (S1) and total-order (ST) indices across all
   parameters simultaneously. Implemented from scratch with NumPy (no external
   sensitivity package required).

Author: Alijawad Peera — Gifted Independent Study, 2025-2026.
"""
from __future__ import annotations

import numpy as np

from .models import gompertz, gompertz_ab_to_rk

__all__ = [
    "local_sensitivity",
    "oat_sweep",
    "sobol_indices",
    "time_to_volume",
]


# --------------------------------------------------------------------------- #
# Scalar outputs of interest
# --------------------------------------------------------------------------- #

def time_to_volume(V0, a, beta, V_target, t_max=400.0):
    """
    Days for a Gompertz tumor to reach ``V_target`` (mm^3).

    Because the Gompertz curve saturates at K = V0 exp(a/beta), the target may
    be unreachable; returns np.inf in that case.
    """
    _, K = gompertz_ab_to_rk(a, beta, V0)
    if V_target >= K:
        return np.inf
    # Invert V(t) = V0 exp[(a/beta)(1 - e^{-beta t})].
    lhs = np.log(V_target / V0) * (beta / a)   # = 1 - e^{-beta t}
    if lhs >= 1.0:
        return np.inf
    return -np.log(1.0 - lhs) / beta


# --------------------------------------------------------------------------- #
# 1. Local normalised sensitivities
# --------------------------------------------------------------------------- #

def local_sensitivity(t, base_params, rel_step=1e-3):
    """
    Normalised local sensitivity S_p(t) = d ln V / d ln p for the Gompertz model.

    base_params : dict with keys V0, a, beta
    Returns dict {param_name: array over t}.
    """
    t = np.asarray(t, float)
    keys = ["V0", "a", "beta"]
    p0 = {k: float(base_params[k]) for k in keys}
    V_base = gompertz(t, p0["V0"], p0["a"], p0["beta"])
    out = {}
    for k in keys:
        h = p0[k] * rel_step
        up = dict(p0); up[k] += h
        dn = dict(p0); dn[k] -= h
        Vup = gompertz(t, up["V0"], up["a"], up["beta"])
        Vdn = gompertz(t, dn["V0"], dn["a"], dn["beta"])
        dVdp = (Vup - Vdn) / (2 * h)
        with np.errstate(divide="ignore", invalid="ignore"):
            out[k] = (p0[k] / V_base) * dVdp
    return out


# --------------------------------------------------------------------------- #
# 2. One-at-a-time sweeps
# --------------------------------------------------------------------------- #

def oat_sweep(param, values, base_params, t_grid,
              summary="final_volume", V_target=500.0):
    """
    Vary one Gompertz parameter over ``values`` and record a scalar summary.

    summary : {"final_volume", "carrying_capacity", "time_to_target"}
    Returns (values, summary_array).
    """
    base = {k: float(base_params[k]) for k in ("V0", "a", "beta")}
    t_grid = np.asarray(t_grid, float)
    res = []
    for v in values:
        p = dict(base); p[param] = float(v)
        if summary == "final_volume":
            res.append(gompertz(t_grid[-1], p["V0"], p["a"], p["beta"]))
        elif summary == "carrying_capacity":
            _, K = gompertz_ab_to_rk(p["a"], p["beta"], p["V0"])
            res.append(K)
        elif summary == "time_to_target":
            res.append(time_to_volume(p["V0"], p["a"], p["beta"], V_target))
        else:
            raise ValueError(summary)
    return np.asarray(values, float), np.asarray(res, float)


# --------------------------------------------------------------------------- #
# 3. Global variance-based (Sobol) sensitivity
# --------------------------------------------------------------------------- #

def _saltelli_sample(bounds, n_base, rng):
    """
    Generate Saltelli sample matrices A, B, and AB_i for d parameters.

    Returns A (n_base x d), B (n_base x d), list of AB_i (n_base x d).
    """
    d = len(bounds)
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])

    def scale(u):
        return lo + u * (hi - lo)

    A = scale(rng.random((n_base, d)))
    B = scale(rng.random((n_base, d)))
    AB = []
    for i in range(d):
        ABi = A.copy()
        ABi[:, i] = B[:, i]
        AB.append(ABi)
    return A, B, AB


def sobol_indices(param_names, bounds, output_fn, n_base=4096, seed=0):
    """
    First-order (S1) and total-order (ST) Sobol indices for a scalar output.

    Parameters
    ----------
    param_names : list[str]
    bounds : list[(lo, hi)]  uniform ranges for each parameter
    output_fn : callable     maps a 1-D parameter vector -> scalar output
    n_base : int             base sample size (total model runs = n_base*(d+2))

    Uses the Jansen (1999) estimator for ST and the Saltelli (2010) estimator
    for S1.
    """
    rng = np.random.default_rng(seed)
    d = len(param_names)
    A, B, AB = _saltelli_sample(bounds, n_base, rng)

    def evaluate(M):
        return np.array([output_fn(row) for row in M])

    yA = evaluate(A)
    yB = evaluate(B)
    yABi = [evaluate(M) for M in AB]

    varY = np.var(np.concatenate([yA, yB]), ddof=1)
    S1, ST = {}, {}
    for i, name in enumerate(param_names):
        yAB = yABi[i]
        # First-order (Saltelli 2010).
        s1 = np.mean(yB * (yAB - yA)) / varY
        # Total-order (Jansen 1999).
        st = 0.5 * np.mean((yA - yAB) ** 2) / varY
        S1[name] = float(s1)
        ST[name] = float(st)
    return {"S1": S1, "ST": ST, "var": float(varY), "n_runs": n_base * (d + 2)}
