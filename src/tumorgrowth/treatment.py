"""
treatment.py
============

Therapy terms layered on top of the Gompertz growth law.

Two treatment modalities are implemented:

1. **Chemotherapy** -- a cytotoxic term proportional to a time-varying drug
   concentration ``C(t)``. Two competing hypotheses are provided:

   * **Log-kill (Skipper-Schabel)**: a fixed *fraction* of cells is killed per
     unit drug exposure, independent of tumor size:

         dV/dt = r V ln(K/V)  -  k * C(t) * V

   * **Norton-Simon**: kill rate is proportional to the *unperturbed growth
     rate*, so slowly growing (large) tumors are killed more slowly:

         dV/dt = r V ln(K/V)  -  k * C(t) * r * V * ln(K/V)

   The pharmacokinetics ``C(t)`` are modelled as a sum of one-compartment
   bolus doses, each decaying exponentially with elimination rate ``k_elim``.

2. **Radiotherapy** -- modelled with the **linear-quadratic (LQ)** survival
   model. A fraction of dose ``d`` (Gy) delivered at scheduled times multiplies
   the surviving volume by

         SF(d) = exp( -(alpha * d + beta_lq * d^2) ).

   Between fractions the tumor regrows according to the Gompertz law
   (Norton-Simon-style repopulation is captured automatically by integrating
   the growth ODE between fractions).

All functions return volume trajectories on a user-supplied time grid and are
deliberately written to be transparent rather than maximally efficient.

Author: Alijawad Peera — Gifted Independent Study, 2025-2026.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from .models import rhs_gompertz_rk

__all__ = [
    "concentration",
    "simulate_chemo",
    "simulate_radiation",
]


# --------------------------------------------------------------------------- #
# Pharmacokinetics
# --------------------------------------------------------------------------- #

def concentration(t, dose_times, dose_amounts, k_elim):
    """
    One-compartment bolus pharmacokinetics.

    C(t) = sum_i  dose_i * exp(-k_elim * (t - t_i))  for t >= t_i

    Parameters
    ----------
    t : float or array   time(s), days
    dose_times : array   administration times (days)
    dose_amounts : array administered amounts (arbitrary concentration units)
    k_elim : float       first-order elimination rate (1/day)
    """
    t = np.atleast_1d(np.asarray(t, dtype=float))
    dose_times = np.asarray(dose_times, dtype=float)
    dose_amounts = np.asarray(dose_amounts, dtype=float)
    C = np.zeros_like(t)
    for ti, Di in zip(dose_times, dose_amounts):
        mask = t >= ti
        C[mask] += Di * np.exp(-k_elim * (t[mask] - ti))
    return C if C.size > 1 else float(C[0])


# --------------------------------------------------------------------------- #
# Chemotherapy
# --------------------------------------------------------------------------- #

def simulate_chemo(
    t_eval, V0, r, K,
    k_kill, dose_times, dose_amounts, k_elim,
    mode="log_kill",
):
    """
    Integrate Gompertz growth with a chemotherapy kill term.

    mode : {"log_kill", "norton_simon"}
    Returns (volumes, concentrations) sampled at ``t_eval``.
    """
    t_eval = np.asarray(t_eval, dtype=float)
    dose_times = np.asarray(dose_times, dtype=float)
    dose_amounts = np.asarray(dose_amounts, dtype=float)

    def rhs(t, V):
        V = np.maximum(V, 1e-12)
        growth = rhs_gompertz_rk(t, V, r, K)
        C = concentration(t, dose_times, dose_amounts, k_elim)
        if mode == "log_kill":
            kill = k_kill * C * V
        elif mode == "norton_simon":
            kill = k_kill * C * growth
        else:
            raise ValueError(f"unknown chemo mode: {mode}")
        return growth - kill

    sol = solve_ivp(
        rhs, (float(t_eval[0]), float(t_eval[-1])), [float(V0)],
        t_eval=t_eval, method="LSODA", max_step=0.25, rtol=1e-8, atol=1e-8,
    )
    if not sol.success:
        raise RuntimeError(f"chemo integration failed: {sol.message}")
    C_t = concentration(t_eval, dose_times, dose_amounts, k_elim)
    C_t = np.atleast_1d(C_t)
    return sol.y[0], C_t


# --------------------------------------------------------------------------- #
# Radiotherapy (linear-quadratic)
# --------------------------------------------------------------------------- #

def simulate_radiation(
    t_eval, V0, r, K,
    alpha, beta_lq, frac_times, frac_doses,
):
    """
    Gompertz regrowth punctuated by linear-quadratic radiation fractions.

    At each time in ``frac_times`` the current volume is multiplied by the
    surviving fraction SF(d) = exp(-(alpha d + beta_lq d^2)); between fractions
    the tumor regrows by integrating the Gompertz ODE.

    Parameters
    ----------
    alpha : float     linear LQ coefficient (1/Gy)
    beta_lq : float   quadratic LQ coefficient (1/Gy^2)
    frac_times : array times of dose fractions (days)
    frac_doses : array dose per fraction (Gy)

    Returns
    -------
    (volumes at t_eval, dict of event info)
    """
    t_eval = np.asarray(t_eval, dtype=float)
    frac_times = np.asarray(frac_times, dtype=float)
    frac_doses = np.asarray(frac_doses, dtype=float)

    # Breakpoints = fraction times inside the interval, sorted & unique.
    t0, t1 = float(t_eval[0]), float(t_eval[-1])
    breakpoints = sorted(set([t0, t1] + [t for t in frac_times if t0 < t < t1]))

    # Integrate segment-by-segment, applying kill at each fraction time.
    out_t, out_V = [], []
    V_cur = float(V0)
    surviving_fractions = []
    for i in range(len(breakpoints) - 1):
        seg_start, seg_end = breakpoints[i], breakpoints[i + 1]
        # Apply any radiation fraction scheduled at seg_start.
        for ft, fd in zip(frac_times, frac_doses):
            if np.isclose(ft, seg_start) and ft > t0 - 1e-9:
                sf = np.exp(-(alpha * fd + beta_lq * fd ** 2))
                V_cur *= sf
                surviving_fractions.append((ft, fd, sf))
        # Times to report within this segment.
        seg_mask = (t_eval >= seg_start - 1e-9) & (t_eval < seg_end - 1e-9)
        seg_times = t_eval[seg_mask]
        report = np.unique(np.concatenate([[seg_start], seg_times, [seg_end]]))
        sol = solve_ivp(
            lambda t, V: rhs_gompertz_rk(t, V, r, K),
            (seg_start, seg_end), [V_cur],
            t_eval=report, method="LSODA", max_step=0.25, rtol=1e-8, atol=1e-8,
        )
        if not sol.success:
            raise RuntimeError(f"radiation integration failed: {sol.message}")
        for tt, vv in zip(sol.t, sol.y[0]):
            out_t.append(tt)
            out_V.append(vv)
        V_cur = sol.y[0][-1]

    # Apply a fraction exactly at the final breakpoint if scheduled there.
    for ft, fd in zip(frac_times, frac_doses):
        if np.isclose(ft, t1):
            sf = np.exp(-(alpha * fd + beta_lq * fd ** 2))
            V_cur *= sf
            surviving_fractions.append((ft, fd, sf))

    # Resample onto exactly t_eval.
    out_t = np.asarray(out_t)
    out_V = np.asarray(out_V)
    order = np.argsort(out_t, kind="stable")
    out_t, out_V = out_t[order], out_V[order]
    # Remove duplicate times, keeping the *post-kill* value (last occurrence).
    uniq_t, idx = np.unique(out_t[::-1], return_index=True)
    V_on_grid = np.interp(t_eval, out_t, out_V)
    info = {"surviving_fractions": surviving_fractions,
            "biologically_effective_dose": float(
                np.sum(frac_doses * (1.0 + frac_doses * beta_lq / alpha)))}
    return V_on_grid, info
