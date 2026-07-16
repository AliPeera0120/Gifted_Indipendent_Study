"""
models.py
=========

Deterministic growth models for solid-tumor volume dynamics.

Every model is expressed two ways:

1. As an ordinary differential equation (ODE) right-hand side ``f(t, V, ...)``
   so it can be integrated numerically (and so treatment terms can be added).
2. As a closed-form solution ``V(t)`` where one exists, for fast fitting and
   plotting.

Notation (consistent with Benzekry et al., 2014, *PLoS Comput. Biol.*):

    V     tumor volume (mm^3)
    t     time (days)
    V0    volume at t = 0 (mm^3)
    K     carrying capacity / plateau volume (mm^3)
    a     a growth-rate-like parameter (units depend on the model)
    beta  Gompertz decay-of-proliferation rate (1/day)
    gamma allometric / geometric exponent (dimensionless)

The Gompertz model is the centrepiece of this project, so it is given the most
attention: we implement BOTH the classical "carrying-capacity" form used in the
cancer-biology literature (Laird 1964; Norton 1988),

    dV/dt = r * V * ln(K / V),

and the equivalent time-decaying-rate form used by Benzekry et al. (2014),

    dV/dt = a * exp(-beta * t) * V.

These are the *same* curve. The mapping (derived in the accompanying paper) is

    r    = beta
    a    = beta * ln(K / V0)          (a is the *initial* specific growth rate)
    K    = V0 * exp(a / beta).

Author: Alijawad Peera — Gifted Independent Study, 2025-2026.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

__all__ = [
    "exponential", "logistic", "gompertz", "gompertz_rk",
    "von_bertalanffy", "power_law", "generalized_logistic",
    "rhs_exponential", "rhs_logistic", "rhs_gompertz_rk",
    "rhs_von_bertalanffy", "rhs_power_law",
    "gompertz_ab_to_rk", "gompertz_rk_to_ab",
    "integrate", "MODELS",
]

# --------------------------------------------------------------------------- #
# Closed-form solutions  V(t)
# --------------------------------------------------------------------------- #

def exponential(t, V0, a):
    """Exponential (Malthusian) growth: dV/dt = a V  ->  V = V0 e^{a t}."""
    t = np.asarray(t, dtype=float)
    return V0 * np.exp(a * t)


def logistic(t, V0, a, K):
    """Logistic (Verhulst) growth: dV/dt = a V (1 - V/K)."""
    t = np.asarray(t, dtype=float)
    return K / (1.0 + (K / V0 - 1.0) * np.exp(-a * t))


def gompertz(t, V0, a, beta):
    """
    Gompertz growth, Benzekry (a, beta) parameterisation.

        dV/dt = a e^{-beta t} V
        V(t)  = V0 * exp[ (a/beta) (1 - e^{-beta t}) ]

    ``a`` is the specific growth rate at t = 0; ``beta`` is the exponential
    rate at which that specific growth rate decays.
    """
    t = np.asarray(t, dtype=float)
    return V0 * np.exp((a / beta) * (1.0 - np.exp(-beta * t)))


def gompertz_rk(t, V0, r, K):
    """
    Gompertz growth, classical carrying-capacity (r, K) parameterisation.

        dV/dt = r V ln(K / V)
        V(t)  = K * exp[ ln(V0/K) * e^{-r t} ]

    Equivalent to :func:`gompertz` with r = beta and a = r ln(K/V0).
    """
    t = np.asarray(t, dtype=float)
    return K * np.exp(np.log(V0 / K) * np.exp(-r * t))


def von_bertalanffy(t, V0, a, b, gamma):
    """
    Von Bertalanffy / bi-phasic growth: dV/dt = a V^gamma - b V.

    Closed form (gamma != 1):
        V(t) = [ a/b + (V0^{1-gamma} - a/b) e^{-b(1-gamma) t} ]^{1/(1-gamma)}

    The steady state is K = (a/b)^{1/(1-gamma)}.
    """
    t = np.asarray(t, dtype=float)
    p = 1.0 - gamma
    ab = a / b
    inside = ab + (V0 ** p - ab) * np.exp(-b * p * t)
    inside = np.clip(inside, 1e-12, None)
    return inside ** (1.0 / p)


def power_law(t, V0, a, gamma):
    """
    Power-law growth: dV/dt = a V^gamma  (von Bertalanffy with b = 0).

    Closed form:
        gamma != 1 : V(t) = [ V0^{1-gamma} + a(1-gamma) t ]^{1/(1-gamma)}
        gamma == 1 : exponential.

    gamma = 2/3 corresponds to surface-limited proliferation (radius grows
    linearly in time).
    """
    t = np.asarray(t, dtype=float)
    if np.isclose(gamma, 1.0):
        return exponential(t, V0, a)
    p = 1.0 - gamma
    inside = np.clip(V0 ** p + a * p * t, 1e-12, None)
    return inside ** (1.0 / p)


def generalized_logistic(t, V0, a, K, nu):
    """
    Generalized logistic (Richards) growth: dV/dt = a V (1 - (V/K)^nu).

    Recovers the logistic for nu = 1 and the Gompertz limit as nu -> 0.
    """
    t = np.asarray(t, dtype=float)
    num = V0 * K
    denom = (V0 ** nu + (K ** nu - V0 ** nu) * np.exp(-a * nu * t)) ** (1.0 / nu)
    return num / denom


# --------------------------------------------------------------------------- #
# ODE right-hand sides  f(t, V, params)   (for numerical integration)
# --------------------------------------------------------------------------- #

def rhs_exponential(t, V, a):
    return a * V


def rhs_logistic(t, V, a, K):
    return a * V * (1.0 - V / K)


def rhs_gompertz_rk(t, V, r, K):
    """Carrying-capacity Gompertz RHS. Guarded against V <= 0."""
    V = np.maximum(V, 1e-12)
    return r * V * np.log(K / V)


def rhs_gompertz_ab(t, V, a, beta):
    """Time-decaying-rate Gompertz RHS (Benzekry form)."""
    return a * np.exp(-beta * t) * V


def rhs_von_bertalanffy(t, V, a, b, gamma):
    V = np.maximum(V, 1e-12)
    return a * V ** gamma - b * V


def rhs_power_law(t, V, a, gamma):
    V = np.maximum(V, 1e-12)
    return a * V ** gamma


# --------------------------------------------------------------------------- #
# Parameter conversions for the Gompertz model
# --------------------------------------------------------------------------- #

def gompertz_ab_to_rk(a, beta, V0):
    """Convert Benzekry (a, beta) Gompertz params to classical (r, K)."""
    r = beta
    K = V0 * np.exp(a / beta)
    return r, K


def gompertz_rk_to_ab(r, K, V0):
    """Convert classical (r, K) Gompertz params to Benzekry (a, beta)."""
    beta = r
    a = r * np.log(K / V0)
    return a, beta


# --------------------------------------------------------------------------- #
# Generic numerical integrator (used when treatment terms are present)
# --------------------------------------------------------------------------- #

def integrate(rhs, V0, t_eval, args=(), method="LSODA", max_step=0.5):
    """
    Integrate an arbitrary tumor-growth ODE.

    Parameters
    ----------
    rhs : callable  f(t, V, *args) -> dV/dt
    V0 : float      initial volume
    t_eval : array  times at which to report the solution
    args : tuple    extra parameters passed to ``rhs``
    method : str    scipy solver ("LSODA" handles stiffness well)

    Returns
    -------
    ndarray of volumes at ``t_eval``.
    """
    t_eval = np.asarray(t_eval, dtype=float)
    sol = solve_ivp(
        rhs, (float(t_eval[0]), float(t_eval[-1])), [float(V0)],
        t_eval=t_eval, args=args, method=method, max_step=max_step,
        rtol=1e-8, atol=1e-8,
    )
    if not sol.success:
        raise RuntimeError(f"ODE integration failed: {sol.message}")
    return sol.y[0]


# --------------------------------------------------------------------------- #
# Registry: name -> metadata, used by fitting / plotting / analysis code
# --------------------------------------------------------------------------- #

MODELS = {
    "exponential": {
        "func": exponential,
        "params": ["V0", "a"],
        "n_params": 2,
        "label": "Exponential",
        "latex": r"$\dot V = aV$",
    },
    "power_law": {
        "func": power_law,
        "params": ["V0", "a", "gamma"],
        "n_params": 3,
        "label": "Power law",
        "latex": r"$\dot V = aV^{\gamma}$",
    },
    "logistic": {
        "func": logistic,
        "params": ["V0", "a", "K"],
        "n_params": 3,
        "label": "Logistic",
        "latex": r"$\dot V = aV(1-V/K)$",
    },
    "gompertz": {
        "func": gompertz,
        "params": ["V0", "a", "beta"],
        "n_params": 3,
        "label": "Gompertz",
        "latex": r"$\dot V = a\,e^{-\beta t}V$",
    },
    "von_bertalanffy": {
        "func": von_bertalanffy,
        "params": ["V0", "a", "b", "gamma"],
        "n_params": 4,
        "label": "Von Bertalanffy",
        "latex": r"$\dot V = aV^{\gamma}-bV$",
    },
}
