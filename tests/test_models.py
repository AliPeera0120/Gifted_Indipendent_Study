"""
Unit tests for the tumorgrowth package.

Run:  pytest -q            (from the repo root)
   or: python -m pytest tests/
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "src"))

from tumorgrowth import models as M           # noqa: E402
from tumorgrowth import treatment as T        # noqa: E402
from tumorgrowth.sensitivity import (time_to_volume, sobol_indices)  # noqa: E402
from tumorgrowth.fitting import fit_model, information_criteria      # noqa: E402


# --------------------------------------------------------------------------- #
# Closed-form vs. numerical integration must agree.
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("a,beta", [(0.7, 0.08), (0.55, 0.12), (1.0, 0.05)])
def test_gompertz_closedform_matches_ode(a, beta):
    t = np.linspace(0, 40, 50)
    V0 = 1.0
    r, K = M.gompertz_ab_to_rk(a, beta, V0)
    closed = M.gompertz(t, V0, a, beta)
    numeric = M.integrate(M.rhs_gompertz_rk, V0, t, args=(r, K))
    assert np.allclose(closed, numeric, rtol=1e-4)


def test_gompertz_two_parameterisations_agree():
    t = np.linspace(0, 60, 100)
    V0, a, beta = 1.0, 0.7, 0.08
    r, K = M.gompertz_ab_to_rk(a, beta, V0)
    assert np.allclose(M.gompertz(t, V0, a, beta),
                       M.gompertz_rk(t, V0, r, K), rtol=1e-9)


def test_gompertz_reaches_carrying_capacity():
    V0, a, beta = 1.0, 0.7, 0.08
    _, K = M.gompertz_ab_to_rk(a, beta, V0)
    V_late = M.gompertz(1e4, V0, a, beta)
    assert np.isclose(V_late, K, rtol=1e-6)


def test_power_law_gamma1_is_exponential():
    t = np.linspace(0, 20, 30)
    assert np.allclose(M.power_law(t, 1.0, 0.3, 1.0),
                       M.exponential(t, 1.0, 0.3), rtol=1e-9)


def test_logistic_saturates_at_K():
    assert np.isclose(M.logistic(1e6, 1.0, 0.5, 1500.0), 1500.0, rtol=1e-6)


@pytest.mark.parametrize("gamma", [0.6, 0.8, 0.95])
def test_von_bertalanffy_closedform_matches_ode(gamma):
    t = np.linspace(0, 30, 40)
    V0, a, b = 1.0, 5.0, 1.0
    closed = M.von_bertalanffy(t, V0, a, b, gamma)
    numeric = M.integrate(M.rhs_von_bertalanffy, V0, t, args=(a, b, gamma))
    assert np.allclose(closed, numeric, rtol=1e-3)


# --------------------------------------------------------------------------- #
# Monotonicity / sanity.
# --------------------------------------------------------------------------- #

def test_growth_is_monotone_increasing():
    t = np.linspace(0, 50, 200)
    V = M.gompertz(t, 1.0, 0.7, 0.08)
    assert np.all(np.diff(V) > 0)


def test_time_to_volume_inverts_gompertz():
    V0, a, beta = 1.0, 0.7, 0.08
    tstar = time_to_volume(V0, a, beta, 200.0)
    assert np.isclose(M.gompertz(tstar, V0, a, beta), 200.0, rtol=1e-6)


def test_time_to_volume_infinite_above_K():
    V0, a, beta = 1.0, 0.7, 0.08
    _, K = M.gompertz_ab_to_rk(a, beta, V0)
    assert np.isinf(time_to_volume(V0, a, beta, K * 2))


# --------------------------------------------------------------------------- #
# Treatment: therapy must reduce burden; PK is causal.
# --------------------------------------------------------------------------- #

def test_chemo_reduces_final_volume():
    t = np.linspace(0, 50, 400)
    V0, a, beta = 1.0, 0.743, 0.0792
    r, K = M.gompertz_ab_to_rk(a, beta, V0)
    ctrl = M.gompertz(t, V0, a, beta)
    treated, _ = T.simulate_chemo(t, V0, r, K, k_kill=0.9,
                                  dose_times=np.arange(20, 45, 5.0),
                                  dose_amounts=np.ones(5), k_elim=1.0)
    assert treated[-1] < ctrl[-1]


def test_concentration_is_zero_before_first_dose():
    C = T.concentration(np.array([0, 5, 10.0]), [10.0], [1.0], 1.0)
    assert C[0] == 0 and C[1] == 0 and C[2] > 0


def test_radiation_survival_fraction_reduces_volume():
    t = np.linspace(0, 40, 300)
    V0, a, beta = 1.0, 0.743, 0.0792
    r, K = M.gompertz_ab_to_rk(a, beta, V0)
    ctrl = M.gompertz(t, V0, a, beta)
    V, info = T.simulate_radiation(t, V0, r, K, 0.3, 0.03,
                                   np.arange(15, 20, 1.0), np.full(5, 2.0))
    assert V[-1] < ctrl[-1]
    assert info["biologically_effective_dose"] > 0


# --------------------------------------------------------------------------- #
# Fitting: recover known parameters from clean synthetic data.
# --------------------------------------------------------------------------- #

def test_fit_recovers_gompertz_parameters():
    t = np.linspace(1, 25, 25)
    true = dict(V0=1.0, a=0.743, beta=0.0792)
    y = M.gompertz(t, **true)
    res = fit_model("gompertz", t, y, log_space=True, fix_V0=1.0)
    assert res["success"]
    assert np.isclose(res["params"]["a"], true["a"], rtol=0.05)
    assert np.isclose(res["params"]["beta"], true["beta"], rtol=0.05)


def test_information_criteria_reward_better_fit():
    y = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    good = information_criteria(y, y + 0.01, k=2)
    bad = information_criteria(y, y + 1.0, k=2)
    assert good["aicc"] < bad["aicc"]
    assert good["r2"] > bad["r2"]


# --------------------------------------------------------------------------- #
# Sobol indices: additive model -> S1 ~ ST, and they sum to ~1.
# --------------------------------------------------------------------------- #

def test_sobol_additive_model():
    # y = 3*x1 + x2 : variance dominated by x1, negligible interactions.
    def out(v):
        return 3.0 * v[0] + v[1]
    S = sobol_indices(["x1", "x2"], [(0, 1), (0, 1)], out, n_base=32768, seed=1)
    # Theoretical: S1_x1 = 0.9, S1_x2 = 0.1, no interactions (ST == S1).
    assert S["S1"]["x1"] > S["S1"]["x2"]
    assert abs(S["ST"]["x1"] - S["S1"]["x1"]) < 0.06   # Monte-Carlo tolerance
    assert abs(sum(S["S1"].values()) - 1.0) < 0.06     # Monte-Carlo tolerance
