"""
fitting.py
==========

Calibrate the growth models of :mod:`tumorgrowth.models` to observed tumor-
volume data and score them with standard information criteria.

Fitting is done by nonlinear least squares (Levenberg-Marquardt / Trust-Region
Reflective via :func:`scipy.optimize.curve_fit`). Because tumor volumes span
several orders of magnitude, residuals are optionally computed in log space,
which is the natural error scale for multiplicative measurement noise.

Model quality is reported with:

  * RMSE           -- root-mean-square error (data scale)
  * R^2            -- coefficient of determination
  * AIC, AICc, BIC -- penalise free parameters; AICc corrects for small n
  * ΔAIC and Akaike weights -- for ranking a family of candidate models.

Author: Alijawad Peera — Gifted Independent Study, 2025-2026.
"""
from __future__ import annotations

import warnings
import numpy as np
from scipy.optimize import curve_fit

from .models import MODELS

__all__ = ["fit_model", "fit_all", "aic_table", "information_criteria"]


# Reasonable initial guesses and bounds keyed by model name.
# Order of parameters follows MODELS[name]["params"] (V0 first).
_INIT = {
    "exponential":     ([1.0, 0.3],            ([1e-3, 1e-3], [1e4, 5])),
    "power_law":       ([1.0, 0.9, 0.8],       ([1e-3, 1e-3, 0.3], [1e4, 50, 1.2])),
    "logistic":        ([1.0, 0.5, 1500.0],    ([1e-3, 1e-3, 50], [1e4, 5, 5e4])),
    "gompertz":        ([1.0, 0.7, 0.08],      ([1e-3, 1e-3, 1e-3], [1e4, 5, 2])),
    "von_bertalanffy": ([1.0, 5.0, 5.0, 0.9],  ([1e-3, 1e-3, 1e-3, 0.3], [1e4, 200, 200, 1.2])),
}


def information_criteria(y, yhat, k):
    """
    Compute RMSE, R^2, AIC, AICc, BIC for a fit with ``k`` free parameters.

    Uses the Gaussian log-likelihood identity
        -2 ln L = n * ln(RSS / n) + const,
    so AIC = n ln(RSS/n) + 2k, etc. (the additive constant cancels in ΔAIC).
    """
    y = np.asarray(y, float)
    yhat = np.asarray(yhat, float)
    n = y.size
    resid = y - yhat
    rss = float(np.sum(resid ** 2))
    rmse = float(np.sqrt(rss / n))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - rss / ss_tot if ss_tot > 0 else np.nan

    if rss <= 0:
        rss = 1e-12
    aic = n * np.log(rss / n) + 2 * k
    # small-sample corrected AIC
    denom = (n - k - 1)
    aicc = aic + (2 * k * (k + 1) / denom) if denom > 0 else np.inf
    bic = n * np.log(rss / n) + k * np.log(n)
    return {"n": n, "k": k, "rss": rss, "rmse": rmse, "r2": r2,
            "aic": aic, "aicc": aicc, "bic": bic}


def fit_model(name, t, y, log_space=True, fix_V0=None):
    """
    Fit a single named model to (t, y).

    Parameters
    ----------
    name : str        key into :data:`tumorgrowth.models.MODELS`
    t, y : arrays     observation times and volumes
    log_space : bool  minimise residuals of ln(V) rather than V
    fix_V0 : float or None
        If given, V0 is held fixed (not fitted). Reduces the parameter count
        by one, matching the Benzekry convention of V0 = 1 mm^3.

    Returns
    -------
    dict with keys: name, params (dict), popt, perr, criteria (dict), success.
    """
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    spec = MODELS[name]
    func = spec["func"]
    pnames = spec["params"]
    p0, (lo, hi) = _INIT[name]
    p0 = list(p0)
    lo = list(lo)
    hi = list(hi)

    if fix_V0 is not None:
        # Drop V0 from the free-parameter vector.
        free_names = pnames[1:]
        p0f, lof, hif = p0[1:], lo[1:], hi[1:]

        def model(tt, *free):
            return func(tt, fix_V0, *free)
    else:
        free_names = pnames
        p0f, lof, hif = p0, lo, hi

        def model(tt, *free):
            return func(tt, *free)

    def residual_target(tt, *free):
        pred = model(tt, *free)
        pred = np.clip(pred, 1e-9, None)
        return np.log(pred) if log_space else pred

    target = np.log(np.clip(y, 1e-9, None)) if log_space else y

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            popt, pcov = curve_fit(
                residual_target, t, target, p0=p0f,
                bounds=(lof, hif), maxfev=100000,
            )
            perr = np.sqrt(np.diag(pcov))
            success = True
        except Exception as exc:  # noqa: BLE001
            popt = np.array(p0f)
            perr = np.full(len(p0f), np.nan)
            success = False
            print(f"[fit_model] {name} failed: {exc}")

    # Predictions on the data scale for scoring.
    yhat = model(t, *popt)
    k = len(popt)   # free parameters actually estimated
    crit = information_criteria(y, yhat, k)

    params = {}
    if fix_V0 is not None:
        params["V0"] = fix_V0
    params.update({nm: float(v) for nm, v in zip(free_names, popt)})

    return {"name": name, "label": spec["label"], "params": params,
            "popt": popt, "perr": perr, "free_names": free_names,
            "criteria": crit, "success": success, "yhat_fn": model}


def fit_all(t, y, names=None, log_space=True, fix_V0=1.0):
    """Fit every model in ``names`` (default: all) and return a list of results."""
    if names is None:
        names = list(MODELS.keys())
    return [fit_model(n, t, y, log_space=log_space, fix_V0=fix_V0) for n in names]


def aic_table(results):
    """
    Turn a list of fit results into a ranked table (list of dicts) with
    ΔAICc and Akaike weights.
    """
    aiccs = np.array([r["criteria"]["aicc"] for r in results], float)
    dmin = np.nanmin(aiccs)
    delta = aiccs - dmin
    w = np.exp(-0.5 * delta)
    w = w / np.nansum(w)
    table = []
    order = np.argsort(delta)
    for i in order:
        r = results[i]
        c = r["criteria"]
        table.append({
            "model": r["label"],
            "k": c["k"],
            "rmse": c["rmse"],
            "r2": c["r2"],
            "aicc": c["aicc"],
            "delta_aicc": float(delta[i]),
            "weight": float(w[i]),
        })
    return table
