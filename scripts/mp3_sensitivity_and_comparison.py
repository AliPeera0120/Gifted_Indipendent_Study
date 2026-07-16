"""
MP3 -- Sensitivity Analysis & Model Comparison.

Produces the third-quarter figures and quantitative tables:
  * best-fit curves for all five models on both datasets
  * residual structure per model
  * Akaike-weight model ranking
  * local (normalised) sensitivity of the Gompertz output to its parameters
  * one-at-a-time parameter sweeps
  * global Sobol first/total-order indices

Run:  python scripts/mp3_sensitivity_and_comparison.py
"""
import numpy as np
import matplotlib.pyplot as plt

from _bootstrap import fig, dump_results
from tumorgrowth import models as M
from tumorgrowth.data import make_dataset, PUBLISHED
from tumorgrowth.fitting import fit_all, aic_table
from tumorgrowth.sensitivity import (local_sensitivity, oat_sweep,
                                     sobol_indices, time_to_volume)
from tumorgrowth.plotting import set_style, savefig, PALETTE

set_style()
results = {}


def _aggregate(df):
    """Return day grid and per-day mean volume (population fit target)."""
    g = df.groupby("day").volume.mean()
    return g.index.values.astype(float), g.values.astype(float)


def fit_and_rank():
    """Fit all models to both datasets; plot fits, residuals, AIC weights."""
    for name in ["LLC_lung", "breast_LM2"]:
        df = make_dataset(name)
        t, y = _aggregate(df)
        fits = fit_all(t, y, log_space=True, fix_V0=1.0)
        table = aic_table(fits)
        results.setdefault("fits", {})[name] = {
            "table": table,
            "params": {f["name"]: f["params"] for f in fits},
        }

        # --- fit overlay (linear + log) ---
        tt = np.linspace(t.min(), t.max(), 400)
        figF, (axL, axR) = plt.subplots(1, 2, figsize=(11, 4.3))
        for ax in (axL, axR):
            for j, sub in df.groupby("animal"):
                ax.plot(sub.day, sub.volume, ".", color="#cccccc", ms=3, zorder=1)
            ax.plot(t, y, "o", color="black", ms=5, zorder=4, label="mean data")
        for f in fits:
            mname = f["name"]
            yhat = f["yhat_fn"](tt, *f["popt"])
            for ax in (axL, axR):
                ax.plot(tt, yhat, color=PALETTE[mname], lw=1.8,
                        label=f'{f["label"]}')
        axL.set(title=f"{PUBLISHED[name]['cell_line']}\nlinear scale",
                xlabel="time (days)", ylabel="volume (mm$^3$)")
        axR.set(yscale="log", title="log scale", xlabel="time (days)",
                ylabel="volume (mm$^3$)")
        axR.legend(fontsize=8, ncol=1)
        savefig(figF, fig(f"mp3_fits_{name}.png"))

        # --- residuals (log-scale relative) ---
        figR, ax = plt.subplots(figsize=(9, 4.2))
        for f in fits:
            yhat = f["yhat_fn"](t, *f["popt"])
            rel = (y - yhat) / y * 100
            ax.plot(t, rel, "-o", ms=3, color=PALETTE[f["name"]],
                    label=f["label"])
        ax.axhline(0, color="black", lw=0.8)
        ax.set(title=f"Relative residuals — {PUBLISHED[name]['cell_line']}",
               xlabel="time (days)", ylabel="relative error (%)")
        ax.legend(fontsize=8)
        savefig(figR, fig(f"mp3_residuals_{name}.png"))

        # --- Akaike weights bar chart ---
        figW, ax = plt.subplots(figsize=(7.5, 4.2))
        labels = [r["model"] for r in table]
        weights = [r["weight"] for r in table]
        colors = [PALETTE[[k for k, v in M.MODELS.items()
                           if v["label"] == r["model"]][0]] for r in table]
        ax.barh(labels[::-1], weights[::-1], color=colors[::-1])
        ax.set(title=f"Akaike weights (model probability) — {name}",
               xlabel="Akaike weight $w_i$")
        for i, w in enumerate(weights[::-1]):
            ax.text(w + 0.01, i, f"{w:.2f}", va="center", fontsize=9)
        ax.set_xlim(0, 1.05)
        savefig(figW, fig(f"mp3_aic_weights_{name}.png"))


def local_sens():
    """Time course of normalised local sensitivities for the Gompertz model."""
    t = np.linspace(0.5, 30, 300)
    base = {"V0": 1.0, "a": 0.743, "beta": 0.0792}
    S = local_sensitivity(t, base)
    figS, ax = plt.subplots(figsize=(9, 4.4))
    names = {"V0": "$V_0$", "a": "$a$", "beta": "$\\beta$"}
    colors = {"V0": "#888888", "a": PALETTE["gompertz"], "beta": PALETTE["treatment"]}
    for k in ["V0", "a", "beta"]:
        ax.plot(t, S[k], color=colors[k], label=names[k])
    ax.axhline(0, color="black", lw=0.8)
    ax.set(title="Local normalised sensitivity of Gompertz volume "
                 "$S_p=\\partial\\ln V/\\partial\\ln p$",
           xlabel="time (days)", ylabel="normalised sensitivity")
    ax.legend(fontsize=10)
    savefig(figS, fig("mp3_local_sensitivity.png"))
    results["local_sensitivity_day20"] = {
        k: float(np.interp(20, t, S[k])) for k in S}


def oat():
    """One-at-a-time sweeps of a and beta on final volume and time-to-target."""
    base = {"V0": 1.0, "a": 0.743, "beta": 0.0792}
    t_grid = np.linspace(0, 25, 200)
    figO, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))

    a_vals = np.linspace(0.4, 1.1, 50)
    _, fvol_a = oat_sweep("a", a_vals, base, t_grid, "final_volume")
    b_vals = np.linspace(0.04, 0.14, 50)
    _, fvol_b = oat_sweep("beta", b_vals, base, t_grid, "final_volume")
    ax1.plot(a_vals, fvol_a, color=PALETTE["gompertz"], label="vary $a$")
    ax1b = ax1.twiny()
    ax1b.plot(b_vals, fvol_b, color=PALETTE["treatment"], label="vary $\\beta$")
    ax1.set(xlabel="$a$ (1/day)", ylabel="volume at day 25 (mm$^3$)",
            title="Final volume vs. each parameter")
    ax1b.set_xlabel("$\\beta$ (1/day)")
    ax1.tick_params(axis="x", colors=PALETTE["gompertz"])
    ax1b.tick_params(axis="x", colors=PALETTE["treatment"])

    _, tt_a = oat_sweep("a", a_vals, base, t_grid, "time_to_target", V_target=500)
    _, tt_b = oat_sweep("beta", b_vals, base, t_grid, "time_to_target", V_target=500)
    ax2.plot(a_vals, tt_a, color=PALETTE["gompertz"], label="vary $a$")
    ax2b = ax2.twiny()
    ax2b.plot(b_vals, tt_b, color=PALETTE["treatment"])
    ax2.set(xlabel="$a$ (1/day)", ylabel="days to 500 mm$^3$",
            title="Time-to-threshold vs. each parameter")
    ax2b.set_xlabel("$\\beta$ (1/day)")
    ax2.tick_params(axis="x", colors=PALETTE["gompertz"])
    ax2b.tick_params(axis="x", colors=PALETTE["treatment"])
    savefig(figO, fig("mp3_oat.png"))


def global_sobol():
    """Variance-based Sobol indices for final volume over (V0, a, beta)."""
    t_final = 20.0
    param_names = ["V0", "a", "beta"]
    # +/- 30% around LLC medians (V0 kept tight around 1).
    bounds = [(0.5, 1.5), (0.743 * 0.7, 0.743 * 1.3),
              (0.0792 * 0.7, 0.0792 * 1.3)]

    def out(vec):
        V0, a, beta = vec
        return float(M.gompertz(t_final, V0, a, beta))

    S = sobol_indices(param_names, bounds, out, n_base=8192, seed=7)
    results["sobol_final_volume_day20"] = S

    figG, ax = plt.subplots(figsize=(7.5, 4.2))
    x = np.arange(len(param_names))
    w = 0.38
    labels = {"V0": "$V_0$", "a": "$a$", "beta": "$\\beta$"}
    ax.bar(x - w / 2, [S["S1"][p] for p in param_names], w,
           label="first-order $S_1$", color=PALETTE["gompertz"])
    ax.bar(x + w / 2, [S["ST"][p] for p in param_names], w,
           label="total-order $S_T$", color=PALETTE["treatment"])
    ax.set_xticks(x)
    ax.set_xticklabels([labels[p] for p in param_names])
    ax.set(title="Global (Sobol) sensitivity of day-20 volume",
           ylabel="sensitivity index")
    ax.legend(fontsize=10)
    savefig(figG, fig("mp3_sobol.png"))


def main():
    fit_and_rank()
    local_sens()
    oat()
    global_sobol()
    dump_results("mp3", results)
    print("MP3 figures written to figures/ ; results -> results/mp3.json")


if __name__ == "__main__":
    main()
