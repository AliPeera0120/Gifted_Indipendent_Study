"""
MP1 -- Research & Foundations: elementary simulations.

Produces the first-quarter figures:
  * the "model zoo": exponential, logistic, Gompertz, von Bertalanffy, power law
  * anatomy of the Gompertz curve (inflection, carrying capacity, growth-rate
    signature)
  * effect of the Gompertz parameters a and beta
  * overview of the two population datasets (from real published parameters)

Run:  python scripts/mp1_initial_simulations.py
"""
import numpy as np
import matplotlib.pyplot as plt

from _bootstrap import fig, dump_results
from tumorgrowth import models as M
from tumorgrowth.data import make_dataset, PUBLISHED
from tumorgrowth.plotting import set_style, savefig, PALETTE

set_style()
results = {}


def model_zoo():
    """Five classical growth laws, tuned to share early behaviour, then diverge."""
    t = np.linspace(0, 60, 600)
    V0 = 1.0
    curves = {
        "exponential": M.exponential(t, V0, 0.10),
        "power_law": M.power_law(t, V0, 0.35, 0.72),
        "logistic": M.logistic(t, V0, 0.30, 1500),
        "gompertz": M.gompertz(t, V0, 0.55, 0.08),
        "von_bertalanffy": M.von_bertalanffy(t, V0, 0.84, 0.10, 0.72),
    }
    fig1, (axL, axR) = plt.subplots(1, 2, figsize=(11, 4.2))
    for name, y in curves.items():
        lab = M.MODELS[name]["label"]
        axL.plot(t, y, color=PALETTE[name], label=lab)
        axR.plot(t, y, color=PALETTE[name], label=lab)
    axL.set(title="Linear scale", xlabel="time (days)",
            ylabel="tumor volume (mm$^3$)", ylim=(0, 2600))
    axR.set_yscale("log")
    axR.set(title="Logarithmic scale", xlabel="time (days)",
            ylabel="tumor volume (mm$^3$)")
    axR.legend(title="growth law", fontsize=9)
    fig1.suptitle("Five classical tumor-growth laws from a common seed volume",
                  fontsize=13)
    savefig(fig1, fig("mp1_model_zoo.png"))


def gompertz_anatomy():
    """Gompertz curve landmarks and its linear ln V vs specific-growth-rate law."""
    V0, a, beta = 1.0, 0.7, 0.08
    r, K = M.gompertz_ab_to_rk(a, beta, V0)
    t = np.linspace(0, 90, 900)
    V = M.gompertz(t, V0, a, beta)

    # Inflection at V = K/e (where growth rate is maximal).
    V_inflect = K / np.e
    t_inflect = -np.log(np.log(V_inflect / K) / np.log(V0 / K)) / r

    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    ax1.plot(t, V, color=PALETTE["gompertz"])
    ax1.axhline(K, ls="--", color="gray", lw=1)
    ax1.text(t[-1], K, "  carrying capacity $K$", va="center", fontsize=9)
    ax1.axhline(V_inflect, ls=":", color="#888", lw=1)
    ax1.text(2, V_inflect, "$K/e$ (inflection)", va="bottom", fontsize=9)
    ax1.plot([t_inflect], [V_inflect], "o", color="black", ms=5)
    ax1.set(title="Gompertz trajectory", xlabel="time (days)",
            ylabel="volume (mm$^3$)")

    # Signature: specific growth rate (1/V dV/dt) is linear in ln V.
    Vgrid = np.linspace(1, K, 400)
    specific = r * np.log(K / Vgrid)
    ax2.plot(np.log(Vgrid), specific, color=PALETTE["gompertz"])
    ax2.set(title="Gompertz signature: specific growth rate is linear in $\\ln V$",
            xlabel="$\\ln V$", ylabel="$\\frac{1}{V}\\,dV/dt$  (1/day)")
    fig2.suptitle("Anatomy of the Gompertz model", fontsize=13)
    savefig(fig2, fig("mp1_gompertz_anatomy.png"))

    results["gompertz_landmarks"] = {
        "a": a, "beta": beta, "r_equiv": r, "K": K,
        "V_inflection": V_inflect, "t_inflection_days": float(t_inflect),
    }


def parameter_effects():
    """How a (initial rate) and beta (rate decay) reshape the curve."""
    t = np.linspace(0, 90, 600)
    V0 = 1.0
    fig3, (axa, axb) = plt.subplots(1, 2, figsize=(11, 4.2))

    for a in [0.4, 0.6, 0.8, 1.0]:
        y = M.gompertz(t, V0, a, 0.08)
        axa.plot(t, y, label=f"a = {a}")
    axa.set(title="Vary $a$  (initial specific growth rate), $\\beta=0.08$",
            xlabel="time (days)", ylabel="volume (mm$^3$)", yscale="log")
    axa.legend(fontsize=9)

    for beta in [0.04, 0.08, 0.12, 0.20]:
        y = M.gompertz(t, V0, 0.7, beta)
        axb.plot(t, y, label=f"$\\beta$ = {beta}")
    axb.set(title="Vary $\\beta$  (decay of growth rate), $a=0.7$",
            xlabel="time (days)", ylabel="volume (mm$^3$)", yscale="log")
    axb.legend(fontsize=9)
    fig3.suptitle("Effect of the two Gompertz parameters", fontsize=13)
    savefig(fig3, fig("mp1_parameter_effects.png"))


def dataset_overview():
    """Plot both reconstructed datasets: all animals + population mean."""
    fig4, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    summary = {}
    for ax, name in zip(axes, ["LLC_lung", "breast_LM2"]):
        df = make_dataset(name)
        for j, sub in df.groupby("animal"):
            ax.plot(sub.day, sub.volume, color="#bbbbbb", lw=0.8, zorder=1)
        mean = df.groupby("day").volume.mean()
        ax.plot(mean.index, mean.values, color=PALETTE["accent"], lw=2.5,
                zorder=3, label="population mean")
        spec = PUBLISHED[name]
        ax.set(title=spec["cell_line"], xlabel="time (days)",
               ylabel="tumor volume (mm$^3$)")
        ax.legend(fontsize=9)
        summary[name] = {
            "n_animals": int(df.animal.nunique()),
            "n_obs": int(len(df)),
            "day_range": [float(df.day.min()), float(df.day.max())],
            "volume_range": [float(df.volume.min()), float(df.volume.max())],
        }
    fig4.suptitle("Population tumor-growth datasets "
                  "(reconstructed from Benzekry et al. 2014 parameters)",
                  fontsize=12)
    savefig(fig4, fig("mp1_dataset_overview.png"))
    results["datasets"] = summary


def main():
    model_zoo()
    gompertz_anatomy()
    parameter_effects()
    dataset_overview()
    dump_results("mp1", results)
    print("MP1 figures written to figures/ ; results -> results/mp1.json")


if __name__ == "__main__":
    main()
