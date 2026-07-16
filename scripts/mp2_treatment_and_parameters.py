"""
MP2 -- Simulations & Treatment: parameter manipulation and therapy.

Produces the second-quarter figures:
  * parameter map: carrying capacity and time-to-threshold over (a, beta)
  * chemotherapy under the log-kill vs. Norton-Simon hypotheses
  * dose-intensity / scheduling comparison
  * fractionated radiotherapy with the linear-quadratic model

Run:  python scripts/mp2_treatment_and_parameters.py
"""
import numpy as np
import matplotlib.pyplot as plt

from _bootstrap import fig, dump_results
from tumorgrowth import models as M
from tumorgrowth import treatment as T
from tumorgrowth.sensitivity import time_to_volume
from tumorgrowth.plotting import set_style, savefig, PALETTE

set_style()
results = {}

# Baseline Gompertz (Benzekry LLC medians), used throughout MP2.
V0 = 1.0
A0, BETA0 = 0.743, 0.0792
R0, K0 = M.gompertz_ab_to_rk(A0, BETA0, V0)


def parameter_map():
    """Heatmaps of K and time-to-500 mm^3 across the (a, beta) plane."""
    a_vals = np.linspace(0.4, 1.1, 60)
    b_vals = np.linspace(0.03, 0.15, 60)
    A, B = np.meshgrid(a_vals, b_vals)
    K = V0 * np.exp(A / B)
    Ttarget = np.vectorize(lambda a, b: time_to_volume(V0, a, b, 500.0))(A, B)
    Ttarget = np.where(np.isfinite(Ttarget), Ttarget, np.nan)  # mask unreachable

    fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))
    c1 = ax1.pcolormesh(A, B, np.log10(K), shading="auto", cmap="viridis")
    ax1.set(title="log$_{10}$ carrying capacity $K$ (mm$^3$)",
            xlabel="$a$ (1/day)", ylabel="$\\beta$ (1/day)")
    fig1.colorbar(c1, ax=ax1)

    c2 = ax2.pcolormesh(A, B, Ttarget, shading="auto", cmap="magma_r",
                        vmin=0, vmax=np.nanpercentile(Ttarget, 95))
    ax2.set(title="days to reach 500 mm$^3$",
            xlabel="$a$ (1/day)", ylabel="$\\beta$ (1/day)")
    ax2.plot([A0], [BETA0], "o", color="white", ms=7, mec="black")
    ax2.text(A0, BETA0, "  LLC baseline", color="white", fontsize=9, va="center")
    fig1.colorbar(c2, ax=ax2)
    fig1.suptitle("How the Gompertz parameters shape tumor burden", fontsize=13)
    savefig(fig1, fig("mp2_parameter_map.png"))


def chemo_hypotheses():
    """Compare log-kill and Norton-Simon kill terms on the same schedule."""
    t = np.linspace(0, 60, 1200)
    dose_times = np.arange(20, 51, 5.0)         # q5d x 7 cycles from day 20
    dose_amounts = np.full_like(dose_times, 1.0)
    k_elim = 1.0

    V_ctrl = M.gompertz(t, V0, A0, BETA0)
    V_lk, C = T.simulate_chemo(t, V0, R0, K0, k_kill=0.9,
                               dose_times=dose_times, dose_amounts=dose_amounts,
                               k_elim=k_elim, mode="log_kill")
    V_ns, _ = T.simulate_chemo(t, V0, R0, K0, k_kill=6.0,
                               dose_times=dose_times, dose_amounts=dose_amounts,
                               k_elim=k_elim, mode="norton_simon")

    fig2, (axV, axC) = plt.subplots(2, 1, figsize=(9, 6),
                                    gridspec_kw={"height_ratios": [3, 1]},
                                    sharex=True)
    axV.plot(t, V_ctrl, color="gray", ls="--", label="untreated")
    axV.plot(t, V_lk, color=PALETTE["treatment"], label="log-kill (Skipper)")
    axV.plot(t, V_ns, color=PALETTE["accent"], label="Norton-Simon")
    axV.set(ylabel="volume (mm$^3$)", yscale="log",
            title="Gompertz growth under chemotherapy: two kill hypotheses")
    axV.legend(fontsize=9)
    axC.plot(t, C, color="#444")
    axC.set(xlabel="time (days)", ylabel="drug conc.")
    savefig(fig2, fig("mp2_chemo_hypotheses.png"))

    results["chemo"] = {
        "final_untreated": float(V_ctrl[-1]),
        "final_log_kill": float(V_lk[-1]),
        "final_norton_simon": float(V_ns[-1]),
        "schedule_days": dose_times.tolist(),
    }


def dose_intensity():
    """Same total dose delivered densely vs. spread out (log-kill)."""
    t = np.linspace(0, 70, 1400)
    total = 8.0
    schedules = {
        "dense (q3d x8)": (np.arange(20, 44, 3.0), None),
        "standard (q5d x8)": (np.arange(20, 60, 5.0), None),
        "spread (q8d x8)": (np.arange(20, 84, 8.0), None),
    }
    fig3, ax = plt.subplots(figsize=(9, 4.6))
    ax.plot(t, M.gompertz(t, V0, A0, BETA0), color="gray", ls="--",
            label="untreated")
    summ = {}
    for lab, (times, _) in schedules.items():
        times = times[times <= t[-1]]
        amounts = np.full_like(times, total / len(times))
        V, _ = T.simulate_chemo(t, V0, R0, K0, k_kill=0.9,
                                dose_times=times, dose_amounts=amounts,
                                k_elim=1.0, mode="log_kill")
        ax.plot(t, V, label=lab)
        post = t >= times[0]            # nadir during/after treatment
        summ[lab] = float(np.min(V[post]))
    ax.set(xlabel="time (days)", ylabel="volume (mm$^3$)", yscale="log",
           title="Same cumulative dose, different intensity (log-kill)")
    ax.legend(fontsize=9)
    savefig(fig3, fig("mp2_dose_intensity.png"))
    results["dose_intensity_min_volume"] = summ


def radiotherapy():
    """Fractionated radiotherapy via the linear-quadratic model."""
    t = np.linspace(0, 70, 1400)
    alpha, beta_lq = 0.30, 0.03      # alpha/beta ~ 10 Gy (typical tumor)
    V_ctrl = M.gompertz(t, V0, A0, BETA0)

    schedules = {
        "5 x 2 Gy/day": (np.arange(20, 25, 1.0), 2.0),
        "5 x 4 Gy/day": (np.arange(20, 25, 1.0), 4.0),
        "10 x 2 Gy (2 wk)": (np.array([20 + d for d in range(0, 14) if d % 7 < 5][:10]), 2.0),
    }
    fig4, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(t, V_ctrl, color="gray", ls="--", label="untreated")
    bed = {}
    for lab, (times, dose) in schedules.items():
        doses = np.full_like(times, dose, dtype=float)
        V, info = T.simulate_radiation(t, V0, R0, K0, alpha, beta_lq, times, doses)
        ax.plot(t, V, label=f"{lab} (BED={info['biologically_effective_dose']:.0f})")
        bed[lab] = info["biologically_effective_dose"]
    ax.set(xlabel="time (days)", ylabel="volume (mm$^3$)", yscale="log",
           title="Fractionated radiotherapy (linear-quadratic model, $\\alpha/\\beta=10$ Gy)")
    ax.legend(fontsize=9)
    savefig(fig4, fig("mp2_radiotherapy.png"))
    results["radiotherapy_BED"] = bed


def main():
    parameter_map()
    chemo_hypotheses()
    dose_intensity()
    radiotherapy()
    dump_results("mp2", results)
    print("MP2 figures written to figures/ ; results -> results/mp2.json")


if __name__ == "__main__":
    main()
