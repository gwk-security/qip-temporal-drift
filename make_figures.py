#!/usr/bin/env python3
"""Regenerate the six article figures using only files in this repository.

Run from the repository root: python make_figures.py
"""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
SIM = ROOT / "simulation"
BB84 = ROOT / "bb84" / "bb84_results.csv"
RANK = ROOT / "rank_clock" / "results" / "lip_estimates.csv"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 140, "savefig.dpi": 300})
COLORS = {"cusum": "#315A7D", "split": "#A9CFE2", "aggregate": "#777777",
          "sin": "#2878A5", "lin": "#C7762E", "step": "#438A68",
          "clock": "#555555", "rank": "#8C4A7C"}


def wilson(count, total, z=1.959964):
    p = np.asarray(count, dtype=float) / np.asarray(total, dtype=float)
    n = np.asarray(total, dtype=float)
    den = 1 + z*z/n
    center = (p + z*z/(2*n))/den
    half = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/den
    return np.maximum(0, center-half), np.minimum(1, center+half)


def export(fig, number):
    fig.tight_layout()
    fig.savefig(OUT / f"Figure{number}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"Figure{number}.png", bbox_inches="tight")
    plt.close(fig)


def fig1_method():
    record = pd.read_csv(OUT / "method_illustration_record.csv")
    maxima = pd.read_csv(OUT / "method_illustration_shuffle_maxima.csv")
    metadata = json.loads((OUT / "method_illustration.json").read_text())
    n = len(record)
    x = record.t.to_numpy(); errors = record.error.to_numpy()
    threshold = maxima.max_abs_scaled_cusum.quantile(.95, interpolation="higher")
    fig, ax = plt.subplots(3, 1, figsize=(7.2, 5.1), sharex=True,
                           gridspec_kw={"height_ratios": [1, .7, 1.3]})
    ax[0].plot(x, record.probability, color=COLORS["sin"])
    ax[0].axhline(metadata["e0"], color=COLORS["aggregate"], ls="--")
    ax[0].set_ylabel("Error probability")
    ax[1].scatter(x[errors == 0], errors[errors == 0], s=3, color="#888888", marker="|", label="0")
    ax[1].scatter(x[errors == 1], errors[errors == 1], s=12, color=COLORS["cusum"], marker="|", label="1")
    ax[1].set_ylabel("Error indicator")
    ax[1].set_yticks([0, 1])
    path = np.r_[0.0, record.scaled_cusum.to_numpy()]
    path_x = np.r_[0.0, x]
    ax[2].fill_between(path_x, -threshold, threshold, color=COLORS["cusum"], alpha=.15, label="95% shuffle cutoff")
    ax[2].plot(path_x, path, color=COLORS["cusum"], lw=1)
    ax[2].axhline(0, color=COLORS["aggregate"], ls="--", lw=.8)
    ax[2].set(xlabel="Position within disclosed block", ylabel=r"$S_k/\sqrt{n}$")
    ax[0].set_title(f"Method illustration (n={n}, baseline={metadata['e0']:.2f}, δ={metadata['delta']:.2f})")
    export(fig, 1)


def fig2_rank_clock():
    d = pd.read_csv(RANK)
    fig, axes = plt.subplots(2, 1, figsize=(6.4, 5.4))
    for depth, marker in zip((.3, .6, .9), ("o", "s", "^")):
        q = d[d.modulation_depth == depth]
        axes[0].plot(q.phase_deg, q.ratio_to_L_clock, marker=marker, label=f"a={depth:.1f}")
    axes[0].set(xlabel="PDL phase offset (degrees)", ylabel=r"$\mathrm{Lip}(g_{rank})/L_{clock}$", xlim=(0, 180))
    axes[0].legend(frameon=False, ncol=3)
    s = np.linspace(0, 1, 10001); cdf = s - .9 * np.sin(2*np.pi*s)/(2*np.pi)
    u = np.linspace(0, 1, 1001); inv = np.interp(u, cdf, s)
    axes[1].plot(u, np.sin(2*np.pi*u), "--", color=COLORS["clock"], label="Clock profile")
    axes[1].plot(u, np.sin(2*np.pi*inv), color=COLORS["rank"], label="Rank profile")
    density = 1 - .9*np.cos(2*np.pi*u)
    other = axes[1].twinx(); other.fill_between(u, density, color="#C8A25A", alpha=.2)
    other.set_ylabel("Relative event density")
    axes[1].set(xlabel="Normalized coordinate", ylabel="Drift profile")
    axes[1].legend(frameon=False)
    export(fig, 2)


def fig3_protocol():
    d = pd.read_csv(SIM / "protocol_results.csv", keep_default_na=False)
    profiles = ["null", "sin", "step", "cos"]
    fig, axes = plt.subplots(2, 1, figsize=(7.0, 5.4), sharex=True, sharey=True)
    for ax, n in zip(axes, (2000, 8000)):
        q = d[d["rounds"] == n].set_index("profile").loc[profiles]
        x = np.arange(4)
        for j, (col, color, label) in enumerate((("rej_split", COLORS["split"], "Split"), ("rej_cusum", COLORS["cusum"], "CUSUM"))):
            counts = q[col].to_numpy(); totals = q.reps.to_numpy()
            p = counts/totals; lo, hi = wilson(counts, totals)
            pos = x+(j-.5)*.38
            ax.bar(pos, p, .35, color=color, label=label, edgecolor="#333333", linewidth=.4)
            ax.errorbar(pos, p, yerr=[p-lo, hi-p], fmt="none", ecolor="#222222", capsize=2, lw=.7)
        ax.axhline(.05, color="#555555", ls="--", lw=.8); ax.set(title=f"N={n}", ylabel="Rejection probability", ylim=(0, 1.05))
    axes[-1].set_xticks(np.arange(4), ["Stationary", "Sinusoidal", "Step", "Shifted sinusoid"])
    axes[0].legend(frameon=False, ncol=2)
    export(fig, 3)


def fig4_power():
    d = pd.read_csv(SIM / "scaling_results.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.4), sharey=True)
    for ax, profile, title in zip(axes, ("sin", "lin"), ("Sinusoidal", "Linear")):
        q0 = d[d.profile == profile]
        for n, marker in zip((500,1000,2000,4000,8000), ("o","s","^","D","v")):
            q = q0[q0.n == n].sort_values("x")
            p = q.rejections.to_numpy()/q.reps.to_numpy(); lo, hi = wilson(q.rejections, q.reps)
            ax.errorbar(q.x, p, yerr=[p-lo, hi-p], marker=marker, ms=3, lw=.8, capsize=1.5,
                        label=str(n), color=COLORS[profile])
        ax.axhline(.05, color="#777777", ls=":", lw=.8); ax.axhline(.8, color="#777777", ls="--", lw=.8)
        ax.set(title=title, xlabel=r"Rescaled amplitude $\delta\sqrt{n}$", ylim=(0,1.03))
    axes[0].set_ylabel("Rejection probability"); axes[1].legend(title="n", frameon=False, fontsize=7)
    export(fig, 4)


def fig5_threshold():
    fig, ax = plt.subplots(figsize=(5.8, 3.6))
    for p, label, c, coeff in (("sin", "Sinusoidal", COLORS["sin"], .970), ("lin", "Linear", COLORS["lin"], 1.146)):
        d = pd.read_csv(SIM/f"deltamin_{p}.dat", sep=r"\s+")
        ax.loglog(d.n, d.delta, "o", color=c, label=label)
        grid = np.array([400,10000]); ax.loglog(grid, coeff/np.sqrt(grid), ls="--", color=c, label=rf"{coeff:.3f} $n^{{-1/2}}$")
    ax.set(xlabel="Disclosed sample size n", ylabel=r"$\widehat{\delta}_{min}$ at power 0.8")
    ax.legend(frameon=False, ncol=2)
    export(fig, 5)


def fig6_bb84():
    d = pd.read_csv(BB84); cases = ["noise_05","eve_05","step_0.03","sin_0.03","burst_05"]
    labels = ["Constant noise", "Constant intercept-resend", "Step drift", "Sine drift", "Second-half intercept-resend"]
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.6), sharey=True)
    for ax, n in zip(axes, (500,2000)):
        q = d[d.target_n == n].set_index("case").loc[cases]
        y = np.arange(len(cases))
        for col, offset, color, marker, label in (("qber", -.1, COLORS["aggregate"], "D", "Aggregate"),
                                                   ("cusum", .1, COLORS["cusum"], "o", "CUSUM")):
            counts = q[f"{col}_rejections"].to_numpy(); totals = q.reps.to_numpy()
            p = counts/totals; lo, hi = wilson(counts, totals)
            ax.errorbar(p, y+offset, xerr=[p-lo, hi-p], fmt=marker, color=color, capsize=2,
                        mfc="white" if col == "qber" else color, label=label)
        ax.axvline(.05, color="#555555", ls="--", lw=.8)
        ax.set(title=f"Target n≈{n}", xlabel="Rejection probability", xlim=(-.02,1.02))
    axes[0].set_yticks(np.arange(len(cases)), labels); axes[0].invert_yaxis(); axes[0].legend(frameon=False)
    export(fig, 6)


FIGURES = {1: fig1_method, 2: fig2_rank_clock, 3: fig3_protocol,
           4: fig4_power, 5: fig5_threshold, 6: fig6_bb84}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=int, choices=FIGURES, help="generate one numbered article figure (default: all)")
    args = parser.parse_args()
    numbers = [args.figure] if args.figure else list(FIGURES)
    for number in numbers:
        FIGURES[number]()
    print("Generated " + ", ".join(f"Figure {n}" for n in numbers) + " in figures/.")
