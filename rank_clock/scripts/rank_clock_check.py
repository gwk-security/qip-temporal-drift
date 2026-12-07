"""Rank-time vs. clock-time Lipschitz constant check, under a physically named cause:
polarization-dependent loss (PDL) coupling detection efficiency to the same polarization
angle theta(t) that drives the manuscript's key-basis error drift.

Standard library only. Run with:
    python3 scripts/rank_clock_check.py
from this study's directory. Writes results/lip_estimates.csv.

See ../ROTEIRO.md for the derivation and the physical motivation.

Method: g_rank(u) = g_clock(F^{-1}(u)) is a smooth composition of two smooth functions (the
physical profile and the inverse of the disclosed-event arrival-rate CDF). It is evaluated here
directly on a fine deterministic grid in u and differentiated there -- not by simulating random
disclosure timestamps and differencing order statistics, which is NOT a consistent estimator here
(adjacent uniform order-statistic gaps have their own extreme-value scaling that swamps the
signal of interest).
"""
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "results" / "lip_estimates.csv"

T_PERIODS = 1  # one full sinusoidal period per block, matching the manuscript's g_sin


def g_clock(x):
    return math.sin(2 * math.pi * T_PERIODS * x)


def g_clock_prime(x):
    return 2 * math.pi * T_PERIODS * math.cos(2 * math.pi * T_PERIODS * x)


def lip_clock_theoretical():
    return 2 * math.pi * T_PERIODS  # L = 2*pi*T/tau with T=tau=1


def rate_pdl(x, modulation_depth, phase):
    """Detection-efficiency-induced arrival rate, to first order in the drift amplitude:
    eta(x) proportional to 1 - modulation_depth * sin(2*pi*x + phase).

    modulation_depth in [0,1): how strongly detection efficiency tracks the polarization
    angle through PDL, for this drift amplitude. phase: relative orientation between the
    PDL axis and the error-rate drift's own phase -- physically unknown a priori, since
    there is no reason a PDL axis set by the fiber/optics should align with the
    polarization-compensation axis that sets the drift's phase.
    """
    return 1.0 - modulation_depth * math.sin(2 * math.pi * x + phase)


def build_F_and_Finv(rate_fn, n_grid=200_000):
    xs = [i / n_grid for i in range(n_grid + 1)]
    Fs = [0.0]
    for i in range(1, n_grid + 1):
        dx = xs[i] - xs[i - 1]
        Fs.append(Fs[-1] + dx * (rate_fn(xs[i]) + rate_fn(xs[i - 1])) / 2)
    total = Fs[-1]
    Fs = [v / total for v in Fs]

    def Finv(u):
        lo, hi = 0, n_grid
        while lo < hi:
            mid = (lo + hi) // 2
            if Fs[mid] < u:
                lo = mid + 1
            else:
                hi = mid
        i = max(1, lo)
        u0, u1 = Fs[i - 1], Fs[i]
        x0, x1 = xs[i - 1], xs[i]
        if u1 == u0:
            return x0
        t = (u - u0) / (u1 - u0)
        return x0 + t * (x1 - x0)

    return Finv


def empirical_lip_of_grank(Finv, n_u=20_000):
    us = [i / n_u for i in range(n_u + 1)]
    vals = [g_clock(Finv(u)) for u in us]
    best = 0.0
    du = 1.0 / n_u
    for i in range(n_u):
        best = max(best, abs(vals[i + 1] - vals[i]) / du)
    return best


def closed_form_lip(rate_fn, n_scan=20_000):
    best = 0.0
    for i in range(n_scan + 1):
        x = i / n_scan
        best = max(best, abs(g_clock_prime(x)) / rate_fn(x))
    return best


def main():
    L_clock = lip_clock_theoretical()
    rows = []
    depths = [0.3, 0.6, 0.9]
    phases_deg = [0, 30, 45, 60, 90, 120, 150, 180]
    for depth in depths:
        for phase_deg in phases_deg:
            phase = math.radians(phase_deg)
            rate_fn = lambda x, d=depth, p=phase: rate_pdl(x, d, p)
            Finv = build_F_and_Finv(rate_fn)
            lip_empirical = empirical_lip_of_grank(Finv)
            lip_cf = closed_form_lip(rate_fn)
            row = dict(
                modulation_depth=depth,
                phase_deg=phase_deg,
                L_clock_theoretical=round(L_clock, 4),
                lip_grank_grid_empirical=round(lip_empirical, 4),
                lip_grank_closed_form=round(lip_cf, 4),
                ratio_to_L_clock=round(lip_empirical / L_clock, 4),
            )
            rows.append(row)
            print(row)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
