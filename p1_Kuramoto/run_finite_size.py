"""Project 1, extension: is the finite-size deviation systematic, or one unlucky draw?

A single sweep (run_sweep.py) shows N=400 falling below the analytic curve near
onset and rising above it at strong coupling. That could be a genuine finite-size
effect, or it could be sampling noise in one particular draw of Cauchy frequencies.
One draw cannot distinguish them.

This repeats the sweep over several independent frequency draws at each N and
reports the mean deviation from theory with its standard error. If the crossover
survives averaging, it is real.

    python run_finite_size.py            # ~7 minutes
    python run_finite_size.py --quick    # ~90 seconds

Writes ../figures/p1_finite_size.png
"""

import argparse
import pathlib
import time

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from kuramoto import (
    critical_coupling_cauchy,
    mean_field_r,
    sample_frequencies_cauchy,
    simulate,
)

BLUE, VERMILLION, GREEN = "#0072B2", "#D55E00", "#009E73"
INK, MUTED = "#1a1a1a", "#8a8a8a"

GAMMA = 1.0


def sweep_repeats(N, k_ratios, n_seeds, gamma, **sim_kwargs):
    """Return array (n_seeds, len(k_ratios)) of measured r.

    Each seed is an independent draw of natural frequencies AND of initial phases,
    so the spread across seeds is the full finite-size sampling variability.
    """
    K_c = critical_coupling_cauchy(gamma)
    out = np.empty((n_seeds, len(k_ratios)))

    for s in range(n_seeds):
        t0 = time.time()
        rng = np.random.default_rng(1000 + s)          # reproducible, independent
        omega = sample_frequencies_cauchy(N, gamma=gamma, rng=rng)
        for i, ratio in enumerate(k_ratios):
            out[s, i] = simulate(omega, K=ratio * K_c, rng=rng, **sim_kwargs)
        print(f"  N={N:5d}  seed {s + 1}/{n_seeds}   ({time.time() - t0:.1f}s)", flush=True)

    return out


def main(quick=False):
    K_c = critical_coupling_cauchy(GAMMA)
    sizes = [(100, GREEN), (400, BLUE), (1600, VERMILLION)]

    if quick:
        k_ratios = np.linspace(1.2, 3.5, 6)
        n_seeds = 3
        sim_kwargs = dict(dt=0.01, t_transient=30.0, t_measure=30.0)
    else:
        k_ratios = np.linspace(1.2, 3.5, 10)
        n_seeds = 6
        sim_kwargs = dict(dt=0.01, t_transient=120.0, t_measure=60.0)

    theory = mean_field_r(k_ratios * K_c, GAMMA)

    results = {}
    for N, _ in sizes:
        print(f"N = {N}")
        results[N] = sweep_repeats(N, k_ratios, n_seeds, GAMMA, **sim_kwargs)

    # ---------------------------------------------------------------- figure
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.2))

    fine = np.linspace(1.0, 3.6, 300)
    axA.plot(fine, mean_field_r(fine * K_c, GAMMA), color=INK, lw=2, ls="--",
             zorder=1, label=r"theory  $\sqrt{1 - K_c/K}$")

    for N, colour in sizes:
        mean = results[N].mean(axis=0)
        sem = results[N].std(axis=0, ddof=1) / np.sqrt(n_seeds)

        axA.errorbar(k_ratios, mean, yerr=sem, fmt="o", ms=7, color=colour,
                     capsize=3, lw=1.5, markeredgecolor="white",
                     markeredgewidth=1.2, zorder=3, label=f"N = {N}")

        # Panel B: the question -- does the deviation differ from zero?
        axB.errorbar(k_ratios, mean - theory, yerr=sem, fmt="o-", ms=7,
                     color=colour, capsize=3, lw=1.5, markeredgecolor="white",
                     markeredgewidth=1.2, label=f"N = {N}")

    axA.set_xlabel(r"coupling  $K / K_c$")
    axA.set_ylabel(r"order parameter  $r$")
    axA.set_title("Above onset, averaged over draws", loc="left", fontsize=12)
    axA.legend(frameon=False, loc="lower right", fontsize=9)

    axB.axhline(0, color=INK, lw=1.5, ls="--", zorder=1)
    axB.set_xlabel(r"coupling  $K / K_c$")
    axB.set_ylabel(r"$r_{\mathrm{measured}} - r_{\mathrm{theory}}$")
    axB.set_title(f"Deviation from theory (mean $\\pm$ s.e.m., {n_seeds} draws)",
                  loc="left", fontsize=12)
    axB.legend(frameon=False, fontsize=9)

    for ax in (axA, axB):
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(MUTED)
        ax.tick_params(colors=MUTED, labelcolor=INK)
        ax.grid(axis="y", color=MUTED, alpha=0.18, lw=0.8)
        ax.set_axisbelow(True)

    fig.tight_layout()
    out = pathlib.Path(__file__).resolve().parent.parent / "figures"
    out.mkdir(exist_ok=True)
    path = out / "p1_finite_size.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    print(f"\nwrote {path}")

    # --------------------------------------------------------------- verdict
    print(f"\nDeviation from theory, mean +/- s.e.m. over {n_seeds} draws")
    print("(a deviation is only believable if it exceeds ~2 s.e.m.)\n")
    header = f"{'K/K_c':>7}"
    for N, _ in sizes:
        header += f" {'N=' + str(N):>20}"
    print(header)
    for i, ratio in enumerate(k_ratios):
        row = f"{ratio:>7.2f}"
        for N, _ in sizes:
            mean = results[N][:, i].mean()
            sem = results[N][:, i].std(ddof=1) / np.sqrt(n_seeds)
            d = mean - theory[i]
            flag = "*" if abs(d) > 2 * sem else " "
            row += f"  {d:>+8.4f} +/-{sem:>6.4f}{flag}"
        print(row)
    print("\n* = deviation exceeds 2 s.e.m.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    main(**vars(ap.parse_args()))
