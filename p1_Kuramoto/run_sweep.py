"""Project 1 deliverable: the coupling sweep.

Sweeps the global coupling K and measures the steady-state order parameter r,
then overlays Kuramoto's closed-form result r = sqrt(1 - K_c/K) for Cauchy-
distributed natural frequencies.

Run from inside p1_kuramoto:

    python run_sweep.py            # ~3 minutes
    python run_sweep.py --quick    # ~40 seconds, coarser

Writes ../figures/p1_kuramoto_sweep.png
"""

import argparse
import pathlib
import time

import matplotlib
import numpy as np

matplotlib.use("Agg")  # write files without needing a display
import matplotlib.pyplot as plt

from kuramoto import (
    critical_coupling_cauchy,
    mean_field_r,
    sample_frequencies_cauchy,
    simulate,
)

# Okabe-Ito: designed for colour-vision deficiency, standard in scientific figures.
BLUE, VERMILLION, GREEN = "#0072B2", "#D55E00", "#009E73"
INK, MUTED = "#1a1a1a", "#8a8a8a"

GAMMA = 1.0  # HWHM of the Cauchy frequency distribution


def sweep(N, k_ratios, gamma, seed, **sim_kwargs):
    """Measure r at each coupling strength, for one population size."""
    K_c = critical_coupling_cauchy(gamma)
    rng = np.random.default_rng(seed)
    omega = sample_frequencies_cauchy(N, gamma=gamma, rng=rng)

    measured = np.empty(len(k_ratios))
    for i, ratio in enumerate(k_ratios):
        t0 = time.time()
        measured[i] = simulate(omega, K=ratio * K_c, rng=rng, **sim_kwargs)
        print(
            f"  N={N:5d}  K/K_c={ratio:5.2f}  r={measured[i]:.4f}"
            f"   ({time.time() - t0:.1f}s)",
            flush=True,
        )
    return measured


def main(quick=False):
    K_c = critical_coupling_cauchy(GAMMA)

    if quick:
        sizes = [(400, BLUE), (1600, VERMILLION)]
        k_ratios = np.linspace(0.2, 3.5, 10)
        sim_kwargs = dict(dt=0.01, t_transient=40.0, t_measure=40.0)
    else:
        sizes = [(400, BLUE), (1600, VERMILLION)]
        k_ratios = np.linspace(0.2, 3.5, 18)
        sim_kwargs = dict(dt=0.01, t_transient=80.0, t_measure=80.0)

    print("Panel A: coupling sweep")
    results = {}
    for N, _ in sizes:
        results[N] = sweep(N, k_ratios, GAMMA, seed=42, **sim_kwargs)

    print("Panel B: order-parameter traces")
    trace_ratios = [0.5, 1.0, 2.0]
    traces = {}
    rng = np.random.default_rng(7)
    omega_tr = sample_frequencies_cauchy(1000, gamma=GAMMA, rng=rng)
    for ratio in trace_ratios:
        _, tr = simulate(
            omega_tr, K=ratio * K_c, dt=0.01, t_transient=60.0,
            t_measure=60.0, rng=rng, return_trace=True,
        )
        traces[ratio] = tr
        print(f"  K/K_c={ratio:4.1f}  mean r={tr.mean():.4f}  sd={tr.std():.4f}", flush=True)

    # ---------------------------------------------------------------- figure
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.2))

    # Panel A -- measured vs theory
    fine = np.linspace(0.2, 3.5, 400)
    axA.plot(
        fine, mean_field_r(fine * K_c, GAMMA),
        color=INK, lw=2, ls="--", zorder=1,
        label=r"theory  $\sqrt{1 - K_c/K}$",
    )
    for N, colour in sizes:
        axA.plot(
            k_ratios, results[N], "o", ms=8, color=colour, zorder=3,
            markeredgecolor="white", markeredgewidth=1.5, label=f"measured, N = {N}",
        )
    axA.axvline(1.0, color=MUTED, lw=1, ls=":", zorder=0)
    axA.text(1.04, 0.93, r"$K_c = 2\gamma$", color=MUTED, fontsize=10)

    axA.set_xlabel(r"coupling  $K / K_c$")
    axA.set_ylabel(r"order parameter  $r$")
    axA.set_title("Synchronisation onset", loc="left", fontsize=12)
    axA.set_ylim(-0.03, 1.0)
    axA.legend(frameon=False, loc="lower right", fontsize=9)

    # Panel B -- traces
    t = np.arange(len(traces[trace_ratios[0]])) * 0.01
    for ratio, colour in zip(trace_ratios, (BLUE, GREEN, VERMILLION)):
        axB.plot(t, traces[ratio], lw=1.2, color=colour, label=rf"$K/K_c = {ratio}$")
    axB.set_xlabel("time")
    axB.set_ylabel(r"$r(t)$")
    axB.set_title("Fluctuations about the mean", loc="left", fontsize=12)
    axB.set_ylim(-0.03, 1.0)
    axB.legend(frameon=False, loc="center right", fontsize=9)

    for ax in (axA, axB):
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(MUTED)
        ax.tick_params(colors=MUTED, labelcolor=INK)
        ax.grid(axis="y", color=MUTED, alpha=0.18, lw=0.8)
        ax.set_axisbelow(True)

    fig.tight_layout()

    out = pathlib.Path(__file__).resolve().parent.parent / "figures"
    out.mkdir(exist_ok=True)
    path = out / "p1_kuramoto_sweep.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    print(f"\nwrote {path}")

    # ------------------------------------------------- quantitative agreement
    print("\nAgreement above onset:")
    print(f"{'K/K_c':>7} {'N=400':>9} {'N=1600':>9} {'theory':>9}")
    for i, ratio in enumerate(k_ratios):
        if ratio > 1.2:
            th = mean_field_r(ratio * K_c, GAMMA)
            print(f"{ratio:>7.2f} {results[400][i]:>9.4f} "
                  f"{results[1600][i]:>9.4f} {th:>9.4f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="coarser and faster")
    main(**vars(ap.parse_args()))
