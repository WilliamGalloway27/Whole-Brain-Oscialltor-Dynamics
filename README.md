# Quantum-Like Whole-Brain Dynamics — a staged replication

Replication target: **Deco, Sanz Perl, Greenstein, Chandaria, Scholes & Kringelbach (2025),
"Quantum-like dynamics in the human brain", bioRxiv 10.1101/2025.10.02.680057.**

The companion *Perspective* (Deco et al. 2026, *Advanced Science* 13:e77103,
doi:10.1002/advs.77103) frames the idea but is not a primary study; it is cited here
as framing, not as the thing being replicated.

## What the target model is

Not one oscillator per brain region. Each of N regions contains a local directed
k-regular graph of n = 40 Stuart-Landau oscillators; regions are coupled through an
empirical structural connectome C. Total nodes M = N * n.

- Local edges pruned with probability `p_local` (0.2 -> quantum-like, 0.8 -> not).
- Inter-region edges made with probability `p_inter` = 0.1, weighted by C_ij.
- The quantum-like measure is the **spectral gap** of the connectivity matrix.
- Model FC comes from a **linear noise approximation**: build the Jacobian J (2M x 2M),
  solve a Lyapunov equation for the stationary covariance K, average the real-part
  block within regions. No long stochastic integration required for the fit.
- Single free parameter G, fitted by minimising elementwise squared error against
  empirical FC (Pearson correlation of regional BOLD).
- Standard Hopf settings: omega_j from each region's narrowband BOLD peak frequency
  (0.008-0.08 Hz), working point just below the bifurcation, a_j = -0.02.

## Staged projects

| # | Project | Status |
|---|---------|--------|
| 1 | Kuramoto: synchronisation onset, order parameter, coupling sweep 
| 2 | Single Stuart-Landau through the supercritical Hopf bifurcation | not started |
| 3 | Networks of coupled SL oscillators on graph topologies (incl. k-regular + pruning) | not started |
| 4 | Linear noise approximation: Jacobian, Lyapunov solve, covariance -> FC | not started |
| 5 | Connectome eigenspectra: spectral gap, eigenvector localisation (MICA-MICs) | not started |
| 6 | Whole-brain Hopf model fitted to empirical FC; nested two-level version as stretch | not started |

Each project is a standalone result with its own notes and tests.

## Data

MICA-MICs (Royer et al. 2022, *Sci Data* 9:569, doi:10.1038/s41597-022-01682-y).
50 healthy adults. Pre-computed structural connectomes (streamline counts + edge
lengths), functional connectomes, geodesic distance matrices, and parcellated
timeseries, as .txt, across 18 cortical parcellations from ~70 to 1000 nodes.
Available at https://portal.conp.ca and https://osf.io/j532r/

Parcellation for project 6: **Desikan-Killiany (~68-82 nodes)**. This is a hard
compute constraint, not a preference -- see `p4_lna/NOTES.md`.

## Conventions

- Directories are `pN_name`, not `N_name`, because a module cannot start with a digit.
- Every project has `NOTES.md` (the maths), an implementation, and `test_*.py`.
- Tests encode the analytic result the numerics must reproduce. Tests passing is the
  success criterion, not a plot that looks plausible.

PROJECT 1

Kuramoto Model - coupled phase oscillators, synchronisation transition and order parameter.
reduced N oscillators to a single phase, each with a natural frequency, coupled to all: dθ_i/dt = ω_i + (K/N) Σ_j sin(θ_j − θ_i)
coupling pulled each oscillator towards the others, the natural frequencies pulled them apart. The winner is set by 'K' 
collective behaviour measured by the order parameter, formed by treating oscillators as a unit vector in the plane and averaging. 
z = r·e^{iψ} = (1/N) Σ_j e^{iθ_j}
r = 1 means every phase is identical. r = 0 means they are scattered. 
then validated against a Cauchy distribution of half width γ, the steady state order parameter has a closed form: K_c = 2γ        r(K) = √(1 − K_c/K) for K > K_c, else 0
the first sweep showed measured values that did not sit exactly on the analytic curve, and most of the time spent on this project was working out why this was the case.
N = 400 deviated systematically, repeating the sweep across independent frequency draws removed the pattern.
a 1/N finite-size term plus a constant offset. fitting that model across three values of N gave plausible parameters. It seemingly overfit, the three noisy points cannot distinguish A/N from A/√N, and both fit within one standard error. 
doubling the transient did not change the results.
fix was not more seeds but a different experiment. sampled the Cauchy at N evenly
spaced quantiles, γ·tan(π(q − ½)) at q = (j+½)/N, rather than drawing at random.
empirical distribution then matches the target exactly - sampling noise gone by
construction.

deviation at N = 800 then +0.00003, reproduces theory to 5 dp. rules out all three
hypotheses at once, plus RK4 error and averaging bias.

figures: ../figures/p1_kuramoto_sweep.png  (coupling sweep + r(t) traces)
         ../figures/p1_scaling.png         (random vs quantile sampling)

run: python -m pytest test_kuramoto.py -v   (14 tests, ~2 min)
     python run_sweep.py                    (~3 min, --quick for faster)
     python run_scaling.py                  (~3 min)