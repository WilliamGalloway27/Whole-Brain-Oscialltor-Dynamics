# Project 1 — The Kuramoto model

## The model

N phase oscillators, each with its own natural frequency, coupled all-to-all:

    dθ_i/dt = ω_i + (K/N) Σ_j sin(θ_j − θ_i)

- θ_i is a phase (an angle), not a position. The state of oscillator i is one number.
- ω_i is its natural frequency, drawn from a distribution g(ω).
- K ≥ 0 is the global coupling strength. This is the control parameter we sweep.
- The 1/N keeps the coupling term finite as N grows.

The sine coupling pulls each oscillator towards the others: if θ_j is ahead of θ_i,
sin(θ_j − θ_i) > 0 and i speeds up. Spread in ω fights this. The competition between
the two is the whole story.

## The order parameter

Define a complex number by treating each oscillator as a unit vector in the plane and
averaging:

    z = r·e^{iψ} = (1/N) Σ_j e^{iθ_j}

- r ∈ [0, 1] is the **modulus** — how aligned the oscillators are.
  r = 1: all phases identical. r ≈ 0: phases scattered around the circle.
- ψ is the **mean phase** — where the cluster is pointing.

r is the thing we measure. It is the order parameter of a phase transition.

### Finite-size floor

For N incoherent oscillators, phases are effectively random, so z is a sum of N random
unit vectors divided by N — a 2D random walk. Its typical magnitude is ~1/√N, not 0.
So measured r never reaches zero. With N = 1000 expect r ≈ 0.03 in the incoherent state.
**Do not interpret that floor as partial synchronisation.** It is a finite-size artefact,
and checking that it scales as 1/√N is a good sanity test.

## The mean-field form is exact here

Expand the coupling sum:

    Σ_j sin(θ_j − θ_i) = Σ_j [sin θ_j cos θ_i − cos θ_j sin θ_i]
                       = cos θ_i Σ_j sin θ_j − sin θ_i Σ_j cos θ_j

and Σ_j sin θ_j = N·r·sin ψ, Σ_j cos θ_j = N·r·cos ψ, so

    (K/N) Σ_j sin(θ_j − θ_i) = K·r·[sin ψ cos θ_i − cos ψ sin θ_i]
                             = K·r·sin(ψ − θ_i)

giving

    dθ_i/dt = ω_i + K·r·sin(ψ − θ_i)

Two things follow.

1. **Numerically this matters.** The naive double sum is O(N²) per timestep. Computing
   z once and using the second form is O(N). At N = 2000 that is a 2000× saving. Use it.

2. **Conceptually, each oscillator is coupled only to the mean field (r, ψ).** For
   all-to-all coupling this is not an approximation — it is algebraically identical.
   (For the structured networks of project 3, it stops being exact, and that is exactly
   where network topology starts to matter.)

## The analytic result we must reproduce

Kuramoto's self-consistency argument: assume a steady state with constant r, move to the
frame where ψ = 0. Oscillators with |ω_i| < K·r lock to the mean field at
sin θ_i = ω_i/(K·r); the rest drift. Summing the locked contributions,

    r = K·r ∫_{−π/2}^{+π/2} cos²θ · g(K·r·sin θ) dθ

Take r → 0⁺ (the onset) and the integral becomes g(0)∫cos²θ dθ = g(0)·π/2, so

    **K_c = 2 / (π · g(0))**

For a **Cauchy (Lorentzian)** distribution with half-width-at-half-maximum γ, centred at 0,

    g(ω) = (1/π) · γ / (ω² + γ²)    so    g(0) = 1/(πγ)

    **K_c = 2γ**

and for Cauchy the self-consistency integral solves exactly for all K, not just at onset:

    **r(K) = √(1 − K_c/K)   for K > K_c,    r = 0 for K ≤ K_c**

This is the target. A plot of r against K that "looks like a phase transition" proves
nothing. Matching √(1 − 2γ/K) quantitatively is the result.

## Why Cauchy rather than Gaussian

Cauchy gives a closed form for r at every K. Gaussian only gives the onset
(K_c = 2/(π g(0)) = σ·2√(2π)/π ≈ 1.5958·σ), with r above onset requiring numerics.
Use Cauchy so you have a curve to test against, not a single point.

Caveat: Cauchy has heavy tails and no finite variance. A draw of 2000 frequencies will
contain a few enormous outliers. Those oscillators never lock at any realistic K. This
is correct behaviour, not a bug — do not clip the distribution.

## Numerical plan

1. Draw ω from Cauchy(0, γ). Draw θ(0) uniform on [0, 2π).
2. Integrate with fixed-step RK4 (the system is smooth and non-stiff; no noise, so no
   Euler-Maruyama needed). dt = 0.01 with γ = 1 is comfortable.
3. Discard a transient, then **time-average r** over a window. r fluctuates; a single
   final-timestep value is noise.
4. Sweep K from 0 to ~4·K_c and overlay the analytic curve.

### Choosing the transient

Near K_c the relaxation time diverges (critical slowing down). A transient long enough
at K = 3·K_c will be far too short at K = 1.05·K_c. Either use a generous transient
everywhere, or check convergence by comparing the average over the first and second
halves of your averaging window. If they disagree, you have not equilibrated.

## Success criteria

- [ ] r = 1 for identical phases; r ~ 1/√N for random phases, verified at two values of N
- [ ] Measured r(K) matches √(1 − K_c/K) to within 0.05 for 1.5 ≤ K/K_c ≤ 4
- [ ] Measured onset within ~10% of K_c = 2γ
- [ ] Integrator verified against a halved timestep (result unchanged to 3 dp)
