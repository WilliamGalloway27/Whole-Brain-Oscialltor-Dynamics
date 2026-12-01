"""Kuramoto model of globally coupled phase oscillators.

Project 1 of the staged replication. See NOTES.md for the maths.

Three functions are left for you to implement. Their specifications are in the
docstrings and their correctness is pinned down by test_kuramoto.py. The analytic
reference functions at the bottom are already written, so the tests have something
fixed to compare against.
"""

import numpy as np

# --------------------------------------------------------------------------- #
#  Implement these three.
# --------------------------------------------------------------------------- #


def order_parameter(theta):
    """Kuramoto order parameter.

    Computes z = (1/N) * sum_j exp(i * theta_j) and returns its modulus and argument.

    Parameters
    ----------
    theta : ndarray, shape (N,)
        Phases in radians. Not assumed to be wrapped into any particular range.

    Returns
    -------
    r : float
        Modulus of z, in [0, 1]. 1 means all phases identical.
    psi : float
        Argument of z, in (-pi, pi]. The mean phase.

    Notes
    -----
    Two numpy functions make this a one-liner each. Look at np.exp with a complex
    argument, then np.abs and np.angle.
    """
    unit_vectors = np.exp(1j * theta)
    z = np.mean(unit_vectors)
    return np.abs(z), np.angle(z)


def kuramoto_derivative(theta, omega, K):
    """Right-hand side of the Kuramoto equations.

    Returns dtheta/dt for every oscillator:

        dtheta_i/dt = omega_i + K * r * sin(psi - theta_i)

    Use the mean-field form above, NOT the O(N^2) double sum. NOTES.md shows they
    are algebraically identical for all-to-all coupling. Call order_parameter to
    get r and psi.

    Parameters
    ----------
    theta : ndarray, shape (N,)
        Current phases.
    omega : ndarray, shape (N,)
        Natural frequencies.
    K : float
        Global coupling strength.

    Returns
    -------
    dtheta : ndarray, shape (N,)
        Time derivative of each phase.
    """
    r, psi = order_parameter(theta)
    return omega + K * r * np.sin(psi - theta)


def simulate(omega, K, dt=0.01, t_transient=100.0, t_measure=100.0, theta0=None,
             rng=None, return_trace=False):
    """Integrate the Kuramoto model and return the time-averaged order parameter.

    Integrate with fixed-step RK4. Discard the first `t_transient` time units, then
    average r over the following `t_measure` time units.

    RK4 for dy/dt = f(y), step h:
        k1 = f(y)
        k2 = f(y + h*k1/2)
        k3 = f(y + h*k2/2)
        k4 = f(y + h*k3)
        y_next = y + (h/6) * (k1 + 2*k2 + 2*k3 + k4)

    Parameters
    ----------
    omega : ndarray, shape (N,)
        Natural frequencies.
    K : float
        Global coupling strength.
    dt : float
        Integration timestep.
    t_transient : float
        Time discarded before measurement begins.
    t_measure : float
        Length of the measurement window.
    theta0 : ndarray, shape (N,), optional
        Initial phases. If None, draw uniform on [0, 2*pi) using `rng`.
    rng : numpy.random.Generator, optional
        Used only to draw theta0. If None, use np.random.default_rng().
    return_trace : bool
        If True, also return the r value at every measurement step.

    Returns
    -------
    r_mean : float
        Order parameter averaged over the measurement window.
    r_trace : ndarray, optional
        Only if return_trace is True. r at each measurement timestep.

    Notes
    -----
    - You do not need to store the phase history. You need r at each measurement
      step, so accumulate as you go.
    - Phases grow without bound (they are angles, but nothing wraps them). That is
      fine: sin, cos and exp are periodic, so order_parameter and
      kuramoto_derivative are unaffected. Wrapping with np.mod is optional and
      changes nothing physically. Do not be surprised by theta values of 10^3.
    - Use `int(round(t / dt))` for step counts, not `int(t / dt)`, to avoid
      floating-point truncation losing a step.
    """
        # --- setup ---
    rng = np.random.default_rng() if rng is None else rng
    N = len(omega)
    if theta0 is None:
        theta = rng.uniform(0, 2 * np.pi, N)
    else:
        theta = np.array(theta0, dtype=float)

    # --- one RK4 step: takes current phases, returns phases dt later ---
    def step(th):
        k1 = kuramoto_derivative(th, omega, K)
        k2 = kuramoto_derivative(th + dt * k1 / 2, omega, K)
        k3 = kuramoto_derivative(th + dt * k2 / 2, omega, K)
        k4 = kuramoto_derivative(th + dt * k3, omega, K)
        return th + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)

    # --- burn through the transient, discarding everything ---
    for _ in range(int(round(t_transient / dt))):
        theta = step(theta)

    # --- measure: record r at each step, then advance ---
    n_meas = int(round(t_measure / dt))
    trace = np.empty(n_meas)
    for i in range(n_meas):
        trace[i] = order_parameter(theta)[0]
        theta = step(theta)

    r_mean = float(np.mean(trace))
    return (r_mean, trace) if return_trace else r_mean


# --------------------------------------------------------------------------- #
#  Already written: analytic references and a frequency sampler.
# --------------------------------------------------------------------------- #


def critical_coupling_cauchy(gamma):
    """Critical coupling for a Cauchy frequency distribution of HWHM `gamma`.

    K_c = 2 / (pi * g(0)) with g(0) = 1 / (pi * gamma), hence K_c = 2 * gamma.
    """
    return 2.0 * gamma


def mean_field_r(K, gamma):
    """Exact steady-state order parameter for Cauchy-distributed frequencies.

    r(K) = sqrt(1 - K_c / K) for K > K_c, else 0, with K_c = 2 * gamma.
        Exact in the N -> infinity limit. Finite N is unbiased about this value rather
    than offset from it: over 300 random draws at N=100 the mean deviation is
    +0.0007 +/- 0.0023. Individual draws scatter widely (s.d. 0.040 at N=100),
    which is why quantile_cauchy exists.
    """
    K = np.asarray(K, dtype=float)
    K_c = critical_coupling_cauchy(gamma)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.sqrt(np.where(K > K_c, 1.0 - K_c / K, 0.0))
    return r if r.ndim else float(r)


def sample_frequencies_cauchy(N, gamma, rng=None):
    """Draw N natural frequencies from Cauchy(0, gamma).

    Heavy-tailed by construction: expect a handful of extreme outliers that never
    lock. This is physically correct. Do not clip.
    """
    rng = np.random.default_rng() if rng is None else rng
    return gamma * rng.standard_cauchy(N)
