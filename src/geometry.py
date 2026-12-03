"""Terminal strike-location geometry diagnostics (Section 2.1).

Custom implementation (paper Eq. (1) and the local location coordinate
Delta_n, Section 2.1, page 3); this diagnostic geometry is specific to the
paper and has no library equivalent.
"""

from __future__ import annotations

import math

import numpy as np

from .trees import log_terminal_lattice, step_size


def gamma_n(S0: float, K: float, u: float, d: float, n: int) -> float:
    """Real-valued terminal index where the lattice equals the strike:

    gamma_n = (log(K/S0) - n log(d_n)) / ell_n, ell_n = log(u_n/d_n).
    """
    ell = math.log(u / d)
    return (math.log(K / S0) - n * math.log(d)) / ell


def local_location_coordinate(gamma: float, tol: float = 1e-9) -> float:
    """Delta_n = 1 - 2([gamma_n] - gamma_n), with [x] the ceiling function.

    Exact node hits (integer gamma_n) are handled separately: Delta_n = 1.
    `gamma_n` is reconstructed from logarithms of tree jump factors, so an
    exact node hit (as under the GCRR-GC centering condition) may land a few
    ULPs away from the nearest integer; such residuals are treated as exact
    hits rather than as the adjacent sub-interval.
    """
    nearest = round(gamma)
    if abs(gamma - nearest) < tol:
        return 1.0
    ceil_gamma = math.ceil(gamma)
    return 1.0 - 2.0 * (ceil_gamma - gamma)


def strict_exercise_threshold(S0: float, K: float, u: float, d: float, n: int, tol: float = 1e-9) -> int:
    """m_n = min{j : S_{n,j} > K} (Eq. (1)), found on the log-lattice.

    A terminal node reconstructed as exactly S_{n,j} = K (as under the
    GCRR-GC centering condition) must satisfy strict inequality "false", but
    floating-point reconstruction of log S_{n,j} can land a few ULPs on
    either side of log K; nodes within `tol` of the strike are treated as
    exact ties, not as strictly above it.
    """
    log_S = log_terminal_lattice(S0, u, d, n)
    log_K = math.log(K)
    above = np.where(log_S > log_K + tol)[0]
    assert above.size > 0, "no terminal node exceeds the strike; check tree parameters"
    return int(above[0])


def strike_geometry(S0: float, K: float, u: float, d: float, n: int) -> dict:
    """Return gamma_n, Delta_n, m_n, N = floor(n/2), eta = n mod 2, and
    m_n - N for one tree and step count."""
    g = gamma_n(S0, K, u, d, n)
    delta = local_location_coordinate(g)
    m_n = strict_exercise_threshold(S0, K, u, d, n)
    N = n // 2
    eta = n % 2
    return {"gamma_n": g, "Delta_n": delta, "m_n": m_n, "N": N, "eta": eta, "m_n_minus_N": m_n - N}


def centering_residual(S0: float, K: float, u: float, d: float, n: int) -> float:
    """Check K^2 = S_{n,N} S_{n,N+eta} (the (GC) condition) in log space.

    Returns log(K^2) - (log S_{n,N} + log S_{n,N+eta}); should be ~0 for
    GCRR-GC at machine precision.
    """
    log_S = log_terminal_lattice(S0, u, d, n)
    N = n // 2
    eta = n % 2
    return 2.0 * math.log(K) - (log_S[N] + log_S[N + eta])
