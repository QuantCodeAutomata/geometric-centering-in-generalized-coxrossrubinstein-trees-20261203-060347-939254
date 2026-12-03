"""Richardson extrapolation and phase adjustment for GCRR-GC European calls
(Section 3.3, Table 3).

Custom implementation (paper Section 3.3): same-phase extrapolation uses two
counts of equal parity (n and n+2) and achieves O(n^-2); naive adjacent-count
extrapolation (n and n+1) mixes the two phase constants A_0 and A_1 and
converges to the nonzero phase gap Delta A instead of zero; the phase
adjustment C_n^PA = C_n - eta * Delta A / n removes this bias before adjacent
extrapolation. No installed library implements phase-aware Richardson
extrapolation for binomial trees.
"""

from __future__ import annotations

import mpmath as mp


def same_phase_richardson(C_n: "mp.mpf", C_n2: "mp.mpf", n: int) -> "mp.mpf":
    """Same-phase Richardson extrapolation using n and n+2 (same parity):

    [(n+2) C_{n+2} - n C_n] / 2.
    """
    n_mp = mp.mpf(n)
    return ((n_mp + 2) * C_n2 - n_mp * C_n) / 2


def adjacent_richardson(C_n: "mp.mpf", C_n1: "mp.mpf", n: int) -> "mp.mpf":
    """Naive adjacent-count Richardson extrapolation using n and n+1:

    (n+1) C_{n+1} - n C_n (not divided by 2; Section 3.3).
    """
    n_mp = mp.mpf(n)
    return (n_mp + 1) * C_n1 - n_mp * C_n


def phase_adjusted_price(C: "mp.mpf", n: int, eta: int, delta_a: "mp.mpf") -> "mp.mpf":
    """Phase-adjusted price C_n^PA = C_{N,eta} - eta * Delta A / n (Section 3.3).

    No adjustment (eta=0, even n); subtract Delta A / n for odd n (eta=1).
    """
    assert eta in (0, 1)
    if eta == 0:
        return C
    return C - delta_a / mp.mpf(n)


def adjacent_phase_adjusted_richardson(
    C_n: "mp.mpf", C_n1: "mp.mpf", n: int, delta_a: "mp.mpf"
) -> "mp.mpf":
    """Adjacent-count Richardson extrapolation applied to phase-adjusted
    prices: (n+1) C_{n+1}^PA - n C_n^PA (Section 3.3).
    """
    C_n_pa = phase_adjusted_price(C_n, n, 0, delta_a)
    C_n1_pa = phase_adjusted_price(C_n1, n + 1, 1, delta_a)
    return adjacent_richardson(C_n_pa, C_n1_pa, n)
