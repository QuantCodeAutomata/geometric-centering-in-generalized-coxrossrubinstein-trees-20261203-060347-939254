"""Strict and half-node digital option pricing (Section 4).

Custom implementation (paper Proposition 3.1 and Section 4); the binomial
upper-tail survival function and the half-node boundary correction are
specific to this paper's parity-free geometric-center construction.
"""

from __future__ import annotations

import math

from scipy.stats import binom


def binomial_upper_tail(n_total: int, N: int, eta: int, p: float) -> float:
    """Psi_{N,eta}(p) = sum_{j=N+1}^{2N+eta} C(2N+eta, j) p^j (1-p)^{2N+eta-j}.

    `n_total` must equal 2*N + eta (the total terminal step count n). Evaluated
    via `scipy.stats.binom.sf`, whose log-space implementation avoids the
    overflow/underflow of direct `comb(n, j) * p**j * (1-p)**(n-j)` products
    for large n (e.g. n = 5000 in Table 2's WAND panel).
    """
    assert n_total == 2 * N + eta
    return float(binom.sf(N, n_total, p))


def strict_digital_price(r: float, T: float, n: int, p_B: float) -> float:
    """Strict digital price D^str_{N,eta} = e^{-rT} Psi_{N,eta}(p_n^B)
    (Section 4): the payoff excludes the terminal atom at S_T = K.
    """
    N = n // 2
    eta = n % 2
    psi = binomial_upper_tail(n, N, eta, p_B)
    return math.exp(-r * T) * psi


def half_node_upper_tail(n_total: int, N: int, eta: int, p: float) -> float:
    """Half-node corrected tail (Section 4, Eq. (12) context):

    Psi^hn_{N,eta}(p) = Psi_{N,eta}(p) + (1-eta)/2 * C(2N,N) p^N (1-p)^N.

    The correction is zero for odd n (eta=1): no equality atom exists.
    """
    psi = binomial_upper_tail(n_total, N, eta, p)
    if eta == 0:
        atom = float(binom.pmf(N, 2 * N, p))
        psi += 0.5 * atom
    return psi


def half_node_digital_price(r: float, T: float, n: int, p_B: float) -> float:
    """Half-node corrected digital price D^hn_{N,eta} = e^{-rT} Psi^hn_{N,eta}(p_n^B)."""
    N = n // 2
    eta = n % 2
    psi = half_node_upper_tail(n, N, eta, p_B)
    return math.exp(-r * T) * psi
