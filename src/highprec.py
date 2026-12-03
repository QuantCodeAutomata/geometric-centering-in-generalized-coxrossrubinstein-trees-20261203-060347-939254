"""High-precision (mpmath, 40 decimal digits) GCRR-GC pricing.

Implements the GCRR-GC tree parameterization (Proposition 2.1, Section 2.2)
and the exact two-tail European call price of Proposition 3.1 using mpmath
arbitrary-precision arithmetic, as required by Section 5.1 for Table 2
("tree parameters, binomial probabilities, and option prices computed using
40-digit arithmetic in mpmath") and Table 3 (Richardson extrapolation, Section
3.3, where naive extrapolation amplifies rounding error by a factor of order n).

Custom implementation (paper Proposition 3.1, Proposition 2.1); no installed
library provides the generalized reciprocal-stretch CRR tree, its geometric
centering condition, or the exact two-tail binomial representation of the
European call price.
"""

from __future__ import annotations

from dataclasses import dataclass

import mpmath as mp


@dataclass(frozen=True)
class HighPrecTreeParams:
    """GCRR-GC tree quantities at mpmath precision."""

    u: "mp.mpf"
    d: "mp.mpf"
    p_B: "mp.mpf"  # bond-numeraire (money-market) risk-neutral probability
    p_S: "mp.mpf"  # stock-numeraire risk-neutral probability
    lam: "mp.mpf"


def gcrr_gc_params_hp(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> HighPrecTreeParams:
    """GCRR-GC tree parameters at the working mpmath precision (mp.dps set by
    the caller, Section 5.1: mp.dps = 40).

    kappa_n = 2 log(K/S0) / (sigma sqrt(n T)),
    lambda_n = (kappa_n + sqrt(kappa_n^2 + 4)) / 2,
    u_n = exp(lambda_n sigma sqrt(T/n)), d_n = exp(-lambda_n^{-1} sigma sqrt(T/n)),
    h = T/n, p_n^B = (e^{rh} - d_n) / (u_n - d_n), p_n^S = p_n^B u_n e^{-rh}
    (stock-numeraire probability, Section 3.1, Proposition 3.1 context).
    """
    S0, K, r, sigma, T = mp.mpf(S0), mp.mpf(K), mp.mpf(r), mp.mpf(sigma), mp.mpf(T)
    n_mp = mp.mpf(n)
    h = T / n_mp
    kappa_n = 2 * mp.log(K / S0) / (sigma * mp.sqrt(n_mp * T))
    lam = (kappa_n + mp.sqrt(kappa_n ** 2 + 4)) / 2
    u = mp.e ** (lam * sigma * mp.sqrt(h))
    d = mp.e ** (-sigma * mp.sqrt(h) / lam)
    p_B = (mp.e ** (r * h) - d) / (u - d)
    p_S = p_B * u * mp.e ** (-r * h)
    return HighPrecTreeParams(u=u, d=d, p_B=p_B, p_S=p_S, lam=lam)


def binomial_upper_tail_hp(n_total: int, N: int, eta: int, p: "mp.mpf") -> "mp.mpf":
    """Psi_{N,eta}(p) = sum_{j=N+1}^{2N+eta} C(2N+eta,j) p^j (1-p)^{2N+eta-j}
    (Proposition 3.1), evaluated at mpmath precision by direct summation.
    """
    assert n_total == 2 * N + eta
    total = mp.mpf(0)
    for j in range(N + 1, n_total + 1):
        total += mp.binomial(n_total, j) * p ** j * (1 - p) ** (n_total - j)
    return total


def gcrr_gc_call_price_hp(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> "mp.mpf":
    """Exact two-tail GCRR-GC European call price (Proposition 3.1):

    C_{N,eta} = S0 Psi_{N,eta}(p_n^S) - K e^{-rT} Psi_{N,eta}(p_n^B),
    N = floor(n/2), eta = n mod 2.
    """
    params = gcrr_gc_params_hp(S0, K, r, sigma, T, n)
    N, eta = n // 2, n % 2
    S0m, K_m, r_m, T_m = mp.mpf(S0), mp.mpf(K), mp.mpf(r), mp.mpf(T)
    psi_S = binomial_upper_tail_hp(n, N, eta, params.p_S)
    psi_B = binomial_upper_tail_hp(n, N, eta, params.p_B)
    return S0m * psi_S - K_m * mp.e ** (-r_m * T_m) * psi_B


def bs_call_price_hp(S0: float, K: float, r: float, sigma: float, T: float) -> "mp.mpf":
    """Black-Scholes call price at mpmath precision, C_BS = S0 Phi(d1) - K e^{-rT} Phi(d2)."""
    S0, K, r, sigma, T = mp.mpf(S0), mp.mpf(K), mp.mpf(r), mp.mpf(sigma), mp.mpf(T)
    s = sigma * mp.sqrt(T)
    d1 = (mp.log(S0 / K) + (r + sigma ** 2 / 2) * T) / s
    d2 = d1 - s
    return S0 * mp.ncdf(d1) - K * mp.e ** (-r * T) * mp.ncdf(d2)


def d1_hp(S0: float, K: float, r: float, sigma: float, T: float) -> "mp.mpf":
    """d1 at mpmath precision, used by the phase-gap formula in Table 3."""
    S0, K, r, sigma, T = mp.mpf(S0), mp.mpf(K), mp.mpf(r), mp.mpf(sigma), mp.mpf(T)
    s = sigma * mp.sqrt(T)
    return (mp.log(S0 / K) + (r + sigma ** 2 / 2) * T) / s


def phase_gap_hp(S0: float, K: float, r: float, sigma: float, T: float) -> "mp.mpf":
    """High-precision phase gap Delta A = (1/2) S0 phi(d1) sigma sqrt(T) (Corollary 3.3)."""
    S0, sigma, T = mp.mpf(S0), mp.mpf(sigma), mp.mpf(T)
    d1 = d1_hp(S0, K, r, sigma, T)
    return mp.mpf("0.5") * S0 * mp.npdf(d1) * sigma * mp.sqrt(T)
