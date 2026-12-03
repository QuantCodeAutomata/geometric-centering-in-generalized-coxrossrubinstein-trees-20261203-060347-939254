"""Theoretical phase-wise asymptotic coefficients (Theorem 3.2, Corollary 3.3,
Appendix A.3) and the half-node digital phase gap (Section 4).

Custom implementation (paper Eq. (8) and Appendix A.3); these closed-form
asymptotic coefficients are specific to the GCRR-GC expansion and have no
library equivalent.
"""

from __future__ import annotations

import math

from .black_scholes import d1_d2, phi


def rho_b_rho_s(S0: float, K: float, r: float, sigma: float, T: float) -> tuple[float, float]:
    """Numeraire correction terms rho_B, rho_S (Appendix A.3):

    R = rT, s = sigma sqrt(T), x = log(K/S0), b = R - x,
    E = x^2/(2 s^2) + s^2/6,
    rho_B = (1/s)[(b^2 - x^2)/2 - s^4/24 - (b - s^2/2) E],
    rho_S = (1/s)[(x^2 - b^2)/2 + s^4/24 - (b + s^2/2) E].
    """
    R = r * T
    s = sigma * math.sqrt(T)
    x = math.log(K / S0)
    b = R - x
    E = x ** 2 / (2.0 * s ** 2) + s ** 2 / 6.0
    rho_B = (1.0 / s) * ((b ** 2 - x ** 2) / 2.0 - s ** 4 / 24.0 - (b - s ** 2 / 2.0) * E)
    rho_S = (1.0 / s) * ((x ** 2 - b ** 2) / 2.0 + s ** 4 / 24.0 - (b + s ** 2 / 2.0) * E)
    return rho_B, rho_S


def phase_coefficient(eta: int, S0: float, K: float, r: float, sigma: float, T: float) -> float:
    """Theoretical phase-wise leading coefficient A_eta (Theorem 3.2, Eq. (8)):

    A_eta = S0 phi(d1) [rho_S - rho_B + (d1^3 - d2^3)/4 + (2 eta - 1)(d1 - d2)/4].
    """
    assert eta in (0, 1)
    d1, d2 = d1_d2(S0, K, r, sigma, T)
    rho_B, rho_S = rho_b_rho_s(S0, K, r, sigma, T)
    bracket = (rho_S - rho_B) + (d1 ** 3 - d2 ** 3) / 4.0 + (2 * eta - 1) * (d1 - d2) / 4.0
    return S0 * phi(d1) * bracket


def phase_gap(S0: float, K: float, r: float, sigma: float, T: float) -> float:
    """Theoretical phase gap Delta A = A_1 - A_0 (Corollary 3.3):

    Delta A = (1/2) S0 phi(d1) sigma sqrt(T) = (1/2) K e^{-rT} phi(d2) sigma sqrt(T).
    """
    d1, _ = d1_d2(S0, K, r, sigma, T)
    return 0.5 * S0 * phi(d1) * sigma * math.sqrt(T)


def digital_half_node_phase_gap(S0: float, K: float, r: float, sigma: float, T: float) -> float:
    """Half-node digital phase gap (Section 4, Online Appendix C.3):

    A_1^{D,hn} - A_0^{D,hn} = (1/2) d2 e^{-rT} phi(d2).
    """
    _, d2 = d1_d2(S0, K, r, sigma, T)
    return 0.5 * d2 * math.exp(-r * T) * phi(d2)


def digital_even_phase_leading_coefficient(S0: float, K: float, r: float, sigma: float, T: float) -> float:
    """Leading O(n^{-1/2}) even-phase strict-digital coefficient
    (Online Appendix OA.1): -e^{-rT} phi(d2).
    """
    _, d2 = d1_d2(S0, K, r, sigma, T)
    return -math.exp(-r * T) * phi(d2)
