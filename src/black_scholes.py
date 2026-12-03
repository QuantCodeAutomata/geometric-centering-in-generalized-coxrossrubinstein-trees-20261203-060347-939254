"""Black-Scholes European call and digital reference prices.

Formulas follow the paper's Section 5.1 and Section 4 notation:
d1 = (log(S0/K) + (r + sigma^2/2) T) / (sigma sqrt(T)), d2 = d1 - sigma sqrt(T).
"""

from __future__ import annotations

import math

from scipy.stats import norm


def d1_d2(S0: float, K: float, r: float, sigma: float, T: float) -> tuple[float, float]:
    """Return the Black-Scholes (d1, d2) pair.

    Parameters
    ----------
    S0, K, r, sigma, T : spot, strike, risk-free rate, volatility, maturity.
    """
    assert S0 > 0 and K > 0 and sigma > 0 and T > 0, "S0, K, sigma, T must be positive"
    s = sigma * math.sqrt(T)
    d1 = (math.log(S0 / K) + (r + 0.5 * sigma ** 2) * T) / s
    d2 = d1 - s
    return d1, d2


def bs_call_price(S0: float, K: float, r: float, sigma: float, T: float) -> float:
    """Black-Scholes European call price C_BS = S0 Phi(d1) - K e^{-rT} Phi(d2)."""
    d1, d2 = d1_d2(S0, K, r, sigma, T)
    return S0 * norm.cdf(d1) - K * math.exp(-r * T) * norm.cdf(d2)


def bs_digital_price(S0: float, K: float, r: float, sigma: float, T: float) -> float:
    """Cash-or-nothing digital price D_BS = e^{-rT} Phi(d2) (Section 4)."""
    _, d2 = d1_d2(S0, K, r, sigma, T)
    return math.exp(-r * T) * norm.cdf(d2)


def phi(x: float) -> float:
    """Standard normal density, used for phase-gap and digital coefficients."""
    return norm.pdf(x)
