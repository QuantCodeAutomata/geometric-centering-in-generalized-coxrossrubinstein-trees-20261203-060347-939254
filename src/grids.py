"""Shared step-count grid utilities for Figures 1, 2, 3, OA.1 and OA.2.

Custom implementation (paper Section 5.1): a thin orchestration layer that
evaluates the tree pricers of `trees.py` and `digital.py` over the common
step-count grid 25 <= n <= 500 used throughout Section 5.2 and the Online
Appendix, and compares them with the Black-Scholes reference of
`black_scholes.py`. No separate library equivalent exists for this
paper-specific grid of European call and digital pricing errors.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .black_scholes import bs_call_price, bs_digital_price
from .digital import binomial_upper_tail, half_node_upper_tail
from .trees import get_tree_params, price_call


def n_grid(start: int, stop: int, step: int) -> np.ndarray:
    """Integer step-count grid n in [start, stop] with the given stride."""
    return np.arange(start, stop + 1, step, dtype=int)


def call_error_curve(
    model: str, S0: float, K: float, r: float, sigma: float, T: float, n_values: np.ndarray
) -> pd.DataFrame:
    """European call price, Black-Scholes reference, and signed error e_n =
    C_n - C_BS for one model over an array of step counts.

    `model` is one of "CRR", "GCRR_FIXED", "GCRR_GC", "TIAN", "JOSHI". For
    "JOSHI", `n_values` should already contain only odd counts (Section 5.1:
    "Joshi is evaluated only at odd step counts").
    """
    bs = bs_call_price(S0, K, r, sigma, T)
    prices = np.array([price_call(model, S0, K, r, sigma, T, int(n)) for n in n_values])
    return pd.DataFrame(
        {
            "model": model,
            "K": K,
            "n": n_values,
            "price": prices,
            "C_BS": bs,
            "error": prices - bs,
        }
    )


def digital_price(model: str, S0: float, K: float, r: float, sigma: float, T: float, n: int,
                   half_node: bool = False) -> float:
    """Strict (default) or half-node corrected digital price for one model
    and step count (Section 4, Proposition 3.1).
    """
    params = get_tree_params(model, S0, K, r, sigma, T, n)
    N, eta = n // 2, n % 2
    h = T / n
    import math

    discount = math.exp(-r * h)
    p_B = params.p
    tail_fn = half_node_upper_tail if half_node else binomial_upper_tail
    psi = tail_fn(n, N, eta, p_B)
    return math.exp(-r * T) * psi


def digital_error_curve(
    model: str, S0: float, K: float, r: float, sigma: float, T: float, n_values: np.ndarray,
    half_node: bool = False,
) -> pd.DataFrame:
    """Signed digital pricing errors D_{N,eta} - D_BS over a step-count grid
    (Online Appendix Figures OA.1/OA.2).
    """
    d_bs = bs_digital_price(S0, K, r, sigma, T)
    prices = np.array(
        [digital_price(model, S0, K, r, sigma, T, int(n), half_node=half_node) for n in n_values]
    )
    return pd.DataFrame(
        {
            "model": model,
            "K": K,
            "n": n_values,
            "price": prices,
            "D_BS": d_bs,
            "error": prices - d_bs,
        }
    )
