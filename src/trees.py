"""Binomial tree parameterizations and the backward-induction pricer.

Implements Section 2.1 (generalized CRR family), Section 2.2 / Proposition
2.1 (GCRR-GC geometric centering), and the four benchmark models used
throughout Section 5: CRR, fixed-stretch GCRR, Tian (1999) and Joshi (2009).

Custom implementation (paper Eq. in Section 2.1 and Appendix A.1); no
installed quantitative library (QuantLib is not part of this environment)
implements the generalized reciprocal-stretch CRR family or its geometric
centering condition, so the tree mechanics are implemented from scratch.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class TreeParams:
    """Up/down jump factors and the money-market risk-neutral probability."""

    u: float
    d: float
    p: float
    lam: float  # stretch parameter lambda_n (1.0 for CRR)


def step_size(T: float, n: int) -> float:
    """h = T / n (Section 2.1)."""
    assert n >= 1
    return T / n


def crr_params(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> TreeParams:
    """Standard CRR tree: u = exp(sigma sqrt(h)), d = exp(-sigma sqrt(h))."""
    h = step_size(T, n)
    u = math.exp(sigma * math.sqrt(h))
    d = math.exp(-sigma * math.sqrt(h))
    p = (math.exp(r * h) - d) / (u - d)
    return TreeParams(u=u, d=d, p=p, lam=1.0)


def gcrr_params(S0: float, K: float, r: float, sigma: float, T: float, n: int, lam: float) -> TreeParams:
    """Generalized CRR tree with reciprocal stretch lambda_n (Section 2.1):

    u_n = exp(lambda_n sigma sqrt(h)), d_n = exp(-lambda_n^{-1} sigma sqrt(h)).
    """
    assert lam > 0
    h = step_size(T, n)
    u = math.exp(lam * sigma * math.sqrt(h))
    d = math.exp(-sigma * math.sqrt(h) / lam)
    p = (math.exp(r * h) - d) / (u - d)
    return TreeParams(u=u, d=d, p=p, lam=lam)


def fixed_stretch_gcrr_params(
    S0: float, K: float, r: float, sigma: float, T: float, n: int, lam: float = 1.1
) -> TreeParams:
    """Fixed-stretch GCRR control used in Figure 1 (Section 5.1), lambda = 1.1."""
    return gcrr_params(S0, K, r, sigma, T, n, lam)


def gcrr_gc_lambda(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> tuple[float, float]:
    """Geometric-center stretch lambda_n solving lambda - 1/lambda = kappa_n
    (Proposition 2.1, Appendix A.1):

    kappa_n = 2 log(K/S0) / (sigma sqrt(n T)),
    lambda_n = (kappa_n + sqrt(kappa_n^2 + 4)) / 2  (unique positive root).
    """
    kappa_n = 2.0 * math.log(K / S0) / (sigma * math.sqrt(n * T))
    lam = (kappa_n + math.sqrt(kappa_n ** 2 + 4.0)) / 2.0
    return lam, kappa_n


def gcrr_gc_params(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> TreeParams:
    """GCRR-GC tree: geometric-center condition K^2 = S_{n,N} S_{n,N+eta}."""
    lam, _ = gcrr_gc_lambda(S0, K, r, sigma, T, n)
    return gcrr_params(S0, K, r, sigma, T, n, lam)


def tian_nearest_node(S0: float, K: float, sigma: float, T: float, n: int) -> int:
    """Nearest integer terminal index to the CRR-reference strike location.

    Under the symmetric reference u=exp(sigma sqrt(h)), d=exp(-sigma sqrt(h)),
    the real-valued terminal index solving S0 u^j d^(n-j) = K is
    j = n/2 + log(K/S0) / (2 sigma sqrt(h)). Tian's (1999) flexible binomial
    model is described in Section 5.1 only qualitatively, as "adjusts a tilt
    parameter to place the strike exactly on a terminal node" whose distance
    from the center "changes with n" (Section 5.1, page 9). The paper's own
    numerical library groups Tian together with CRR, fixed-stretch GCRR,
    GCRR-XPC, GCRR-GC and Joshi in one schemes module (Online Appendix Table
    OA.3), indicating a shared reciprocal-stretch tree family with model-
    specific selection of lambda_n. We reconstruct Tian's tilt-selection rule
    within that family by requiring the nearest-to-center integer terminal
    node (rather than the continuous center of GCRR-GC) to equal the strike
    exactly; this is an assumption, not stated verbatim in the paper.
    """
    h = step_size(T, n)
    j_real = n / 2.0 + math.log(K / S0) / (2.0 * sigma * math.sqrt(h))
    return int(round(j_real))


def tian_params(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> TreeParams:
    """Tian (1999) flexible binomial tree (reconstructed, see
    `tian_nearest_node`): within the reciprocal-stretch family
    u_n=exp(lambda sigma sqrt(h)), d_n=exp(-lambda^{-1} sigma sqrt(h)),
    choose lambda so that S0 u_n^{j*} d_n^{n-j*} = K for the nearest integer
    j* to the CRR-reference strike location.

    Solving j* lambda sigma sqrt(h) - (n - j*) lambda^{-1} sigma sqrt(h)
    = log(K/S0) for lambda > 0 gives the closed-form positive root of
    A lambda^2 - x lambda - B = 0, with A = j* sigma sqrt(h),
    B = (n - j*) sigma sqrt(h), x = log(K/S0); this specializes to
    Proposition 2.1 when j* = n/2.
    """
    h = step_size(T, n)
    j_star = tian_nearest_node(S0, K, sigma, T, n)
    x = math.log(K / S0)
    A = j_star * sigma * math.sqrt(h)
    B = (n - j_star) * sigma * math.sqrt(h)
    if A == 0.0:
        # Degenerate at-the-money-like case: no up-moves assigned to the
        # aligned node: fall back to CRR (lambda = 1).
        lam = 1.0
    else:
        lam = (x + math.sqrt(x ** 2 + 4.0 * A * B)) / (2.0 * A)
    return gcrr_params(S0, K, r, sigma, T, n, lam)


def joshi_params(S0: float, K: float, r: float, sigma: float, T: float, n: int) -> TreeParams:
    """Joshi (2009) drift-adjusted centered tree (Section 5.1):

    log u_n = log(K/S0)/n + sigma sqrt(T/n),
    log d_n = log(K/S0)/n - sigma sqrt(T/n),
    p_n^B = (e^{rh} - d_n) / (u_n - d_n).
    """
    h = step_size(T, n)
    shift = math.log(K / S0) / n
    width = sigma * math.sqrt(T / n)
    u = math.exp(shift + width)
    d = math.exp(shift - width)
    p = (math.exp(r * h) - d) / (u - d)
    return TreeParams(u=u, d=d, p=p, lam=float("nan"))


MODEL_PARAM_FUNCS = {
    "CRR": crr_params,
    "GCRR_FIXED": fixed_stretch_gcrr_params,
    "GCRR_GC": gcrr_gc_params,
    "TIAN": tian_params,
    "JOSHI": joshi_params,
}


def get_tree_params(model: str, S0: float, K: float, r: float, sigma: float, T: float, n: int) -> TreeParams:
    """Dispatch to the tree parameterization named by `model`.

    `model` is one of "CRR", "GCRR_FIXED", "GCRR_GC", "TIAN", "JOSHI".
    """
    if model not in MODEL_PARAM_FUNCS:
        raise ValueError(f"Unknown model {model!r}; expected one of {list(MODEL_PARAM_FUNCS)}")
    return MODEL_PARAM_FUNCS[model](S0, K, r, sigma, T, n)


def log_terminal_lattice(S0: float, u: float, d: float, n: int) -> np.ndarray:
    """log S_{n,j} = log(S0) + n log(d) + j log(u/d), j = 0..n (Section 2.1)."""
    j = np.arange(n + 1)
    ell = math.log(u / d)
    return math.log(S0) + n * math.log(d) + j * ell


def terminal_stock_prices(S0: float, u: float, d: float, n: int) -> np.ndarray:
    """S_{n,j} for j = 0..n, computed in log space for numerical stability."""
    return np.exp(log_terminal_lattice(S0, u, d, n))


def price_european_call(
    S0: float, K: float, r: float, T: float, n: int, u: float, d: float, p: float
) -> float:
    """European call price by backward induction in double precision
    (Section 5.1: "European call prices ... are evaluated by backward
    induction in double precision").

    Terminal payoff: max(S_{n,j} - K, 0). Backward recursion:
    V_j <- e^{-rh}(p V_{j+1} + (1-p) V_j).
    """
    h = step_size(T, n)
    discount = math.exp(-r * h)
    S_terminal = terminal_stock_prices(S0, u, d, n)
    values = np.maximum(S_terminal - K, 0.0)
    for _ in range(n):
        values = discount * (p * values[1:] + (1.0 - p) * values[:-1])
    return float(values[0])


def price_call(model: str, S0: float, K: float, r: float, sigma: float, T: float, n: int) -> float:
    """Price a European call with the named tree model at step count n."""
    params = get_tree_params(model, S0, K, r, sigma, T, n)
    return price_european_call(S0, K, r, T, n, params.u, params.d, params.p)
