"""Unit tests for strict and half-node digital option pricing
(src/digital.py)."""

import math

import pytest

from src.black_scholes import bs_digital_price
from src.digital import (
    binomial_upper_tail,
    half_node_digital_price,
    half_node_upper_tail,
    strict_digital_price,
)
from src.trees import get_tree_params

S0, K, R, SIGMA, T = 100.0, 105.0, 0.06, 0.20, 0.5


def test_binomial_upper_tail_is_a_probability():
    assert 0.0 <= binomial_upper_tail(100, 50, 0, 0.5) <= 1.0


def test_binomial_upper_tail_matches_direct_scipy_sum():
    from scipy.stats import binom

    n, N, eta, p = 51, 25, 1, 0.47
    expected = 1.0 - binom.cdf(N, n, p)  # P(X > N) = P(X >= N+1)
    assert binomial_upper_tail(n, N, eta, p) == pytest.approx(expected, abs=1e-10)


def test_half_node_correction_adds_half_atom_for_even_n_only():
    n, N, eta, p = 100, 50, 0, 0.5
    strict = binomial_upper_tail(n, N, eta, p)
    half_node = half_node_upper_tail(n, N, eta, p)
    assert half_node > strict

    n_odd, N_odd, eta_odd = 101, 50, 1
    strict_odd = binomial_upper_tail(n_odd, N_odd, eta_odd, p)
    half_node_odd = half_node_upper_tail(n_odd, N_odd, eta_odd, p)
    assert half_node_odd == pytest.approx(strict_odd, abs=1e-12)


def test_strict_digital_price_is_bounded():
    params = get_tree_params("GCRR_GC", S0, K, R, SIGMA, T, 200)
    d = strict_digital_price(R, T, 200, params.p)
    assert 0.0 < d < math.exp(-R * T)


def test_half_node_digital_converges_to_black_scholes():
    d_bs = bs_digital_price(S0, K, R, SIGMA, T)
    params_small = get_tree_params("GCRR_GC", S0, K, R, SIGMA, T, 100)
    params_large = get_tree_params("GCRR_GC", S0, K, R, SIGMA, T, 5000)
    err_small = abs(half_node_digital_price(R, T, 100, params_small.p) - d_bs)
    err_large = abs(half_node_digital_price(R, T, 5000, params_large.p) - d_bs)
    assert err_large < err_small


def test_even_phase_strict_digital_error_order_half():
    """Even-phase GCRR-GC strict digital error should shrink like n^-1/2,
    much more slowly than the odd-phase O(n^-1) error (Online Appendix OA.1).
    """
    d_bs = bs_digital_price(S0, K, R, SIGMA, T)
    n_even = 500
    params_even = get_tree_params("GCRR_GC", S0, K, R, SIGMA, T, n_even)
    err_even_scaled = math.sqrt(n_even) * (
        strict_digital_price(R, T, n_even, params_even.p) - d_bs
    )
    # Theoretical even-phase leading coefficient: -e^{-rT} phi(d2).
    from src.black_scholes import d1_d2, phi

    _, d2 = d1_d2(S0, K, R, SIGMA, T)
    theoretical = -math.exp(-R * T) * phi(d2)
    assert err_even_scaled == pytest.approx(theoretical, abs=0.05)
