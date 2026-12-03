"""Unit tests for binomial tree parameterizations and the pricer
(src/trees.py)."""

import math

import pytest

from src.black_scholes import bs_call_price
from src.trees import (
    crr_params,
    fixed_stretch_gcrr_params,
    gcrr_gc_lambda,
    gcrr_gc_params,
    get_tree_params,
    joshi_params,
    price_call,
    terminal_stock_prices,
    tian_params,
)

S0, K_ITM, K_OTM, R, SIGMA, T = 100.0, 95.0, 105.0, 0.06, 0.20, 0.5


def test_crr_lambda_is_one():
    params = crr_params(S0, K_OTM, R, SIGMA, T, 100)
    assert params.lam == pytest.approx(1.0)
    assert params.u * params.d == pytest.approx(1.0, abs=1e-12)


def test_crr_risk_neutral_probability_in_unit_interval():
    params = crr_params(S0, K_OTM, R, SIGMA, T, 50)
    assert 0.0 < params.p < 1.0


def test_fixed_stretch_gcrr_lambda_is_1_1():
    params = fixed_stretch_gcrr_params(S0, K_OTM, R, SIGMA, T, 100)
    assert params.lam == pytest.approx(1.1)


def test_gcrr_gc_lambda_solves_quadratic():
    n = 200
    lam, kappa = gcrr_gc_lambda(S0, K_OTM, R, SIGMA, T, n)
    # By construction lambda - 1/lambda = kappa_n (Proposition 2.1).
    assert lam - 1.0 / lam == pytest.approx(kappa, abs=1e-10)
    assert lam > 0.0


def test_gcrr_gc_lambda_is_one_at_the_money():
    # K = S0 => kappa_n = 0 => lambda_n = 1 (Proposition 2.1 reduces to CRR).
    lam, kappa = gcrr_gc_lambda(S0, S0, R, SIGMA, T, 100)
    assert kappa == pytest.approx(0.0, abs=1e-12)
    assert lam == pytest.approx(1.0, abs=1e-10)


def test_gcrr_gc_centering_condition_holds():
    """K^2 = S_{n,N} S_{n,N+eta} (geometric centering condition)."""
    for n in (100, 101, 250, 251):
        params = gcrr_gc_params(S0, K_OTM, R, SIGMA, T, n)
        S_terminal = terminal_stock_prices(S0, params.u, params.d, n)
        N, eta = n // 2, n % 2
        product = S_terminal[N] * S_terminal[N + eta]
        assert product == pytest.approx(K_OTM ** 2, rel=1e-9)


def test_joshi_params_only_meaningful_for_odd_n():
    params = joshi_params(S0, K_OTM, R, SIGMA, T, 101)
    assert params.u > 0 and params.d > 0
    assert 0.0 < params.p < 1.0


def test_tian_places_strike_near_terminal_node():
    n = 200
    params = tian_params(S0, K_OTM, R, SIGMA, T, n)
    S_terminal = terminal_stock_prices(S0, params.u, params.d, n)
    closest_distance = float(min(abs(S_terminal - K_OTM)))
    # Tian's model is designed to place the strike exactly on a node.
    assert closest_distance < 1e-6 * K_OTM


def test_unknown_model_raises():
    with pytest.raises(ValueError):
        get_tree_params("NOT_A_MODEL", S0, K_OTM, R, SIGMA, T, 100)


@pytest.mark.parametrize("model", ["CRR", "GCRR_FIXED", "GCRR_GC", "TIAN"])
def test_price_converges_to_black_scholes_as_n_grows(model):
    bs = bs_call_price(S0, K_OTM, R, SIGMA, T)
    err_small = abs(price_call(model, S0, K_OTM, R, SIGMA, T, 50) - bs)
    err_large = abs(price_call(model, S0, K_OTM, R, SIGMA, T, 5000) - bs)
    assert err_large < err_small


def test_price_call_positive_and_below_spot():
    price = price_call("CRR", S0, K_OTM, R, SIGMA, T, 200)
    assert 0.0 < price < S0


def test_terminal_stock_prices_monotonically_increasing():
    params = crr_params(S0, K_OTM, R, SIGMA, T, 100)
    S_terminal = terminal_stock_prices(S0, params.u, params.d, 100)
    assert (S_terminal[1:] > S_terminal[:-1]).all()


def test_step_size_requires_positive_n():
    from src.trees import step_size

    with pytest.raises(AssertionError):
        step_size(T, 0)
