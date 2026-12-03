"""Unit tests for the 40-digit mpmath GCRR-GC pricer (src/highprec.py)."""

import mpmath as mp
import pytest

from src.highprec import (
    bs_call_price_hp,
    gcrr_gc_call_price_hp,
    gcrr_gc_params_hp,
    phase_gap_hp,
)

S0, K, R, SIGMA, T = 100.0, 105.0, 0.06, 0.20, 0.5


@pytest.fixture(autouse=True)
def _set_precision():
    old_dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = old_dps


def test_gcrr_gc_params_hp_centering_identity():
    params = gcrr_gc_params_hp(S0, K, R, SIGMA, T, 200)
    # lambda - 1/lambda = kappa_n should hold at 40-digit precision.
    kappa_n = 2 * mp.log(mp.mpf(K) / S0) / (mp.mpf(SIGMA) * mp.sqrt(200 * mp.mpf(T)))
    assert params.lam - 1 / params.lam == pytest.approx(float(kappa_n), abs=1e-15)


def test_hp_call_price_converges_to_black_scholes():
    bs = bs_call_price_hp(S0, K, R, SIGMA, T)
    price_small = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, 1000)
    price_large = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, 100000)
    err_small = abs(price_small - bs)
    err_large = abs(price_large - bs)
    assert err_large < err_small


def test_hp_call_price_matches_double_precision_price():
    from src.black_scholes import bs_call_price

    bs_double = bs_call_price(S0, K, R, SIGMA, T)
    bs_hp = bs_call_price_hp(S0, K, R, SIGMA, T)
    assert float(bs_hp) == pytest.approx(bs_double, abs=1e-6)


def test_phase_gap_hp_matches_paper_value():
    gap = phase_gap_hp(S0, K, R, SIGMA, T)
    assert float(gap) == pytest.approx(2.816, abs=0.01)


def test_scaled_error_approaches_phase_coefficient_even_phase():
    """n(C_n - C_BS) should approach the theoretical A_0 coefficient for a
    large even step count (Theorem 3.2)."""
    from src.theory import phase_coefficient

    n = 100000
    bs = bs_call_price_hp(S0, K, R, SIGMA, T)
    price = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n)
    scaled_error = float(n * (price - bs))
    A0 = phase_coefficient(0, S0, K, R, SIGMA, T)
    assert scaled_error == pytest.approx(A0, abs=0.01)
