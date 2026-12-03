"""Unit tests for Black-Scholes reference prices (src/black_scholes.py)."""

import math

import pytest

from src.black_scholes import bs_call_price, bs_digital_price, d1_d2, phi


def test_d1_d2_relationship():
    d1, d2 = d1_d2(100.0, 105.0, 0.06, 0.20, 0.5)
    s = 0.20 * math.sqrt(0.5)
    assert d2 == pytest.approx(d1 - s, abs=1e-12)


def test_bs_call_price_matches_paper_benchmark():
    # Paper Section 5.1 benchmark: S0=100, r=0.06, sigma=0.20, T=0.5.
    assert bs_call_price(100.0, 105.0, 0.06, 0.20, 0.5) == pytest.approx(4.792341, abs=1e-6)
    assert bs_call_price(100.0, 95.0, 0.06, 0.20, 0.5) == pytest.approx(10.190058, abs=1e-6)


def test_bs_call_price_positive_and_bounded():
    price = bs_call_price(100.0, 105.0, 0.06, 0.20, 0.5)
    assert 0.0 < price < 100.0


def test_bs_digital_price_between_zero_and_discount_factor():
    d = bs_digital_price(100.0, 105.0, 0.06, 0.20, 0.5)
    assert 0.0 < d < math.exp(-0.06 * 0.5)


def test_phi_is_standard_normal_density_peak():
    assert phi(0.0) == pytest.approx(1.0 / math.sqrt(2 * math.pi), abs=1e-12)


def test_d1_d2_requires_positive_inputs():
    with pytest.raises(AssertionError):
        d1_d2(-1.0, 105.0, 0.06, 0.20, 0.5)
