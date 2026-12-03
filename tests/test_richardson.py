"""Unit tests for Richardson extrapolation and phase adjustment
(src/richardson.py)."""

import mpmath as mp
import pytest

from src.highprec import bs_call_price_hp, gcrr_gc_call_price_hp, phase_gap_hp
from src.richardson import (
    adjacent_phase_adjusted_richardson,
    adjacent_richardson,
    phase_adjusted_price,
    same_phase_richardson,
)

S0, K, R, SIGMA, T = 100.0, 105.0, 0.06, 0.20, 0.5


@pytest.fixture(autouse=True)
def _set_precision():
    old_dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = old_dps


def test_same_phase_richardson_outperforms_raw_error():
    bs = bs_call_price_hp(S0, K, R, SIGMA, T)
    n = 500
    C_n = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n)
    C_n2 = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n + 2)
    raw_err = abs(float(C_n - bs))
    richardson_err = abs(float(same_phase_richardson(C_n, C_n2, n) - bs))
    assert richardson_err < raw_err / 10.0


def test_adjacent_richardson_converges_to_phase_gap():
    """Naive adjacent Richardson extrapolation converges to a nonzero error
    equal to the phase gap, not to zero (Section 3.3)."""
    gap = phase_gap_hp(S0, K, R, SIGMA, T)
    n = 5000
    C_n = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n)
    C_n1 = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n + 1)
    bs = bs_call_price_hp(S0, K, R, SIGMA, T)
    extrapolated = adjacent_richardson(C_n, C_n1, n)
    error = float(extrapolated - bs)
    assert error == pytest.approx(float(gap), abs=0.05)


def test_phase_adjustment_no_change_for_even_phase():
    C = mp.mpf("4.5")
    assert phase_adjusted_price(C, 100, 0, mp.mpf("2.8")) == C


def test_phase_adjustment_subtracts_gap_over_n_for_odd_phase():
    C = mp.mpf("4.5")
    gap = mp.mpf("2.8")
    n = 101
    adjusted = phase_adjusted_price(C, n, 1, gap)
    assert adjusted == pytest.approx(float(C - gap / n), abs=1e-12)


def test_adjacent_phase_adjusted_richardson_restores_convergence():
    """After phase adjustment, adjacent-count Richardson extrapolation should
    converge back toward the Black-Scholes price at O(1/n), i.e. much better
    than the uncorrected adjacent extrapolation (Section 3.3)."""
    bs = bs_call_price_hp(S0, K, R, SIGMA, T)
    gap = phase_gap_hp(S0, K, R, SIGMA, T)
    n = 500
    C_n = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n)
    C_n1 = gcrr_gc_call_price_hp(S0, K, R, SIGMA, T, n + 1)
    naive_err = abs(float(adjacent_richardson(C_n, C_n1, n) - bs))
    adjusted_err = abs(float(adjacent_phase_adjusted_richardson(C_n, C_n1, n, gap) - bs))
    assert adjusted_err < naive_err
