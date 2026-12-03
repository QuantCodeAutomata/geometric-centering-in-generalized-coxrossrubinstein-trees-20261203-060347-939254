"""Unit tests for the terminal strike-location geometry diagnostics
(src/geometry.py)."""

import pytest

from src.geometry import centering_residual, strike_geometry
from src.trees import crr_params, gcrr_gc_params, tian_params

S0, K, R, SIGMA, T = 100.0, 105.0, 0.06, 0.20, 0.5


def test_gcrr_gc_delta_locks_to_one_for_even_n():
    for n in (100, 250, 500):
        params = gcrr_gc_params(S0, K, R, SIGMA, T, n)
        geo = strike_geometry(S0, K, params.u, params.d, n)
        assert geo["Delta_n"] == pytest.approx(1.0, abs=1e-6)
        assert geo["eta"] == 0


def test_gcrr_gc_delta_locks_to_zero_for_odd_n():
    for n in (101, 251, 501):
        params = gcrr_gc_params(S0, K, R, SIGMA, T, n)
        geo = strike_geometry(S0, K, params.u, params.d, n)
        assert geo["Delta_n"] == pytest.approx(0.0, abs=1e-6)
        assert geo["eta"] == 1


def test_gcrr_gc_strict_threshold_is_one_in_both_phases():
    for n in (100, 101, 250, 251, 500, 501):
        params = gcrr_gc_params(S0, K, R, SIGMA, T, n)
        geo = strike_geometry(S0, K, params.u, params.d, n)
        assert geo["m_n_minus_N"] == 1


def test_gcrr_gc_centering_residual_near_zero():
    for n in (100, 101, 333):
        params = gcrr_gc_params(S0, K, R, SIGMA, T, n)
        residual = centering_residual(S0, K, params.u, params.d, n)
        assert abs(residual) < 1e-9


def test_tian_delta_is_one_but_threshold_varies():
    thresholds = set()
    for n in (50, 150, 300, 500):
        params = tian_params(S0, K, R, SIGMA, T, n)
        geo = strike_geometry(S0, K, params.u, params.d, n)
        assert geo["Delta_n"] == pytest.approx(1.0, abs=1e-6)
        thresholds.add(geo["m_n_minus_N"])
    # Tian aligns the strike with a node but does not control its distance
    # from the lattice center, so the threshold is not constant.
    assert len(thresholds) > 1


def test_crr_delta_not_locked():
    deltas = set()
    for n in range(50, 60):
        params = crr_params(S0, K, R, SIGMA, T, n)
        geo = strike_geometry(S0, K, params.u, params.d, n)
        deltas.add(round(geo["Delta_n"], 3))
    assert len(deltas) > 1
