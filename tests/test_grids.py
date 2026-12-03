"""Unit tests for the shared step-count grid orchestration layer
(src/grids.py)."""

import numpy as np
import pytest

from src.grids import call_error_curve, digital_error_curve, digital_price, n_grid

S0, K, R, SIGMA, T = 100.0, 105.0, 0.06, 0.20, 0.5


def test_n_grid_bounds_and_stride():
    grid = n_grid(25, 500, 5)
    assert grid[0] == 25
    assert grid[-1] == 500
    assert np.all(np.diff(grid) == 5)


def test_call_error_curve_has_expected_columns_and_length():
    grid = n_grid(50, 100, 10)
    df = call_error_curve("CRR", S0, K, R, SIGMA, T, grid)
    assert list(df.columns) == ["model", "K", "n", "price", "C_BS", "error"]
    assert len(df) == len(grid)
    assert np.allclose(df["error"].to_numpy(), df["price"].to_numpy() - df["C_BS"].to_numpy())


def test_call_error_curve_errors_shrink_with_n():
    grid = np.array([50, 5000])
    df = call_error_curve("GCRR_GC", S0, K, R, SIGMA, T, grid)
    assert abs(df["error"].iloc[1]) < abs(df["error"].iloc[0])


def test_digital_price_between_zero_and_discount():
    import math

    d = digital_price("GCRR_GC", S0, K, R, SIGMA, T, 200)
    assert 0.0 < d < math.exp(-R * T)


def test_digital_error_curve_half_node_smaller_than_strict_for_even_n():
    n_values = np.array([500])
    strict = digital_error_curve("GCRR_GC", S0, K, R, SIGMA, T, n_values, half_node=False)
    half_node = digital_error_curve("GCRR_GC", S0, K, R, SIGMA, T, n_values, half_node=True)
    assert abs(half_node["error"].iloc[0]) < abs(strict["error"].iloc[0])
