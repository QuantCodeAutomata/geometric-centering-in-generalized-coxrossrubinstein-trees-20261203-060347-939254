"""Unit tests for theoretical phase-wise asymptotic coefficients
(src/theory.py)."""

import pytest

from src.theory import (
    digital_even_phase_leading_coefficient,
    digital_half_node_phase_gap,
    phase_coefficient,
    phase_gap,
    rho_b_rho_s,
)

S0, R, SIGMA, T = 100.0, 0.06, 0.20, 0.5
K_OTM, K_ITM = 105.0, 95.0


def test_phase_gap_equals_difference_of_coefficients():
    for K in (K_OTM, K_ITM):
        A0 = phase_coefficient(0, S0, K, R, SIGMA, T)
        A1 = phase_coefficient(1, S0, K, R, SIGMA, T)
        gap = phase_gap(S0, K, R, SIGMA, T)
        assert A1 - A0 == pytest.approx(gap, abs=1e-10)


def test_phase_gap_matches_paper_values_K105():
    # Paper Section 5.2: phase gap approx 2.816 for K=105.
    assert phase_gap(S0, K_OTM, R, SIGMA, T) == pytest.approx(2.816, abs=0.01)


def test_phase_gap_matches_paper_values_K95():
    # Paper Section 5.2: phase gap approx 2.290 for K=95.
    assert phase_gap(S0, K_ITM, R, SIGMA, T) == pytest.approx(2.290, abs=0.01)


def test_phase_coefficients_match_paper_values_K105():
    # Paper Section 5.2: A_0 approx -1.100, A_1 approx 1.716 for K=105.
    assert phase_coefficient(0, S0, K_OTM, R, SIGMA, T) == pytest.approx(-1.100, abs=0.01)
    assert phase_coefficient(1, S0, K_OTM, R, SIGMA, T) == pytest.approx(1.716, abs=0.01)


def test_phase_coefficients_match_paper_values_K95():
    # Paper Section 5.2: A_0 approx -1.224, A_1 approx 1.066 for K=95.
    assert phase_coefficient(0, S0, K_ITM, R, SIGMA, T) == pytest.approx(-1.224, abs=0.01)
    assert phase_coefficient(1, S0, K_ITM, R, SIGMA, T) == pytest.approx(1.066, abs=0.01)


def test_rho_b_rho_s_are_finite_and_differ():
    rho_B, rho_S = rho_b_rho_s(S0, K_OTM, R, SIGMA, T)
    assert rho_B != pytest.approx(rho_S)


def test_phase_coefficient_rejects_invalid_eta():
    with pytest.raises(AssertionError):
        phase_coefficient(2, S0, K_OTM, R, SIGMA, T)


def test_digital_half_node_phase_gap_matches_paper_K95():
    # Paper Section 5.3: half-node digital phase gap approx +0.086 for K=95.
    assert digital_half_node_phase_gap(S0, K_ITM, R, SIGMA, T) == pytest.approx(0.086, abs=0.01)


def test_digital_half_node_phase_gap_matches_paper_K105():
    # Paper Section 5.3: half-node digital phase gap approx -0.039 for K=105.
    assert digital_half_node_phase_gap(S0, K_OTM, R, SIGMA, T) == pytest.approx(-0.039, abs=0.01)


def test_digital_even_phase_leading_coefficient_matches_paper():
    # Paper Section 5.3 / OA.1: approx -0.341 (K=95), -0.379 (K=105).
    assert digital_even_phase_leading_coefficient(S0, K_ITM, R, SIGMA, T) == pytest.approx(-0.341, abs=0.01)
    assert digital_even_phase_leading_coefficient(S0, K_OTM, R, SIGMA, T) == pytest.approx(-0.379, abs=0.01)
