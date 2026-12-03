"""Experiment 4: phase-wise asymptotic coefficient estimation (Table 2).

Reproduces Section 5.1's Table 2: least-squares estimation of the phase-wise
asymptotic coefficients A_0 (even step counts) and A_1 (odd step counts) of
the GCRR-GC European call pricing error, compared against the theoretical
values of Theorem 3.2 (Eq. (8)) and Corollary 3.3, across the 8-point
WAND-style robustness panel (K in {35,45}, sigma in {0.20,0.40},
T in {0.25,0.50}, with S0=40, r=0.06).

Run: python -m exp.exp4_phase_coefficient_estimation
"""

from __future__ import annotations

import itertools

import mpmath as mp
import numpy as np
import pandas as pd

from src import config
from src.highprec import bs_call_price_hp, gcrr_gc_call_price_hp
from src.theory import phase_coefficient, phase_gap

RESULTS_DIR = "results"

mp.mp.dps = config.MPMATH_DPS


def fit_phase_coefficient(n_values: list[int], scaled_errors: list[float]) -> float:
    """Least-squares fit of scaled_error ~= A + c1/sqrt(n) + c2/n over the
    base step counts of one phase; returns the fitted intercept A_hat
    (Section 5.1, Table 2)."""
    n_arr = np.asarray(n_values, dtype=float)
    y = np.asarray(scaled_errors, dtype=float)
    X = np.column_stack([np.ones_like(n_arr), 1.0 / np.sqrt(n_arr), 1.0 / n_arr])
    coeffs, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(coeffs[0])


def estimate_case(K: float, sigma: float, T: float) -> dict:
    """Estimate A_0, A_1 for one (K, sigma, T) combination of the WAND
    panel and compare with theory (Section 5.1, Table 2)."""
    S0, r = config.S0_WAND, config.R_WAND
    C_BS = bs_call_price_hp(S0, K, r, sigma, T)

    n_even, n_odd = [], []
    scaled_even, scaled_odd = [], []
    for b in config.TABLE2_BASE_COUNTS_RUN:
        price_even = gcrr_gc_call_price_hp(S0, K, r, sigma, T, b)
        price_odd = gcrr_gc_call_price_hp(S0, K, r, sigma, T, b + 1)
        scaled_even.append(float(mp.mpf(b) * (price_even - C_BS)))
        scaled_odd.append(float(mp.mpf(b + 1) * (price_odd - C_BS)))
        n_even.append(b)
        n_odd.append(b + 1)

    A0_hat = fit_phase_coefficient(n_even, scaled_even)
    A1_hat = fit_phase_coefficient(n_odd, scaled_odd)

    A0_theory = phase_coefficient(0, S0, K, r, sigma, T)
    A1_theory = phase_coefficient(1, S0, K, r, sigma, T)
    gap_theory = phase_gap(S0, K, r, sigma, T)
    gap_hat = A1_hat - A0_hat

    residual_A0 = abs(A0_hat - A0_theory)
    residual_A1 = abs(A1_hat - A1_theory)
    residual_gap = abs(gap_hat - gap_theory)
    max_residual = max(residual_A0, residual_A1, residual_gap)

    return {
        "K": K,
        "sigma": sigma,
        "T": T,
        "A0_hat": A0_hat,
        "A0_theory": A0_theory,
        "A1_hat": A1_hat,
        "A1_theory": A1_theory,
        "gap_hat": gap_hat,
        "gap_theory": gap_theory,
        "max_residual": max_residual,
    }


def table2() -> pd.DataFrame:
    """Build the 8-row phase-coefficient estimation table over the WAND
    panel (K_WAND x SIGMA_WAND x T_WAND, Section 5.1)."""
    rows = []
    for K, sigma, T in itertools.product(config.K_WAND, config.SIGMA_WAND, config.T_WAND):
        rows.append(estimate_case(K, sigma, T))
    return pd.DataFrame(rows, columns=[
        "K", "sigma", "T", "A0_hat", "A0_theory", "A1_hat", "A1_theory",
        "gap_hat", "gap_theory", "max_residual",
    ])


def main() -> None:
    df = table2()
    df.to_csv(f"{RESULTS_DIR}/table2_phase_coefficients.csv", index=False)
    print("Experiment 4 complete.")
    print(df.to_string(index=False))
    print("Overall max residual across all 8 rows:", df["max_residual"].max())


if __name__ == "__main__":
    main()
