"""Experiment 5: Richardson extrapolation and phase adjustment for GCRR-GC
European calls (Section 3.3, Table 3).

Compares raw pricing errors, same-phase Richardson extrapolation (n, n+2),
naive adjacent-count Richardson extrapolation (n, n+1), and the
phase-adjusted adjacent extrapolation at the primary-case benchmark step
counts, for both strikes of the primary panel.

Run: python -m exp.exp5_richardson_extrapolation
"""

from __future__ import annotations

import mpmath as mp
import pandas as pd

from src import config
from src.highprec import bs_call_price_hp, gcrr_gc_call_price_hp, phase_gap_hp
from src.richardson import (
    adjacent_phase_adjusted_richardson,
    adjacent_richardson,
    same_phase_richardson,
)

RESULTS_DIR = "results"

mp.mp.dps = config.MPMATH_DPS


def table3_for_strike(K: float) -> pd.DataFrame:
    """Build the Richardson-extrapolation comparison rows for one strike
    over the benchmark step counts N_BENCHMARK (Section 3.3, Table 3)."""
    S0, r, sigma, T = config.S0_PRIMARY, config.R_PRIMARY, config.SIGMA_PRIMARY, config.T_PRIMARY
    C_BS = bs_call_price_hp(S0, K, r, sigma, T)
    delta_a = phase_gap_hp(S0, K, r, sigma, T)

    rows = []
    for n in config.N_BENCHMARK:
        assert n % 2 == 0, "N_BENCHMARK counts are all even"
        C_n = gcrr_gc_call_price_hp(S0, K, r, sigma, T, n)
        C_n1 = gcrr_gc_call_price_hp(S0, K, r, sigma, T, n + 1)
        C_n2 = gcrr_gc_call_price_hp(S0, K, r, sigma, T, n + 2)

        raw_even_error = float(C_n - C_BS)
        raw_odd_error = float(C_n1 - C_BS)

        same_phase = same_phase_richardson(C_n, C_n2, n)
        same_phase_error = float(same_phase - C_BS)

        adjacent = adjacent_richardson(C_n, C_n1, n)
        adjacent_error = float(adjacent - C_BS)

        adjacent_pa = adjacent_phase_adjusted_richardson(C_n, C_n1, n, delta_a)
        adjacent_pa_error = float(adjacent_pa - C_BS)

        rows.append({
            "K": K,
            "n": n,
            "raw_even_error": raw_even_error,
            "n_odd": n + 1,
            "raw_odd_error": raw_odd_error,
            "same_phase_richardson_error": same_phase_error,
            "adjacent_richardson_error": adjacent_error,
            "adjacent_phase_adjusted_error": adjacent_pa_error,
        })
    return pd.DataFrame(rows)


def table3() -> pd.DataFrame:
    """Build the combined two-panel (K in STRIKES_PRIMARY) Richardson
    extrapolation comparison table (Section 3.3, Table 3)."""
    frames = [table3_for_strike(K) for K in config.STRIKES_PRIMARY]
    df = pd.concat(frames, ignore_index=True)
    df = df.sort_values(["K", "n"]).reset_index(drop=True)
    return df[[
        "K", "n", "raw_even_error", "n_odd", "raw_odd_error",
        "same_phase_richardson_error", "adjacent_richardson_error",
        "adjacent_phase_adjusted_error",
    ]]


def main() -> None:
    df = table3()
    df.to_csv(f"{RESULTS_DIR}/table3_richardson_extrapolation.csv", index=False)
    print("Experiment 5 complete.")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
