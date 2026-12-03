"""Experiment 1: raw European call pricing error convergence comparison
(Figure 1 and Table 1).

Reproduces Section 5.2's comparison of CRR, fixed-stretch GCRR (lambda=1.1),
GCRR-GC, Tian (1999) and Joshi (2009) raw pricing errors e_n = C_n - C_BS,
and Table 1's benchmark-count price/error table.

Run: python -m exp.exp1_raw_pricing_error
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config
from src.black_scholes import bs_call_price
from src.grids import call_error_curve, n_grid

RESULTS_DIR = "results"


def figure1(strikes: list[float]) -> None:
    """Plot e_n = C_n - C_BS vs n for CRR, fixed-stretch GCRR and GCRR-GC
    over 25 <= n <= 500, with GCRR-GC split into even/odd trajectories and
    markers every sixth plotted point (Figure 1 caption).
    """
    ns = n_grid(config.N_GRID_START, config.N_GRID_STOP, config.N_GRID_STEP)
    fig, axes = plt.subplots(1, len(strikes), figsize=(12, 5), sharey=False)
    if len(strikes) == 1:
        axes = [axes]
    for ax, K in zip(axes, strikes):
        crr = call_error_curve("CRR", config.S0_PRIMARY, K, config.R_PRIMARY,
                                config.SIGMA_PRIMARY, config.T_PRIMARY, ns)
        fixed = call_error_curve("GCRR_FIXED", config.S0_PRIMARY, K, config.R_PRIMARY,
                                  config.SIGMA_PRIMARY, config.T_PRIMARY, ns)
        gc = call_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                               config.SIGMA_PRIMARY, config.T_PRIMARY, ns)
        every = config.FIGURE_MARKER_EVERY
        ax.plot(crr.n, crr.error, "-", color="tab:gray", linewidth=0.8, label="CRR")
        ax.plot(crr.n[::every], crr.error.values[::every], "o", color="tab:gray", markersize=3)
        ax.plot(fixed.n, fixed.error, "-", color="tab:orange", linewidth=0.8,
                 label="GCRR (fixed $\\lambda=1.1$)")
        ax.plot(fixed.n[::every], fixed.error.values[::every], "s", color="tab:orange", markersize=3)
        gc_even = gc[gc.n % 2 == 0]
        gc_odd = gc[gc.n % 2 == 1]
        ax.plot(gc_even.n, gc_even.error, "-", color="tab:blue", linewidth=1.0, label="GCRR-GC (even $n$)")
        ax.plot(gc_even.n[::every], gc_even.error.values[::every], "^", color="tab:blue", markersize=3)
        ax.plot(gc_odd.n, gc_odd.error, "-", color="tab:red", linewidth=1.0, label="GCRR-GC (odd $n$)")
        ax.plot(gc_odd.n[::every], gc_odd.error.values[::every], "v", color="tab:red", markersize=3)
        ax.axhline(0.0, color="black", linewidth=0.5)
        ax.set_xlabel("$n$ (number of steps)")
        ax.set_ylabel("$C_n - C_{BS}$")
        ax.set_title(f"K = {K:.0f}")
        ax.legend(fontsize=8)
    fig.suptitle("Figure 1: raw European call pricing error vs step count")
    fig.tight_layout()
    fig.savefig(f"{RESULTS_DIR}/figure1_raw_pricing_error.png", dpi=150)
    plt.close(fig)


def sawtooth_sign_changes(strikes: list[float]) -> pd.DataFrame:
    """Count CRR error sign changes over the full integer step-count grid
    25 <= n <= 500 (Section 5.2: "approximately 300 times")."""
    ns_full = n_grid(config.N_GRID_START, config.N_GRID_STOP, 1)
    rows = []
    for K in strikes:
        err = call_error_curve("CRR", config.S0_PRIMARY, K, config.R_PRIMARY,
                                config.SIGMA_PRIMARY, config.T_PRIMARY, ns_full).error.values
        signs = np.sign(err)
        changes = int(np.sum(signs[1:] != signs[:-1]))
        rows.append({"K": K, "n_points": len(ns_full), "crr_sign_changes": changes})
    return pd.DataFrame(rows)


def table1(strikes: list[float]) -> pd.DataFrame:
    """Prices and errors at n in {50,100,500,1000,5000} for CRR, GCRR-GC,
    Tian (1999) and Joshi (2009). Joshi is evaluated at n+1 for even nominal
    counts (Section 5.1: "Joshi is evaluated only at odd step counts")."""
    rows = []
    for K in strikes:
        bs = bs_call_price(config.S0_PRIMARY, K, config.R_PRIMARY, config.SIGMA_PRIMARY, config.T_PRIMARY)
        for n in config.N_BENCHMARK:
            assert n % 2 == 0, "Table 1 benchmark counts are all even"
            row = {"K": K, "n": n, "C_BS": bs}
            for model in ("CRR", "GCRR_GC", "TIAN"):
                from src.trees import price_call
                price = price_call(model, config.S0_PRIMARY, K, config.R_PRIMARY,
                                    config.SIGMA_PRIMARY, config.T_PRIMARY, n)
                row[f"{model}_price"] = price
                row[f"{model}_error"] = price - bs
            from src.trees import price_call
            n_joshi = n + 1
            price_j = price_call("JOSHI", config.S0_PRIMARY, K, config.R_PRIMARY,
                                  config.SIGMA_PRIMARY, config.T_PRIMARY, n_joshi)
            row["JOSHI_n_eval"] = n_joshi
            row["JOSHI_price"] = price_j
            row["JOSHI_error"] = price_j - bs
            rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    strikes = config.STRIKES_PRIMARY
    figure1(strikes)
    table1_df = table1(strikes)
    table1_df.to_csv(f"{RESULTS_DIR}/table1_raw_pricing_error.csv", index=False)
    sawtooth_df = sawtooth_sign_changes(strikes)
    sawtooth_df.to_csv(f"{RESULTS_DIR}/exp1_crr_sawtooth_sign_changes.csv", index=False)

    best_model_counts = {}
    for K in strikes:
        sub = table1_df[table1_df.K == K]
        abs_errors = sub[["CRR_error", "GCRR_GC_error", "TIAN_error", "JOSHI_error"]].abs()
        winners = abs_errors.idxmin(axis=1)
        for name in winners:
            best_model_counts[name] = best_model_counts.get(name, 0) + 1
    print("Experiment 1 complete.")
    print(table1_df.to_string(index=False))
    print("CRR sawtooth sign changes:\n", sawtooth_df.to_string(index=False))
    print("Smallest-absolute-error counts across strike-step comparisons:", best_model_counts)


if __name__ == "__main__":
    main()
