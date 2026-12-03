"""Experiment 7: half-node corrected digital option pricing errors
(Figure OA.2).

Reproduces the Online Appendix's Figure OA.2 comparison of GCRR-GC
(even and odd phase) and Joshi (2009, odd phase only) half-node corrected
digital pricing errors D^hn_{N,eta} - D_BS over 50 <= n <= 500, and the
Section 5.3 half-node digital phase gap check against
`theory.digital_half_node_phase_gap`.

Run: python -m exp.exp7_half_node_digital_errors
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config
from src.grids import digital_error_curve, n_grid
from src.theory import digital_half_node_phase_gap

RESULTS_DIR = "results"
MODEL_STYLE = {
    "GCRR_GC": dict(color="tab:blue", marker="^"),
    "JOSHI": dict(color="tab:purple", marker="x"),
}


def figure_oa2(strikes: list[float]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Plot D^hn - D_BS vs n in a 2x2 grid (rows=K, cols=even/odd phase)
    and return (coefficient summary table, phase-gap check table).
    """
    ns = n_grid(config.HALF_NODE_N_GRID_START, config.HALF_NODE_N_GRID_STOP,
                config.HALF_NODE_N_GRID_STEP)
    ns_even = ns[ns % 2 == 0]
    ns_odd = ns[ns % 2 == 1]

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    coeff_rows = []
    gap_rows = []

    for row, K in enumerate(strikes):
        gc_even = digital_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                                       config.SIGMA_PRIMARY, config.T_PRIMARY, ns_even,
                                       half_node=True)
        gc_odd = digital_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                                      config.SIGMA_PRIMARY, config.T_PRIMARY, ns_odd,
                                      half_node=True)
        joshi_odd = digital_error_curve("JOSHI", config.S0_PRIMARY, K, config.R_PRIMARY,
                                         config.SIGMA_PRIMARY, config.T_PRIMARY, ns_odd,
                                         half_node=True)

        ax_even, ax_odd = axes[row, 0], axes[row, 1]
        ax_even.plot(gc_even.n, gc_even.error, "-", linewidth=0.8,
                     color=MODEL_STYLE["GCRR_GC"]["color"])
        ax_even.plot(gc_even.n[::config.FIGURE_MARKER_EVERY],
                     gc_even.error.values[::config.FIGURE_MARKER_EVERY],
                     MODEL_STYLE["GCRR_GC"]["marker"], markersize=3,
                     color=MODEL_STYLE["GCRR_GC"]["color"], label="GCRR_GC")
        ax_even.axhline(0.0, color="black", linewidth=0.5)
        ax_even.set_title(f"K={K:.0f}, even $n$ (half-node digital)")
        ax_even.set_xlabel("$n$")
        ax_even.set_ylabel("$D^{hn}_{N,0}-D_{BS}$")
        ax_even.legend(fontsize=7)

        ax_odd.plot(gc_odd.n, gc_odd.error, "-", linewidth=0.8,
                    color=MODEL_STYLE["GCRR_GC"]["color"])
        ax_odd.plot(gc_odd.n[::config.FIGURE_MARKER_EVERY],
                    gc_odd.error.values[::config.FIGURE_MARKER_EVERY],
                    MODEL_STYLE["GCRR_GC"]["marker"], markersize=3,
                    color=MODEL_STYLE["GCRR_GC"]["color"], label="GCRR_GC")
        ax_odd.plot(joshi_odd.n, joshi_odd.error, "-", linewidth=0.8,
                    color=MODEL_STYLE["JOSHI"]["color"])
        ax_odd.plot(joshi_odd.n[::config.FIGURE_MARKER_EVERY],
                    joshi_odd.error.values[::config.FIGURE_MARKER_EVERY],
                    MODEL_STYLE["JOSHI"]["marker"], markersize=3,
                    color=MODEL_STYLE["JOSHI"]["color"], label="JOSHI")
        ax_odd.axhline(0.0, color="black", linewidth=0.5)
        ax_odd.set_title(f"K={K:.0f}, odd $n$ (half-node digital)")
        ax_odd.set_xlabel("$n$")
        ax_odd.set_ylabel("$D^{hn}_{N,1}-D_{BS}$")
        ax_odd.legend(fontsize=7)

        # --- Even-phase scaled error at n = DIGITAL_VERIFICATION_N (500) ---
        n_even_target = config.DIGITAL_VERIFICATION_N
        if n_even_target in set(ns_even.tolist()):
            even_err_at_target = float(gc_even.loc[gc_even.n == n_even_target, "error"].iloc[0])
        else:
            direct = digital_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                                          config.SIGMA_PRIMARY, config.T_PRIMARY,
                                          np.array([n_even_target]), half_node=True)
            even_err_at_target = float(direct["error"].iloc[0])
        gc_even_scaled = n_even_target * even_err_at_target
        coeff_rows.append({
            "K": K,
            "phase": "even",
            "n_used": n_even_target,
            "empirical_scaled_error": gc_even_scaled,
            "model": "GCRR_GC",
        })

        # --- Odd-phase scaled error at the largest odd n (should be 499) ---
        n_odd_target = int(ns_odd[-1])
        gc_odd_err = float(gc_odd.loc[gc_odd.n == n_odd_target, "error"].iloc[0])
        joshi_odd_err = float(joshi_odd.loc[joshi_odd.n == n_odd_target, "error"].iloc[0])
        gc_odd_scaled = n_odd_target * gc_odd_err
        joshi_odd_scaled = n_odd_target * joshi_odd_err

        coeff_rows.append({
            "K": K,
            "phase": "odd",
            "n_used": n_odd_target,
            "empirical_scaled_error": gc_odd_scaled,
            "model": "GCRR_GC",
        })
        coeff_rows.append({
            "K": K,
            "phase": "odd",
            "n_used": n_odd_target,
            "empirical_scaled_error": joshi_odd_scaled,
            "model": "JOSHI",
        })

        # --- Half-node digital phase gap check (GCRR-GC only) ---
        gap_empirical = gc_odd_scaled - gc_even_scaled
        gap_theory = digital_half_node_phase_gap(
            config.S0_PRIMARY, K, config.R_PRIMARY, config.SIGMA_PRIMARY, config.T_PRIMARY
        )
        gap_rows.append({
            "K": K,
            "gap_empirical": gap_empirical,
            "gap_theory": gap_theory,
            "abs_diff": abs(gap_empirical - gap_theory),
        })

    fig.suptitle("Figure OA.2: half-node corrected digital pricing errors $D^{hn}_{N,\\eta}-D_{BS}$")
    fig.tight_layout()
    fig.savefig(f"{RESULTS_DIR}/figure_oa2_half_node_digital_errors.png", dpi=150)
    plt.close(fig)
    return pd.DataFrame(coeff_rows), pd.DataFrame(gap_rows)


def main() -> None:
    coeff_summary, gap_summary = figure_oa2(config.STRIKES_PRIMARY)
    coeff_summary.to_csv(f"{RESULTS_DIR}/table_oa2_half_node_digital_coefficients.csv", index=False)
    gap_summary.to_csv(f"{RESULTS_DIR}/table_oa2_phase_gap_check.csv", index=False)
    print("Experiment 7 complete.")
    print(coeff_summary.to_string(index=False))
    print(gap_summary.to_string(index=False))


if __name__ == "__main__":
    main()
