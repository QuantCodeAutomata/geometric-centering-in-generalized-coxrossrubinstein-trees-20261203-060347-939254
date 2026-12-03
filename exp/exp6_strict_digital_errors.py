"""Experiment 6: strict digital option pricing errors (Figure OA.1).

Reproduces the Online Appendix's Figure OA.1 comparison of GCRR-GC
(even and odd phase) and Joshi (2009, odd phase only) strict digital
pricing errors D^str_{N,eta} - D_BS over 25 <= n <= 500, and the
Section 5.3 scaled-coefficient check against
`theory.digital_even_phase_leading_coefficient`.

Run: python -m exp.exp6_strict_digital_errors
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import config
from src.grids import digital_error_curve, n_grid
from src.theory import digital_even_phase_leading_coefficient

RESULTS_DIR = "results"
MODEL_STYLE = {
    "GCRR_GC": dict(color="tab:blue", marker="^"),
    "JOSHI": dict(color="tab:purple", marker="x"),
}

# Paper-reported approximate odd-phase strict-digital scaled-error references
# (Section 5.3; no closed-form theory is available for this coefficient).
PAPER_REFERENCE_ODD = {
    ("GCRR_GC", 95.0): 0.047,
    ("GCRR_GC", 105.0): -0.018,
    ("JOSHI", 95.0): 0.061,
    ("JOSHI", 105.0): -0.019,
}


def figure_oa1(strikes: list[float]) -> pd.DataFrame:
    """Plot D^str - D_BS vs n in a 2x2 grid (rows=K, cols=even/odd phase)
    and return a summary table of empirical vs theory/paper-reference
    scaled error coefficients.
    """
    ns = n_grid(config.DIGITAL_N_GRID_START, config.DIGITAL_N_GRID_STOP, config.DIGITAL_N_GRID_STEP)
    ns_even = ns[ns % 2 == 0]
    ns_odd = ns[ns % 2 == 1]

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    summary_rows = []

    for row, K in enumerate(strikes):
        gc_even = digital_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                                       config.SIGMA_PRIMARY, config.T_PRIMARY, ns_even,
                                       half_node=False)
        gc_odd = digital_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                                      config.SIGMA_PRIMARY, config.T_PRIMARY, ns_odd,
                                      half_node=False)
        joshi_odd = digital_error_curve("JOSHI", config.S0_PRIMARY, K, config.R_PRIMARY,
                                         config.SIGMA_PRIMARY, config.T_PRIMARY, ns_odd,
                                         half_node=False)

        ax_even, ax_odd = axes[row, 0], axes[row, 1]
        ax_even.plot(gc_even.n, gc_even.error, "-", linewidth=0.8,
                     color=MODEL_STYLE["GCRR_GC"]["color"])
        ax_even.plot(gc_even.n[::config.FIGURE_MARKER_EVERY],
                     gc_even.error.values[::config.FIGURE_MARKER_EVERY],
                     MODEL_STYLE["GCRR_GC"]["marker"], markersize=3,
                     color=MODEL_STYLE["GCRR_GC"]["color"], label="GCRR_GC")
        ax_even.axhline(0.0, color="black", linewidth=0.5)
        ax_even.set_title(f"K={K:.0f}, even $n$ (strict digital)")
        ax_even.set_xlabel("$n$")
        ax_even.set_ylabel("$D^{str}_{N,0}-D_{BS}$")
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
        ax_odd.set_title(f"K={K:.0f}, odd $n$ (strict digital)")
        ax_odd.set_xlabel("$n$")
        ax_odd.set_ylabel("$D^{str}_{N,1}-D_{BS}$")
        ax_odd.legend(fontsize=7)

        # --- Even-phase scaled error at n = DIGITAL_VERIFICATION_N (500) ---
        n_even_target = config.DIGITAL_VERIFICATION_N
        if n_even_target in set(ns_even.tolist()):
            even_err_at_target = float(gc_even.loc[gc_even.n == n_even_target, "error"].iloc[0])
        else:
            direct = digital_error_curve("GCRR_GC", config.S0_PRIMARY, K, config.R_PRIMARY,
                                          config.SIGMA_PRIMARY, config.T_PRIMARY,
                                          np.array([n_even_target]), half_node=False)
            even_err_at_target = float(direct["error"].iloc[0])
        even_scaled = np.sqrt(n_even_target) * even_err_at_target
        even_theory = digital_even_phase_leading_coefficient(
            config.S0_PRIMARY, K, config.R_PRIMARY, config.SIGMA_PRIMARY, config.T_PRIMARY
        )
        summary_rows.append({
            "K": K,
            "phase": "even",
            "n_used": n_even_target,
            "empirical_scaled_error": even_scaled,
            "theory_or_paper_reference": even_theory,
            "source": "theory",
        })

        # --- Odd-phase scaled error at the largest odd n (should be 499) ---
        n_odd_target = int(ns_odd[-1])
        gc_odd_err = float(gc_odd.loc[gc_odd.n == n_odd_target, "error"].iloc[0])
        joshi_odd_err = float(joshi_odd.loc[joshi_odd.n == n_odd_target, "error"].iloc[0])
        gc_odd_scaled = n_odd_target * gc_odd_err
        joshi_odd_scaled = n_odd_target * joshi_odd_err

        summary_rows.append({
            "K": K,
            "phase": "odd (GCRR_GC)",
            "n_used": n_odd_target,
            "empirical_scaled_error": gc_odd_scaled,
            "theory_or_paper_reference": PAPER_REFERENCE_ODD[("GCRR_GC", K)],
            "source": "paper_reference",
        })
        summary_rows.append({
            "K": K,
            "phase": "odd (JOSHI)",
            "n_used": n_odd_target,
            "empirical_scaled_error": joshi_odd_scaled,
            "theory_or_paper_reference": PAPER_REFERENCE_ODD[("JOSHI", K)],
            "source": "paper_reference",
        })

    fig.suptitle("Figure OA.1: strict digital pricing errors $D^{str}_{N,\\eta}-D_{BS}$")
    fig.tight_layout()
    fig.savefig(f"{RESULTS_DIR}/figure_oa1_strict_digital_errors.png", dpi=150)
    plt.close(fig)
    return pd.DataFrame(summary_rows)


def main() -> None:
    summary = figure_oa1(config.STRIKES_PRIMARY)
    summary.to_csv(f"{RESULTS_DIR}/table_oa1_strict_digital_coefficients.csv", index=False)
    print("Experiment 6 complete.")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
