"""Experiment 2: phase-wise scaled European call pricing errors and the
phase gap (Figure 2).

Reproduces Section 5.2's phase-wise scaled errors n(C_n - C_BS) for CRR,
Tian (1999), Joshi (2009, odd phase only) and GCRR-GC, and compares the
GCRR-GC even/odd phase bands with the theoretical coefficients A_0, A_1 and
phase gap Delta A of Theorem 3.2 / Corollary 3.3 (equation (8), Appendix A.3).

Run: python -m exp.exp2_phase_scaled_errors
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from src import config
from src.grids import call_error_curve, n_grid
from src.theory import phase_coefficient, phase_gap

RESULTS_DIR = "results"
MODEL_STYLE = {
    "CRR": dict(color="tab:gray", marker="o"),
    "TIAN": dict(color="tab:green", marker="d"),
    "GCRR_GC": dict(color="tab:blue", marker="^"),
    "JOSHI": dict(color="tab:purple", marker="x"),
}


def scaled_error_frame(model: str, K: float, n_values) -> pd.DataFrame:
    """n * (C_n - C_BS) for one model and strike over a step-count array."""
    df = call_error_curve(model, config.S0_PRIMARY, K, config.R_PRIMARY,
                           config.SIGMA_PRIMARY, config.T_PRIMARY, n_values)
    df = df.copy()
    df["scaled_error"] = df["n"] * df["error"]
    return df


def figure2(strikes: list[float]) -> pd.DataFrame:
    """Plot n(C_n - C_BS) vs n in four panels (K x even/odd phase) and
    return a summary table of empirical vs theoretical phase coefficients.
    """
    ns = n_grid(config.N_GRID_START, config.N_GRID_STOP, config.N_GRID_STEP)
    ns_even = ns[ns % 2 == 0]
    ns_odd = ns[ns % 2 == 1]

    fig, axes = plt.subplots(2, len(strikes), figsize=(12, 9), sharex=True)
    summary_rows = []

    for col, K in enumerate(strikes):
        A0 = phase_coefficient(0, config.S0_PRIMARY, K, config.R_PRIMARY,
                                config.SIGMA_PRIMARY, config.T_PRIMARY)
        A1 = phase_coefficient(1, config.S0_PRIMARY, K, config.R_PRIMARY,
                                config.SIGMA_PRIMARY, config.T_PRIMARY)
        gap_theory = phase_gap(config.S0_PRIMARY, K, config.R_PRIMARY,
                                config.SIGMA_PRIMARY, config.T_PRIMARY)

        ax_even, ax_odd = axes[0, col], axes[1, col]
        phase_targets = {}
        for model in ("CRR", "TIAN", "GCRR_GC"):
            even = scaled_error_frame(model, K, ns_even)
            ax_even.plot(even.n, even.scaled_error, "-", linewidth=0.8,
                         color=MODEL_STYLE[model]["color"])
            ax_even.plot(even.n[::config.FIGURE_MARKER_EVERY],
                         even.scaled_error.values[::config.FIGURE_MARKER_EVERY],
                         MODEL_STYLE[model]["marker"], markersize=3,
                         color=MODEL_STYLE[model]["color"], label=model)
            odd = scaled_error_frame(model, K, ns_odd)
            ax_odd.plot(odd.n, odd.scaled_error, "-", linewidth=0.8,
                        color=MODEL_STYLE[model]["color"])
            ax_odd.plot(odd.n[::config.FIGURE_MARKER_EVERY],
                        odd.scaled_error.values[::config.FIGURE_MARKER_EVERY],
                        MODEL_STYLE[model]["marker"], markersize=3,
                        color=MODEL_STYLE[model]["color"], label=model)
            if model == "GCRR_GC":
                phase_targets["GCRR_GC_even_hat"] = float(even.scaled_error.iloc[-1])
                phase_targets["GCRR_GC_odd_hat"] = float(odd.scaled_error.iloc[-1])

        joshi_odd = scaled_error_frame("JOSHI", K, ns_odd)
        ax_odd.plot(joshi_odd.n, joshi_odd.scaled_error, "-", linewidth=0.8,
                    color=MODEL_STYLE["JOSHI"]["color"])
        ax_odd.plot(joshi_odd.n[::config.FIGURE_MARKER_EVERY],
                    joshi_odd.scaled_error.values[::config.FIGURE_MARKER_EVERY],
                    MODEL_STYLE["JOSHI"]["marker"], markersize=3,
                    color=MODEL_STYLE["JOSHI"]["color"], label="JOSHI")
        phase_targets["JOSHI_odd_hat"] = float(joshi_odd.scaled_error.iloc[-1])

        ax_even.axhline(A0, color="tab:blue", linestyle=":", linewidth=1.0)
        ax_odd.axhline(A1, color="tab:blue", linestyle=":", linewidth=1.0)
        ax_even.set_title(f"K={K:.0f}, even $n$")
        ax_odd.set_title(f"K={K:.0f}, odd $n$")
        ax_even.set_ylabel("$n(C_n-C_{BS})$")
        ax_odd.set_ylabel("$n(C_n-C_{BS})$")
        ax_odd.set_xlabel("$n$")
        ax_even.legend(fontsize=7)
        ax_odd.legend(fontsize=7)

        summary_rows.append({
            "K": K,
            "A0_theory": A0,
            "A1_theory": A1,
            "phase_gap_theory": gap_theory,
            "GCRR_GC_even_hat_largest_n": phase_targets["GCRR_GC_even_hat"],
            "GCRR_GC_odd_hat_largest_n": phase_targets["GCRR_GC_odd_hat"],
            "phase_gap_hat": phase_targets["GCRR_GC_odd_hat"] - phase_targets["GCRR_GC_even_hat"],
            "JOSHI_odd_hat_largest_n": phase_targets["JOSHI_odd_hat"],
        })

    fig.suptitle("Figure 2: phase-wise scaled pricing errors $n(C_n-C_{BS})$")
    fig.tight_layout()
    fig.savefig(f"{RESULTS_DIR}/figure2_phase_scaled_errors.png", dpi=150)
    plt.close(fig)
    return pd.DataFrame(summary_rows)


def main() -> None:
    summary = figure2(config.STRIKES_PRIMARY)
    summary.to_csv(f"{RESULTS_DIR}/table_figure2_phase_coefficients.csv", index=False)
    print("Experiment 2 complete.")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
