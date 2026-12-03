"""Experiment 3: terminal strike-location geometry and strict exercise
thresholds (Figure 3).

Reproduces Section 5.2's verification that GCRR-GC locks the strike's local
location coordinate Delta_n at 1 (even n) / 0 (odd n) with a fixed strict
exercise threshold m_n - N = 1 in both phases, while Tian (1999) places the
strike exactly on a terminal node (Delta_n = 1) without controlling its
distance from the lattice center, and CRR controls neither quantity.

Run: python -m exp.exp3_strike_geometry
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from src import config
from src.geometry import centering_residual, strike_geometry
from src.grids import n_grid
from src.trees import get_tree_params

RESULTS_DIR = "results"
MODELS = ["CRR", "TIAN", "GCRR_GC"]
MODEL_COLOR = {"CRR": "tab:gray", "TIAN": "tab:green", "GCRR_GC": "tab:blue"}


def geometry_table(K: float, ns) -> pd.DataFrame:
    """Delta_n, m_n - N and the centering residual for every model and n."""
    rows = []
    for model in MODELS:
        for n in ns:
            params = get_tree_params(model, config.S0_PRIMARY, K, config.R_PRIMARY,
                                      config.SIGMA_PRIMARY, config.T_PRIMARY, int(n))
            g = strike_geometry(config.S0_PRIMARY, K, params.u, params.d, int(n))
            row = {"model": model, "n": int(n), **g}
            if model == "GCRR_GC":
                row["centering_residual"] = centering_residual(
                    config.S0_PRIMARY, K, params.u, params.d, int(n)
                )
            rows.append(row)
    return pd.DataFrame(rows)


def figure3(K: float, df: pd.DataFrame) -> None:
    """Delta_n (left column) and m_n - N (right column) vs n, one row per
    model, markers only, shared vertical axes within each column (Figure 3
    caption)."""
    fig, axes = plt.subplots(len(MODELS), 2, figsize=(10, 9), sharex=True)
    for row, model in enumerate(MODELS):
        sub = df[df.model == model]
        color = MODEL_COLOR[model]
        axes[row, 0].plot(sub.n, sub.Delta_n, "o", markersize=3, color=color)
        axes[row, 0].set_ylabel("$\\Delta_n$")
        axes[row, 0].set_title(f"{model}: local location coordinate")
        axes[row, 1].plot(sub.n, sub.m_n_minus_N, "o", markersize=3, color=color)
        axes[row, 1].set_ylabel("$m_n - N$")
        axes[row, 1].set_title(f"{model}: strict exercise threshold offset")
    for ax in axes[:, 0]:
        ax.set_ylim(-0.1, 1.1)
    m_min = df.m_n_minus_N.min()
    m_max = df.m_n_minus_N.max()
    for ax in axes[:, 1]:
        ax.set_ylim(m_min - 0.5, m_max + 0.5)
    axes[-1, 0].set_xlabel("$n$")
    axes[-1, 1].set_xlabel("$n$")
    fig.suptitle(f"Figure 3: strike-location geometry (K={K:.0f})")
    fig.tight_layout()
    fig.savefig(f"{RESULTS_DIR}/figure3_strike_geometry.png", dpi=150)
    plt.close(fig)


def summary_table(df: pd.DataFrame) -> pd.DataFrame:
    """Per-model summary: distinct Delta_n values by parity, and the range
    of m_n - N, to compare against the paper's qualitative claims."""
    rows = []
    for model in MODELS:
        sub = df[df.model == model]
        even = sub[sub.n % 2 == 0]
        odd = sub[sub.n % 2 == 1]
        rows.append({
            "model": model,
            "Delta_n_even_unique": sorted(even.Delta_n.round(6).unique().tolist()),
            "Delta_n_odd_unique": sorted(odd.Delta_n.round(6).unique().tolist()),
            "m_n_minus_N_min": int(sub.m_n_minus_N.min()),
            "m_n_minus_N_max": int(sub.m_n_minus_N.max()),
            "max_centering_residual": (
                float(sub["centering_residual"].abs().max())
                if "centering_residual" in sub.columns
                else None
            ),
        })
    return pd.DataFrame(rows)


def main() -> None:
    K = config.STRIKES_PRIMARY[1]  # K = 105, as used in Figure 3 (Section 5.2)
    assert K == 105.0
    ns = n_grid(config.N_GRID_START, config.N_GRID_STOP, config.N_GRID_STEP)
    df = geometry_table(K, ns)
    figure3(K, df)
    summary = summary_table(df)
    summary.to_csv(f"{RESULTS_DIR}/table_figure3_strike_geometry_summary.csv", index=False)
    df.drop(columns=["gamma_n"]).to_csv(
        f"{RESULTS_DIR}/figure3_strike_geometry_raw.csv", index=False
    )
    print("Experiment 3 complete.")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
