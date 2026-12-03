"""Experiment 8: RMS pricing errors across the WAND robustness panel
(Table OA.1).

Reproduces Online Appendix Table OA.1's root-mean-square absolute European
call pricing errors across the eight Widdicks-Andricopoulos-Newton-Duck
(WAND)-style parameter combinations (S0=40, K in {35,45}, sigma in
{0.20,0.40}, T in {0.25,0.50}) for CRR, GCRR-GC, Tian (1999) and
Joshi (2009), and checks the CRR and Tian values against the published
values of Chung and Shih (2007, Table 3).

Run: python -m exp.exp8_rms_wand_panel
"""

from __future__ import annotations

import itertools

import numpy as np
import pandas as pd

from src import config
from src.black_scholes import bs_call_price
from src.trees import price_call

RESULTS_DIR = "results"
MODELS = ["CRR", "GCRR_GC", "TIAN", "JOSHI"]

# Chung and Shih (2007, Table 3), as reported in Section 5.1 / Online
# Appendix OA.2: WAND = CRR, EFB = Tian (1999).
CHUNG_SHIH_2007 = {
    "CRR": {50: 9.96e-3, 100: 3.96e-3, 500: 8.66e-4, 1000: 4.98e-4, 5000: 6.86e-5},
    "TIAN": {50: 1.42e-2, 100: 7.19e-3, 500: 1.46e-3, 1000: 7.30e-4, 5000: 1.46e-4},
}


def wand_combinations() -> list[tuple[float, float, float]]:
    """The eight (K, sigma, T) combinations of the WAND panel (Section 5.1)."""
    return list(itertools.product(config.K_WAND, config.SIGMA_WAND, config.T_WAND))


def rms_table() -> pd.DataFrame:
    """RMS absolute pricing error across the 8 WAND combinations, for each
    model and benchmark step count n in config.TABLE_OA1_N."""
    combos = wand_combinations()
    rows = []
    for n in config.TABLE_OA1_N:
        row = {"n": n}
        for model in MODELS:
            abs_errors = []
            for K, sigma, T in combos:
                bs = bs_call_price(config.S0_WAND, K, config.R_WAND, sigma, T)
                n_eval = n + 1 if model == "JOSHI" else n
                price = price_call(model, config.S0_WAND, K, config.R_WAND, sigma, T, n_eval)
                abs_errors.append(abs(price - bs))
            abs_errors = np.array(abs_errors)
            row[f"{model}_rms"] = float(np.sqrt(np.mean(abs_errors ** 2)))
            if model in CHUNG_SHIH_2007:
                row[f"{model}_chung_shih_2007"] = CHUNG_SHIH_2007[model][n]
        rows.append(row)
    return pd.DataFrame(rows)


def three_sig_fig_match(df: pd.DataFrame) -> pd.DataFrame:
    """Relative difference between this paper's CRR/Tian RMS errors and the
    published Chung and Shih (2007) values, to check the three-significant-
    figure agreement claimed in Section 5.1 / Online Appendix OA.2."""
    rows = []
    for _, r in df.iterrows():
        for model in ("CRR", "TIAN"):
            computed = r[f"{model}_rms"]
            published = r[f"{model}_chung_shih_2007"]
            rel_diff = abs(computed - published) / published
            rows.append({
                "n": int(r["n"]),
                "model": model,
                "computed_rms": computed,
                "chung_shih_2007": published,
                "relative_difference": rel_diff,
                "matches_3sf": rel_diff < 5e-3,
            })
    return pd.DataFrame(rows)


def main() -> None:
    df = rms_table()
    df.to_csv(f"{RESULTS_DIR}/table_oa1_rms_wand_panel.csv", index=False)
    check = three_sig_fig_match(df)
    check.to_csv(f"{RESULTS_DIR}/table_oa1_chung_shih_2007_check.csv", index=False)
    print("Experiment 8 complete.")
    print(df.to_string(index=False))
    print(check.to_string(index=False))


if __name__ == "__main__":
    main()
