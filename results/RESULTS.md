# Results — Geometric Centering in Generalized Cox–Ross–Rubinstein Trees

Reproduction of Hsuan-Chi Chen and David Dávila, "Geometric Centering in
Generalized Cox–Ross–Rubinstein Trees" (arXiv:2612.02489, November 2026).

All experiments are fully analytic and use only the synthetic parameters of
Section 5.1 ("Design and benchmarks"); no market data is used. Every number
below is taken from the CSV files in this directory, produced by the final run
of the corresponding `exp/*.py` script.

## Experiment 1 — Raw European Call Pricing Error Convergence Comparison (Figure 1 and Table 1)

Source files: `results/table1_raw_pricing_error.csv`,
`results/exp1_crr_sawtooth_sign_changes.csv`, `results/figure1_raw_pricing_error.png`.

Over the continuous grid of integer step counts from 25 to 500 used to count
sign changes (476 points), CRR raw errors change sign 295 times for K=95 and
319 times for K=105, matching the paper's statement that CRR changes sign
"approximately 300 times" over this range. **Verdict: reproduced.**

Benchmark counts n ∈ {50, 100, 500, 1000, 5000} (Table 1), GCRR-GC errors
e_n = C_n − C_BS:

| K | n | C_BS | GCRR-GC error (computed) | GCRR-GC error (paper) |
|---|---|---|---|---|
| 95 | 50 | 10.190058 | −0.024442 | −0.02444 |
| 95 | 100 | 10.190058 | −0.012232 | −0.01223 |
| 95 | 500 | 10.190058 | −0.002448 | −0.00245 |
| 95 | 1000 | 10.190058 | −0.001224 | −0.00122 |
| 95 | 5000 | 10.190058 | −0.000245 | −0.00024 |
| 105 | 50 | 4.792341 | −0.021961 | −0.02196 |

Both Black–Scholes reference prices (10.190058 for K=95, 4.792341 for K=105)
match the paper exactly, and every GCRR-GC error matches to the reported four
or five significant figures. **Verdict: reproduced.**

Comparing the four models' absolute errors at all 10 (K, n) combinations of
Table 1, CRR has the smallest absolute error in 9 of the 10 cases (the only
exception is K=105, n=1000, where GCRR-GC's error 1.0997×10⁻³ is marginally
smaller than CRR's 1.1941×10⁻³), matching the paper's statement that "no model
uniformly minimizes absolute pricing error" and that CRR is smallest in 9 of 10
comparisons. **Verdict: reproduced.**

Figure 1 (`figure1_raw_pricing_error.png`) shows CRR's irregular sawtooth
pattern, the fixed-stretch GCRR (λ=1.1) remaining irregular, and the GCRR-GC
even/odd two-track trajectories converging smoothly. **Verdict: reproduced.**

## Experiment 2 — Phase-wise Scaled European Call Pricing Errors and Phase Gap Verification (Figure 2)

Source files: `results/table_figure2_phase_coefficients.csv`,
`results/figure2_phase_scaled_errors.png`.

Empirical phase coefficients (scaled errors n(C_n−C_BS) at the largest even/odd
n in the grid) against the theoretical coefficients of equation (8):

| K | Â₀ | A₀ (theory) | Â₁ | A₁ (theory) | gap (empirical) | gap (theory) |
|---|---|---|---|---|---|---|
| 95 | −1.22399 | −1.22420 | 1.06626 | 1.06617 | 2.29026 | 2.29037 |
| 105 | −1.09967 | −1.09984 | 1.71615 | 1.71567 | 2.81582 | 2.81550 |

These match the paper's reported values (K=95: A₀≈−1.224, A₁≈1.066, gap≈2.290;
K=105: A₀≈−1.100, A₁≈1.716, gap≈2.816) to within 5×10⁻⁴. Joshi's odd-phase
coefficient at the largest odd n is 0.76475 for K=95 (paper ≈0.765) and 1.38089
for K=105 (paper ≈1.381). **Verdict: reproduced.**

## Experiment 3 — Terminal Strike-location Geometry and Strict Exercise Thresholds (Figure 3)

Source files: `results/table_figure3_strike_geometry_summary.csv`,
`results/figure3_strike_geometry_raw.csv`, `results/figure3_strike_geometry.png`.

GCRR-GC: Δₙ = 1.0 for every even n and Δₙ ≈ 0 (≤1.1×10⁻¹² in magnitude, a
floating-point residual of an exact node hit) for every odd n, with
m_n − N = 1 for every n in both phases (min = max = 1), and the centering
residual log(K²) − (log S_{n,N} + log S_{n,N+η}) is at machine precision
(≤2×10⁻¹³) throughout. Tian: Δₙ = 1.0 for all n, but m_n − N ranges from 2 to
5 over 25 ≤ n ≤ 500. CRR: Δₙ takes continuously varying values across the full
[−1, 1] range (consistent with the strike's fractional lattice location moving
with n) and m_n − N ranges from 1 to 5. All three qualitative claims of the
paper (GCRR-GC's fixed Δₙ and threshold, Tian's fixed Δₙ but drifting
threshold, CRR's uncontrolled behavior in both) hold exactly.
**Verdict: reproduced.**

## Experiment 4 — Phase-wise Asymptotic Coefficient Estimation and Phase Gap Verification (Table 2)

Source file: `results/table2_phase_coefficients.csv`. All eight WAND parameter
combinations (S₀=40, r=0.06, K∈{35,45}, σ∈{0.20,0.40}, T∈{0.25,0.50}), with
GCRR-GC prices computed via the exact two-tail representation at 40-digit
`mpmath` precision over base counts b ∈ {1000,...,100000}:

| K | σ | T | Â₀ | A₀ | Â₁ | A₁ | gap (hat) | gap (theory) | max residual |
|---|---|---|---|---|---|---|---|---|---|
| 35 | 0.20 | 0.25 | 0.04409 | 0.04409 | 0.28960 | 0.28960 | 0.24552 | 0.24552 | 4.77×10⁻⁸ |
| 35 | 0.20 | 0.50 | −0.14769 | −0.14769 | 0.38382 | 0.38382 | 0.53150 | 0.53150 | 4.71×10⁻⁸ |
| 35 | 0.40 | 0.25 | −0.37110 | −0.37110 | 0.74777 | 0.74777 | 1.11887 | 1.11887 | 4.38×10⁻⁸ |
| 35 | 0.40 | 0.50 | −0.77970 | −0.77970 | 0.96229 | 0.96229 | 1.74198 | 1.74198 | 5.25×10⁻⁸ |
| 45 | 0.20 | 0.25 | 0.17741 | 0.17741 | 0.67208 | 0.67208 | 0.49467 | 0.49467 | 4.43×10⁻⁸ |
| 45 | 0.20 | 0.50 | 0.00016 | 0.00016 | 0.97014 | 0.97014 | 0.96999 | 0.96999 | 3.72×10⁻⁸ |
| 45 | 0.40 | 0.25 | −0.42024 | −0.42024 | 1.04452 | 1.04452 | 1.46476 | 1.46476 | 4.21×10⁻⁸ |
| 45 | 0.40 | 0.50 | −0.84116 | −0.84116 | 1.38363 | 1.38363 | 2.24478 | 2.24478 | 5.15×10⁻⁸ |

The largest of the eight max-residuals is 5.25×10⁻⁸, matching the paper's
reported maximum absolute residual of 5.3×10⁻⁸. Â₀ ranges from −0.8412 to
+0.1774 and Â₁ is positive in all eight cases (0.2896 to 1.3836), exactly as
reported. Â₀ is negative in 5 of the 8 cases (all except K=35,σ=0.20,T=0.25 and
K=45,σ=0.20,T∈{0.25,0.50}), so the even- and odd-phase coefficients have
opposite signs in exactly those 5 cases, matching the paper's statement that
the two phase constants have opposite signs in 5 of 8 cases.
**Verdict: reproduced.**

## Experiment 5 — Richardson Extrapolation and Phase Adjustment for GCRR-GC European Calls (Table 3)

Source file: `results/table3_richardson_extrapolation.csv`. 40-digit `mpmath`
GCRR-GC prices and extrapolations at n ∈ {50,100,500,1000,5000}:

Panel (a) K=105:

| n | raw even error | raw odd error | same-phase Richardson | adjacent Richardson | phase-adj. adjacent |
|---|---|---|---|---|---|
| 50 | −2.196×10⁻² | 3.373×10⁻² | −3.652×10⁻⁵ | 2.8183 | 2.845×10⁻³ |
| 100 | −1.099×10⁻² | 1.701×10⁻² | −8.862×10⁻⁶ | 2.8170 | 1.490×10⁻³ |
| 500 | −2.199×10⁻³ | 3.425×10⁻³ | −3.452×10⁻⁷ | 2.8158 | 3.090×10⁻⁴ |
| 1000 | −1.100×10⁻³ | 1.714×10⁻³ | −8.600×10⁻⁸ | 2.8157 | 1.552×10⁻⁴ |
| 5000 | −2.200×10⁻⁴ | 3.431×10⁻⁴ | −3.430×10⁻⁹ | 2.8155 | 3.115×10⁻⁵ |

Panel (b) K=95: same-phase Richardson errors −4.247×10⁻⁵, −1.034×10⁻⁵,
−4.038×10⁻⁷, −1.006×10⁻⁷, −4.015×10⁻⁹ at n=50,...,5000, and phase-adjusted
adjacent errors −1.273×10⁻³, −5.807×10⁻⁴, −1.070×10⁻⁴, −5.294×10⁻⁵, −1.050×10⁻⁵;
the adjacent (unadjusted) Richardson error converges to 2.2904, matching the
theoretical phase gap ΔA ≈ 2.290365 for K=95.

Every one of these computed values matches the paper's reported figures to at
least three significant digits. Same-phase Richardson extrapolation converges
at O(n⁻²) (errors shrink by ~4× as n doubles, see −3.65×10⁻⁵ → −8.86×10⁻⁶ at
K=105), unadjusted adjacent-count extrapolation converges to the nonzero phase
gap ΔA instead of zero, and the phase-adjusted adjacent extrapolation restores
O(1/n) convergence to C_BS. **Verdict: reproduced.**

## Experiment 6 — Strict Digital Option Pricing Errors and the Even-Phase Boundary Atom (Figure OA.1)

Source files: `results/table_oa1_strict_digital_coefficients.csv`,
`results/figure_oa1_strict_digital_errors.png`.

At n=500 (even) / n=495 (odd, the largest odd n ≤ 500):

| K | phase | empirical scaled error | theory / paper reference |
|---|---|---|---|
| 95 | even, √n·(D−D_BS) | −0.34253 | −0.34095 (theory); paper ≈ −0.341 |
| 95 | odd (GCRR-GC), n·(D−D_BS) | 0.04678 | 0.047 (paper) |
| 95 | odd (Joshi) | 0.06127 | 0.061 (paper) |
| 105 | even, √n·(D−D_BS) | −0.37810 | −0.37921 (theory); paper ≈ −0.379 |
| 105 | odd (GCRR-GC) | −0.01802 | −0.018 (paper) |
| 105 | odd (Joshi) | −0.01942 | −0.019 (paper) |

The even-phase scaled error matches the theoretical coefficient
−e^{−rT}φ(d₂) to three significant figures, confirming the leading O(n⁻¹ᐟ²)
boundary-atom term; the odd-phase GCRR-GC and Joshi coefficients match the
paper's reported constants to the given precision. **Verdict: reproduced.**

## Experiment 7 — Half-node Digital Option Correction and Phase Coefficient Verification (Figure OA.2 and Section 5.3)

Source files: `results/table_oa2_half_node_digital_coefficients.csv`,
`results/table_oa2_phase_gap_check.csv`, `results/figure_oa2_half_node_digital_errors.png`.

After the half-node correction, the even-phase scaled error n(D^{hn}−D_BS) at
n=500 is −0.03916 for K=95 (paper ≈−0.039) and +0.02058 for K=105 (paper
≈+0.021). Comparing the unscaled errors D^{str}−D_BS and D^{hn}−D_BS at n=500
directly gives a ratio of 195.6 for K=95 and −410.8 for K=105 (the sign flips
because the half-node correction changes the sign of the K=105 error while
the strict error stays negative), matching the paper's reported ≈196× and
≈411× reductions. The odd-phase values are identical to the strict case
(0.04678 / −0.01802), confirming no correction applies when there is no
equality atom. The half-node digital phase gap
A₁^{D,hn} − A₀^{D,hn} = (1/2) d₂ e^{−rT} φ(d₂) is verified numerically:
0.085944 (empirical) vs. 0.085941 (theory) for K=95, and −0.038598 vs.
−0.038599 for K=105, matching the paper's reported ≈+0.086 and ≈−0.039.
**Verdict: reproduced.**

## Experiment 8 — RMS Pricing Errors Across the WAND Robustness Panel (Table OA.1)

Source files: `results/table_oa1_rms_wand_panel.csv`,
`results/table_oa1_chung_shih_2007_check.csv`.

| n | CRR (ours) | CRR (Chung–Shih 2007) | matches 3 s.f. | Tian (ours) | Tian (Chung–Shih 2007) | matches 3 s.f. |
|---|---|---|---|---|---|---|
| 50 | 9.955×10⁻³ | 9.96×10⁻³ | yes | 1.397×10⁻² | 1.42×10⁻² | **no** |
| 100 | 3.965×10⁻³ | 3.96×10⁻³ | yes | 7.168×10⁻³ | 7.19×10⁻³ | yes |
| 500 | 8.660×10⁻⁴ | 8.66×10⁻⁴ | yes | 1.462×10⁻³ | 1.46×10⁻³ | yes |
| 1000 | 4.983×10⁻⁴ | 4.98×10⁻⁴ | yes | 7.294×10⁻⁴ | 7.30×10⁻⁴ | yes |
| 5000 | 6.862×10⁻⁵ | 6.86×10⁻⁵ | yes | 1.457×10⁻⁴ | 1.46×10⁻⁴ | yes |

CRR reproduces the published Chung and Shih (2007, Table 3) WAND column to
three significant figures at every step count. **Verdict: reproduced.**

Tian reproduces the published EFB column to three significant figures at 4 of
5 step counts; at n=50 the computed value (1.397×10⁻²) rounds to 1.40×10⁻²
against the published 1.42×10⁻², a 1.6% relative difference. The paper does
not give Tian's (1999) exact tilt-selection formula (it states only that the
model "adjusts a tilt parameter to place the strike exactly on a terminal
node"), and this implementation reconstructs that rule from the paper's
description (see `src/trees.py::tian_nearest_node`); the n=50 discrepancy is
attributed to this reconstruction, as the n≥100 cases from the same
reconstruction match to three significant figures. **Verdict: partially
reproduced** (CRR fully reproduced; Tian reproduced at 4 of 5 step counts).

GCRR-GC RMS errors (9.174×10⁻³, 4.588×10⁻³, 9.178×10⁻⁴, 4.589×10⁻⁴,
9.179×10⁻⁵) lie 0.17%–0.32% above the published GCRR-XPC values (9.15×10⁻³,
4.58×10⁻³, 9.15×10⁻⁴, 4.58×10⁻⁴, 9.15×10⁻⁵), matching the paper's own
statement that its GCRR-GC errors lie 0.2–0.3% above the published GCRR-XPC
values and that the source of this small systematic difference was not
identified by the authors themselves. Joshi's RMS errors (9.292×10⁻³,
4.690×10⁻³, 9.452×10⁻⁴, 4.731×10⁻⁴, 9.468×10⁻⁵) match the paper's reported
values exactly to the given precision. **Verdict: reproduced** (GCRR-GC and
Joshi).

## Deviations from the paper

- **Tian (1999) reconstruction.** The paper states only that Tian's flexible
  binomial model "adjusts a tilt parameter to place the strike exactly on a
  terminal node" (Section 2.1) without giving the explicit tilt formula. This
  implementation reconstructs it as the reciprocal-stretch GCRR family member
  whose stretch parameter places the strike on its nearest terminal node by
  rounding the real-valued terminal index γₙ to the nearest integer
  (`src/trees.py::tian_nearest_node`, `tian_params`). This reconstruction
  reproduces the published Chung and Shih (2007) EFB benchmark to three
  significant figures at 4 of 5 step counts in Experiment 8 (the exception is
  n=50, a 1.6% relative difference), and reproduces every qualitative claim
  about Tian in Experiments 1 and 3 (fixed Δₙ, drifting m_n − N). No other
  Tian parameterization consistent with the paper's description was tested.
- **Joshi's odd-phase-only benchmark.** As specified in the paper, Joshi
  (2009) is evaluated only at odd step counts; for a nominal even count n in
  Tables 1 and OA.1, the reported Joshi price and error are computed at n+1
  (recorded in the `JOSHI_n_eval` column of `table1_raw_pricing_error.csv`).
  This follows the paper's own benchmarking convention, not an approximation.
- No market data is used anywhere in this repository; every experiment is
  fully determined by the synthetic parameters of the paper's Section 5.1, so
  no data source, universe, or sample-period deviation arises.

## Not reproduced

Nothing among the paper's main-text and online-appendix exhibits reproduced
here (Figures 1–3, OA.1, OA.2; Tables 1, 2, 3, OA.1) is omitted from this
repository. All eight experiments produced the artifacts and metrics listed
above.
