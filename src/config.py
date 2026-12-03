"""Module-level configuration for all experiments.

All numerical values come from Chen and Davila, "Geometric Centering in
Generalized Cox-Ross-Rubinstein Trees" (November 2026), Section 5.1 ("Design
and benchmarks") unless otherwise noted. No market data is used anywhere in
this repository: every experiment prices options under the risk-neutral
binomial and Black-Scholes models with the synthetic parameters given in the
paper.
"""

# --- Primary case (Figures 1-3, OA.1-OA.2, Table 1) --------------------
# Section 5.1: "The primary cases use S0=100, K in {95,105}, r=0.06,
# sigma=0.20, T=0.5, with 25 <= n <= 500 for Figures 1-3 and OA.1-OA.2."
S0_PRIMARY = 100.0        # initial stock price, USD
R_PRIMARY = 0.06          # continuously compounded risk-free rate, annualized
SIGMA_PRIMARY = 0.20      # annualized volatility
T_PRIMARY = 0.5           # maturity, years
STRIKES_PRIMARY = [95.0, 105.0]  # in-the-money and out-of-the-money strikes

# Step-count grid for Figures 1, 2, 3, OA.1, OA.2 (Section 5.1)
N_GRID_START = 25
N_GRID_STOP = 500
N_GRID_STEP = 5

# Figure 1/2 marker spacing: "Markers are displayed at every sixth plotted
# point" (Figure 1 caption, page 11).
FIGURE_MARKER_EVERY = 6

# Benchmark step counts for Table 1 and Table 3 (Section 5.1): "Tables 1 and
# 3 use benchmark counts n in {50,100,500,1000,5000}, with n+1 and n+2 where
# required by the benchmark or extrapolation method."
N_BENCHMARK = [50, 100, 500, 1000, 5000]

# Fixed-stretch GCRR tilt used as a control in Figure 1 (Section 5.1):
# "A fixed-stretch GCRR tree with constant lambda = 1.1."
FIXED_STRETCH_LAMBDA = 1.1

# --- WAND-style robustness panel (Table 2, Table OA.1) ------------------
# Section 5.1: "S0=40, r=0.06, K in {35,45}, sigma in {0.20,0.40},
# T in {0.25,0.50}" (Widdicks, Andricopoulos, Newton and Duck, 2002 design).
S0_WAND = 40.0
R_WAND = 0.06
K_WAND = [35.0, 45.0]
SIGMA_WAND = [0.20, 0.40]
T_WAND = [0.25, 0.50]

# Table 2 base step counts (Section 5.1): "Table 2 estimates the phase-wise
# asymptotic coefficients using base step counts
# b in {1000,2000,5000,10000,20000,50000,100000}, with n = b + eta for
# eta in {0,1}."
TABLE2_BASE_COUNTS_PAPER = [1000, 2000, 5000, 10000, 20000, 50000, 100000]
# Executed configuration: identical to the paper value. The least-squares fit
# over 7 points per phase and 8 parameter combinations is computationally
# light even at 40-digit mpmath precision, so no reduction is required.
TABLE2_BASE_COUNTS_RUN = TABLE2_BASE_COUNTS_PAPER

# Table OA.1 RMS panel uses the same benchmark counts as Table 1 (Online
# Appendix OA.2): n in {50,100,500,1000,5000}.
TABLE_OA1_N = [50, 100, 500, 1000, 5000]

# High-precision arithmetic (Section 5.1): "Tables 2 and 3 employ the exact
# two-tail representation of Proposition 3.1, with tree parameters, binomial
# probabilities, and option prices computed using 40-digit arithmetic in
# mpmath."
MPMATH_DPS = 40

# Digital-option step-count grid (Online Appendix, Figure OA.1 caption):
# n from 25 to 500, same grid as Figures 1-2.
DIGITAL_N_GRID_START = N_GRID_START
DIGITAL_N_GRID_STOP = N_GRID_STOP
DIGITAL_N_GRID_STEP = N_GRID_STEP

# Figure OA.2 / Section 5.3 half-node digital grid: "n from 50 to 500 (even
# and odd)" -- a coarser benchmark-style grid is used for the printed table,
# the full Figure OA.1 grid is reused for the plotted panels.
HALF_NODE_N_GRID_START = 50
HALF_NODE_N_GRID_STOP = 500
HALF_NODE_N_GRID_STEP = 5

# Verification step count used in Section 5.3 for the digital scaled-error
# coefficients: "at n=500".
DIGITAL_VERIFICATION_N = 500
