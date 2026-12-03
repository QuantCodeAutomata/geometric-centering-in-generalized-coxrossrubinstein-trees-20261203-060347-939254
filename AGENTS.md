# AGENTS.md

Guide for coding agents and contributors working in this repository.

## What this repository implements

A reproduction of the numerical experiments in Hsuan-Chi Chen and David
Dávila, "Geometric Centering in Generalized Cox–Ross–Rubinstein Trees"
(arXiv:2612.02489, November 2026). The paper studies the convergence of
binomial-tree option pricing errors and introduces a generalized
Cox–Ross–Rubinstein (GCRR) tree with a geometric-centering condition
(GCRR-GC) that places the strike exactly on, or symmetrically between, the
central terminal node(s) of the lattice. All eight experiments in this
repository price European vanilla and digital options on the synthetic
parameter sets given in the paper's Section 5.1; no market data of any kind
is used, so there is no data-loading module in this repository.

## Layout

- `src/` — flat library modules: binomial tree parameterizations (CRR,
  fixed-stretch GCRR, GCRR-GC, Tian 1999, Joshi 2009) and the backward-
  induction pricer (`trees.py`), Black-Scholes reference prices
  (`black_scholes.py`), strike-location geometry diagnostics (`geometry.py`),
  40-digit `mpmath` exact two-tail GCRR-GC pricing (`highprec.py`),
  theoretical asymptotic phase coefficients from equation (8) and Appendix
  A.3 (`theory.py`), Richardson extrapolation and phase adjustment
  (`richardson.py`), strict and half-node digital option pricing
  (`digital.py`), shared step-count grids (`grids.py`), and all experiment
  parameters as module-level variables (`config.py`).
- `exp/` — one script per experiment (`exp1_raw_pricing_error.py` through
  `exp8_rms_wand_panel.py`), each runnable as `python -m exp.<name>` and each
  calling only the `src/` functions, writing its tables and figures directly
  into `results/`.
- `tests/` — pytest unit tests for every `src/` module, run on small synthetic
  inputs and closed-form checks (no market data, so no `market_data` marker is
  used in this repository).
- `results/` — the aggregate CSV tables and static PNG figures produced by
  the experiments, plus `results/RESULTS.md` comparing every reproduced
  number against the paper.
- `data/` — contains only an empty `__init__.py`. No experiment in this
  selection uses market data or randomly generated synthetic data; every
  parameter (spot, strike, rate, volatility, maturity, step counts) is a
  fixed constant from the paper's Section 5.1, stored in `src/config.py`.

## Commands

Setup:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Tests:

```bash
python -m pytest
```

(There are no `market_data`-marked tests in this repository, so
`python -m pytest -m "not market_data"` and `python -m pytest` run the same
suite.)

Experiments (each writes into `results/`):

```bash
python -m exp.exp1_raw_pricing_error
python -m exp.exp2_phase_scaled_errors
python -m exp.exp3_strike_geometry
python -m exp.exp4_phase_coefficient_estimation
python -m exp.exp5_richardson_extrapolation
python -m exp.exp6_strict_digital_errors
python -m exp.exp7_half_node_digital_errors
python -m exp.exp8_rms_wand_panel
```

Or run everything with `./reproduce.sh` from the repository root.

`exp4_phase_coefficient_estimation` and `exp5_richardson_extrapolation` use
40-digit `mpmath` arithmetic over step counts up to 100,001 and 5,001
respectively (Section 5.1) and take a few minutes; the rest run in seconds.

## Conventions

- All experiment parameters live only in `src/config.py` as module-level
  UPPER_CASE variables, grouped by experiment, each with a comment on its
  meaning, unit, and source (a paper section/equation, or "not specified in
  the paper"). No parameter is hard-coded inside `exp/` or `src/` modules.
  Where the paper leaves a formula ambiguous (for example Tian's (1999)
  flexible binomial tilt), the implemented formula and its source are
  documented in a code comment, and the corresponding interpretation is
  recorded in `results/RESULTS.md`.
- Data handling: this repository uses no external data source. No
  `data_loader.py` or `generate_synthetic.py` is included because no
  experiment requires market data or randomly generated synthetic data; all
  inputs are the paper's fixed numerical constants.
- No API keys are used anywhere in this repository.
- After rerunning any experiment command, the corresponding files in
  `results/` are overwritten. The numbers and verdicts in
  `results/RESULTS.md` are not regenerated automatically — check them
  against the new files and update them by hand after a rerun.
- Keep new library code in flat modules directly under `src/`; keep
  experiment scripts only in `exp/`; keep all tests only in `tests/`. Do not
  modify `sys.path` in code; run experiments and tests as package modules
  from the repository root.
