# Geometric Centering in Generalized Cox–Ross–Rubinstein Trees

Reproduction of the numerical experiments in Hsuan-Chi Chen and David Dávila,
"Geometric Centering in Generalized Cox–Ross–Rubinstein Trees" (arXiv:2612.02489,
November 2026).

The paper studies binomial-tree pricing error convergence and introduces a
generalized Cox–Ross–Rubinstein (GCRR) tree with a parity-free geometric-center
condition (GCRR-GC): the strike is placed exactly on the central terminal node
for even step counts and at the geometric midpoint of the two central nodes for
odd step counts. All experiments below price European vanilla and digital
options on synthetic parameter sets stated in the paper's Section 5.1; no
market data of any kind is used anywhere in this repository.

## Repository layout

```
src/            Binomial tree parameterizations, Black-Scholes pricing,
                strike-location geometry diagnostics, high-precision
                (mpmath, 40 digits) GCRR-GC pricing, theoretical asymptotic
                coefficients, Richardson extrapolation, digital-option pricing,
                and module-level experiment configuration (src/config.py)
exp/            One script per experiment, runnable as `python -m exp.<name>`
tests/          pytest unit tests for every src/ module
results/        Aggregate tables (.csv) and static figures (.png) produced by
                the experiments
data/           Empty package (no market data is used; see below)
```

## Setup

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

No API keys or environment variables are required: every experiment is fully
analytic and uses only the synthetic parameters given in the paper.

## Running the tests

```bash
python -m pytest
```

## Running the experiments

Each experiment is runnable from the repository root and writes its tables and
figures directly into `results/`:

```bash
python -m exp.exp1_raw_pricing_error           # Figure 1 and Table 1
python -m exp.exp2_phase_scaled_errors         # Figure 2
python -m exp.exp3_strike_geometry             # Figure 3
python -m exp.exp4_phase_coefficient_estimation  # Table 2
python -m exp.exp5_richardson_extrapolation    # Table 3
python -m exp.exp6_strict_digital_errors       # Figure OA.1
python -m exp.exp7_half_node_digital_errors    # Figure OA.2
python -m exp.exp8_rms_wand_panel              # Table OA.1
```

`exp4_phase_coefficient_estimation` and `exp5_richardson_extrapolation` use
40-digit `mpmath` arithmetic as specified in Section 5.1 and take a few minutes
each because of the large step counts in the WAND panel (up to 100,001) and the
benchmark counts (up to 5,001); all other experiments run in seconds.

See `results/RESULTS.md` for the comparison of every reproduced number against
the paper's reported values, with a verdict for each metric and the
"Deviations from the paper" and "Not reproduced" sections.
