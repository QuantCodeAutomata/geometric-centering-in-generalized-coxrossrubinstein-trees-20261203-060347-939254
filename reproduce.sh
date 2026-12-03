#!/usr/bin/env bash
# Runs the test suite and every experiment of the reproduction of
# Chen and Davila, "Geometric Centering in Generalized Cox-Ross-Rubinstein
# Trees" (arXiv:2612.02489, November 2026).
set -uo pipefail

cd "$(dirname "$0")"

echo "=== Running tests ==="
python -m pytest || exit 1

echo "=== Running experiments ==="
python -m exp.exp1_raw_pricing_error
python -m exp.exp2_phase_scaled_errors
python -m exp.exp3_strike_geometry
python -m exp.exp4_phase_coefficient_estimation
python -m exp.exp5_richardson_extrapolation
python -m exp.exp6_strict_digital_errors
python -m exp.exp7_half_node_digital_errors
python -m exp.exp8_rms_wand_panel

echo "=== Done. See results/ for tables and figures. ==="
