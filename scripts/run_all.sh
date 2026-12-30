#!/usr/bin/env bash
set -euo pipefail
python3 scripts/analyze_cnau_240.py
python3 scripts/generate_extra_figures.py
python3 scripts/generate_comparison_figure.py
python3 scripts/analyze_dirac_flau_pes.py
python3 thermochrom_mc/thermochrom_mc.py --out figures/gold_thermochrom_predictions.png --csv thermochrom_mc/thermochrom_results.csv
python3 scripts/generate_thermochrom_curve.py
python3 scripts/build_master_summary.py
echo "ALL SCRIPTS COMPLETED CLEANLY."
