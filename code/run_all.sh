#!/usr/bin/env bash
# Rebuilds every number and figure in the v13 manuscript from the nine raw logs.
set -euo pipefail
cd "$(dirname "$0")"
python3 biochar_pipeline.py        # v12 development-set analysis: results/results.json, Figures 2-8 source images
python3 v13_validation.py          # v13 analyses (nested leave-one-burn-out, baselines, timing, sensors, nulls): results/v13_results.json
python3 v13_figures.py             # Figure 4 and Supplementary Figures S5, S6
python3 v13_artisan.py             # cross-artisan analysis (A: Burns 1-3, B: 4-6, C: 7-8): results/artisan/
