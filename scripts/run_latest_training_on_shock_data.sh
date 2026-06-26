#!/usr/bin/env bash
set -euo pipefail

SAMPLES="${SAMPLES:-2000}"
BATCH_SIZE="${BATCH_SIZE:-128}"
CUTOFF="${CUTOFF:-0.5}"
OUTPUT_DIR="${OUTPUT_DIR:-sampled_phase_fractions/latest_training_shock_data}"

DATA_FILES=(
  "data-plagio-collapsed.shockNEMD_x2y2z12.data"
  "albite-data101.shockNEMD_x3y2z8.data"
  "data-anorthite.shockNEMD_x2y2z7.data"
)

python mlsi_cpu_sample_phase_fractions.py \
  "${DATA_FILES[@]}" \
  --training-dir training \
  --samples "${SAMPLES}" \
  --batch-size "${BATCH_SIZE}" \
  --cutoff "${CUTOFF}" \
  --uniform-types \
  --output-dir "${OUTPUT_DIR}"
