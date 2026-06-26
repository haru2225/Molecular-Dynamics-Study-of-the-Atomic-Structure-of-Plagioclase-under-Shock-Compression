#!/usr/bin/env bash
set -euo pipefail

POINTS=64
DATA_LINK="md_training_data"
DATA_SOURCE="md_training_data8"
OUT_DIR="1000000_${POINTS}"
LOG_DIR="logs"

PHASES=(
  Amorphous
  Coesite
  Jadeite
  Melt
  Plagioclase
  Quartz
  Stishovite
  cacl2_type_sio2
  cristobalite
  hollandite_type_feldspar
  lingunite
  moganite
  seifertite
  tissintite
  tridymite
)

mkdir -p "${LOG_DIR}"

if [[ ! -e "${DATA_LINK}" ]]; then
  ln -s "${DATA_SOURCE}" "${DATA_LINK}"
fi

echo "Started: $(date)"
echo "Working directory: $(pwd)"
echo "Points: ${POINTS}"
df -h .

for phase in "${PHASES[@]}"; do
  npy="${OUT_DIR}/training_${phase}_1000000_${POINTS}.npy"
  json="${OUT_DIR}/training_${phase}_1000000_${POINTS}.json"
  if [[ -s "${npy}" && -s "${json}" ]]; then
    echo "=== skip ${phase}, already complete ==="
  else
    echo "=== extract ${phase} ${POINTS} ==="
    PYTHONUNBUFFERED=1 python extract_data.py "${phase}" "${POINTS}" 2>&1 | tee "${LOG_DIR}/extract_${phase}_${POINTS}.log"
  fi
  df -h .
done

if [[ -s "${OUT_DIR}/numpy_data.h5" && -s "${OUT_DIR}/rev_mapping.json" ]]; then
  echo "=== skip h5 packing, already complete ==="
else
  echo "=== pack numpy data to h5 ==="
  PYTHONUNBUFFERED=1 python numpy_data_to_h5.py "${OUT_DIR}" 2>&1 | tee "${LOG_DIR}/numpy_data_to_h5_${POINTS}.log"
fi
df -h .

echo "=== train DGCNN ${POINTS} point model ==="
CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}" PYTHONUNBUFFERED=1 python train_pytorch.py "${POINTS}" 2>&1 | tee "${LOG_DIR}/train_${POINTS}.log"

echo "Finished: $(date)"
