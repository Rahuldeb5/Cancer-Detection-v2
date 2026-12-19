#!/usr/bin/env bash
# Plan/preprocess (optional), train sequentially, and export nnU-Net models for one seed.
#
# Usage:  nohup src/nnunet/train_seed.sh <seed> [--skip-preprocess] [organ digits, default "1 2 3"] &
#   e.g.  src/nnunet/train_seed.sh 0
#         src/nnunet/train_seed.sh 0 --skip-preprocess 2 3
#         TRAINER=nnUNetTrainer_100epochs src/nnunet/train_seed.sh 0 --skip-preprocess 3
#         PREPROCESS_NP=2 src/nnunet/train_seed.sh 2      # more preprocessing workers (watch RAM)
set -euo pipefail
SEED=$1; shift
PREPROCESS=1
if [[ "${1:-}" == "--skip-preprocess" ]]; then PREPROCESS=0; shift; fi
DIGITS=${*:-"1 2 3"}

source "$(dirname "$0")/env.sh"
CONFIG=3d_fullres
DEFAULT_TRAINER=nnUNetTrainer_250epochs
TRAINER=${TRAINER:-$DEFAULT_TRAINER}
# non-default trainers get a suffix on logs / zips so they never overwrite the 250-epoch models
SUFFIX=""; [[ $TRAINER != "$DEFAULT_TRAINER" ]] && SUFFIX="__${TRAINER}"
FOLD=all
LOG=$NNUNET_ROOT/logs
mkdir -p "$LOG" "$NNUNET_ROOT/exports"

IDS=(); for d in $DIGITS; do IDS+=("1${SEED}${d}"); done
echo "[$(date)] seed $SEED datasets ${IDS[*]}"

# Preprocessing workers. 1 by default: resampling a ~580M-voxel scan (e.g. BDMAP_00000281,
# 2572 slices) peaks at ~12.5 GB in one worker; -np 3 OOM-killed the WSL VM on seed 1.
PREPROCESS_NP=${PREPROCESS_NP:-1}
if [[ $PREPROCESS == 1 ]]; then
  nnUNetv2_plan_and_preprocess -d "${IDS[@]}" -c $CONFIG --verify_dataset_integrity -np $PREPROCESS_NP \
    2>&1 | tee "$LOG/plan_preprocess_seed${SEED}.log"
fi

for id in "${IDS[@]}"; do
  name=$(basename "$(ls -d "$nnUNet_raw"/Dataset${id}_*)")
  if [[ -f "$nnUNet_results/$name/${TRAINER}__nnUNetPlans__${CONFIG}/fold_${FOLD}/checkpoint_final.pth" ]]; then
    echo "[$(date)] $id already has checkpoint_final.pth, skipping training"
  else
    # an interrupted run resumes from its last checkpoint instead of starting over
    RESUME=(); [[ -f "$nnUNet_results/$name/${TRAINER}__nnUNetPlans__${CONFIG}/fold_${FOLD}/checkpoint_latest.pth" ]] && RESUME=(--c)
    echo "[$(date)] training $id ${RESUME[*]}"
    python "$(dirname "$0")/train_no_final_val.py" "$id" $CONFIG $FOLD -tr $TRAINER "${RESUME[@]}" 2>&1 | tee -a "$LOG/train_${id}${SUFFIX}.log"
  fi
  nnUNetv2_export_model_to_zip -d "$id" -o "$NNUNET_ROOT/exports/${name}${SUFFIX}.zip" \
    -c $CONFIG -tr $TRAINER -f $FOLD 2>&1 | tee -a "$LOG/train_${id}${SUFFIX}.log"
  echo "[$(date)] done $id"
done
echo "[$(date)] all done"
