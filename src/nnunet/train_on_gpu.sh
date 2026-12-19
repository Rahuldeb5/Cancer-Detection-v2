#!/usr/bin/env bash
# Train one nnU-Net model on one GPU of deep, then export it.
#   start : src/nnunet/train_on_gpu.sh <dataset_id> <gpu>
#   resume: src/nnunet/train_on_gpu.sh <dataset_id> <gpu> --c     (from checkpoint_latest.pth)
# Run inside tmux, e.g.  tmux new -d -s seed1_liver "src/nnunet/train_on_gpu.sh 112 0"
# Pause: Ctrl-C in the tmux session (or tmux kill-session -t seed1_liver). Checkpoint every nnUNet_save_every=10 epochs.
set -euo pipefail
cd "$(dirname "$0")"
source ./env.sh
ID=$1; GPU=$2; shift 2
export CUDA_VISIBLE_DEVICES=$GPU
TR=${TRAINER:-nnUNetTrainer_250epochs}
# torch.compile (Triton) needs compute capability >= 7.0: on for the 2080 Tis, off for the 1080 Tis
CAP=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader -i "$GPU")
if [[ -z "${nnUNet_compile_override:-}" ]]; then
  if awk "BEGIN{exit !($CAP >= 7.0)}"; then export nnUNet_compile=t; else export nnUNet_compile=f; fi
fi
mkdir -p "$NNUNET_ROOT/logs" "$NNUNET_ROOT/exports"
LOG=$NNUNET_ROOT/logs/train_${ID}_${TR}.log
name=$(basename "$(ls -d "$nnUNet_preprocessed"/Dataset${ID}_*)")
FOLD_DIR=$nnUNet_results/$name/${TR}__nnUNetPlans__3d_fullres/fold_all
if [[ " $* " != *" --c "* ]] && compgen -G "$FOLD_DIR/checkpoint_*.pth" > /dev/null; then
  echo "ERROR: $FOLD_DIR already has checkpoints; add --c to resume, or move the folder away to retrain" >&2; exit 1
fi
SUFFIX=""; [[ $TR != nnUNetTrainer_250epochs ]] && SUFFIX="__${TR}"   # never overwrite the 250-epoch zip
echo "[$(date)] start id=$ID gpu=$GPU ($(nvidia-smi --query-gpu=name --format=csv,noheader -i "$GPU"), sm $CAP) compile=$nnUNet_compile DA=$nnUNet_n_proc_DA save_every=$nnUNet_save_every args=$*" | tee -a "$LOG"
python ./train_no_final_val.py "$ID" 3d_fullres all -tr "$TR" "$@" 2>&1 | tee -a "$LOG"
nnUNetv2_export_model_to_zip -d "$ID" -o "$NNUNET_ROOT/exports/${name}${SUFFIX}.zip" -c 3d_fullres -tr "$TR" -f all 2>&1 | tee -a "$LOG"
echo "[$(date)] done id=$ID" | tee -a "$LOG"
