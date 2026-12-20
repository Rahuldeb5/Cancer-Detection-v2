#!/bin/bash
# TotalSeg organ masks (organs only) for the Merlin pancreas pool, on deep. Run from the repo root inside tmux:
#   src/audit/run_totalseg_merlin_pancreas.sh <gpu>      (one process per GPU; they share one queue of ID chunks)
# The queue is <out>/queue/*.txt (10 study_ids per file, group A first). A GPU claims a chunk by moving it to claimed/.
# Finished masks are skipped, so after a crash move the files in claimed/ back to queue/ and start again.
cd /home/admin/ssd/Cancer-Detection-v2 || exit 1
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$1 TOTALSEG_HOME_DIR=$PWD/totalseg_home
OUT=nnUNetv2/organ_masks/totalseg_2.18.0_merlin_pancreas
mkdir -p $OUT/claimed
while f=$(ls $OUT/queue | head -1); [ -n "$f" ]; do
  mv "$OUT/queue/$f" "$OUT/claimed/$f" 2>/dev/null || continue
  .venv_totalseg/bin/python src/totalseg/run_totalseg.py --input_dir nnUNetv2/merlin_pool/pancreas \
    --output_dir $OUT --device gpu --ids $(cat "$OUT/claimed/$f") || exit 1
done
echo "GPU $1: queue empty"
