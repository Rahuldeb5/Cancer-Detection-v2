#!/bin/bash
# Teacher 303 on the 149 solid add-on scans (same settings as step 1 of run_503_seed0.sh). Run inside tmux on deep:
#   src/nnunet/run_303_addon.sh <gpu>
#   1. re-predict 2 of the original 997 scans and compare with the saved outputs (stops if they differ)
#   2. predict the add-on scans into <...>__seg_addon (the original __seg folder is never written)
#   3. check the outputs, then link all 1,146 predictions in <...>__seg_all (relative links)
# Resumable: start it again after a crash. Log: nnUNetv2/logs/run_303_addon.log
set -uo pipefail
cd /home/admin/ssd/Cancer-Detection-v2
source src/nnunet/env.sh
export MEMGUARD_SLOTS=2 MEMGUARD_RESERVE_GB=4 CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$1
N=$NNUNET_ROOT; LOG=$N/logs/run_303_addon.log; S=src/nnunet; POOL=$N/merlin_pool/pancreas_all
B=$N/merlin_predictions/pancreas/Dataset303_Seed0PancreasOrganMC__nnUNetTrainer_250epochs__seg
log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
die() { log "ERROR: $*"; exit 1; }
predict() { python $S/predict_compact.py -i $POOL -o $1 -d 303 -tr nnUNetTrainer_250epochs --lesion_channel 2 --save_seg --save_logit \
  --ids_file $2 --tag gpu$CUDA_VISIBLE_DEVICES >> $N/logs/merlin_303_addon.log 2>&1; }

log "start on GPU $1: $(nvidia-smi -i $1 --query-gpu=name --format=csv,noheader)"
V=$N/predictions/_verify_303_addon; mkdir -p $V ${B}_addon ${B}_all
CHK="AC4213800 AC4213e34"; echo $CHK > $V/ids.txt
log "1. reproducibility check: $CHK"
predict $V/new $V/ids.txt || die "check prediction failed (logs/merlin_303_addon.log)"
python $S/check_predictions.py --compare $B $V/new --ids $CHK 2>&1 | tee -a "$LOG" || die "outputs differ from the saved ones"

IDS=${B}_addon/ids.txt
comm -13 <(ls $N/merlin_pool/pancreas | sort) <(ls $POOL | sort) | sed 's/_0000.nii.gz//' > $IDS
[[ $(wc -l < $IDS) == 149 ]] || die "expected 149 add-on scans, got $(wc -l < $IDS)"
log "2. predict 149 scans -> ${B}_addon"
predict ${B}_addon $IDS || die "prediction failed (logs/merlin_303_addon.log)"

log "3. check outputs"
python $S/check_predictions.py --pred ${B}_addon --pool $POOL --ids_file $IDS 2>&1 | tee -a "$LOG" || die "output check failed"
for d in $(basename $B) $(basename $B)_addon; do (cd ${B}_all && ln -sf ../$d/AC*.nii.gz .); done
for s in "" _prob _logit _seg _pprob; do
  miss=$(for f in $POOL/*_0000.nii.gz; do i=$(basename $f _0000.nii.gz); [[ -s ${B}_all/$i$s.nii.gz ]] || echo $i; done | wc -l)
  [[ $miss == 0 ]] || die "$miss scans without '$s' output in __seg_all"
done
log "done: $(ls ${B}_all/*_seg.nii.gz | wc -l) label maps linked in ${B}_all"
