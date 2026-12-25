#!/bin/bash
# Seed 1 pancreas chain on deep: 313 -> 513 -> 813, 913. Same recipe as 303 -> 503 -> 803, 903 (run_503_seed0.sh, run_803_903_seed0.sh).
# "Seed" = the 50-scan draw data/iid_train_labeled_seed1.csv. Differences from seed 0:
#   * 313 uses 303's plans (patch, spacing AND CT intensity statistics of seed 0's 50 scans), so plans do not differ between draws
#   * test sets are pancreas_lesion_all (318) + pancreas_healthy200 (200); every model gets score_test.py and score_organ.py
#   * 913's real-scan repeats = round(kept Merlin scans / 200)
# Needs: nnUNet_raw/Dataset113_Seed1Pancreas, TotalSegmentator masks of its 50 CTs.
#   run_seed1.sh all            every stage in order; finished stages are skipped, interrupted ones resume
#   run_seed1.sh <stage>        one stage: prep313 train313 test313 merlin prep513 train513 test513 filter prep89 train89 test89 compare
# Training: 313 and 513 alone (GPU0), 813 + 913 together (GPU0, GPU1). Predictions: both GPUs share each folder.
# Log: nnUNetv2/logs/seed1/run.log; finished stages: nnUNetv2/logs/seed1/<stage>.done.  Run in tmux. Do not edit while it runs.
set -uo pipefail
cd /home/admin/ssd/Cancer-Detection-v2
source src/nnunet/env.sh
export MEMGUARD_SLOTS=2 MEMGUARD_RESERVE_GB=4
N=$NNUNET_ROOT; S=src/nnunet; TR=nnUNetTrainer_250epochs; PL=nnUNetPlans_3d_fullres
RAW=$N/nnUNet_raw; PP=$N/nnUNet_preprocessed; L=$N/logs/seed1; LOG=$L/run.log; mkdir -p $L
T0=Dataset303_Seed0PancreasOrganMC
declare -A DS=([313]=Dataset313_Seed1PancreasOrganMC [513]=Dataset513_Seed1PancreasOrganST
               [813]=Dataset813_Seed1PancreasOrganSTNeg [913]=Dataset913_Seed1PancreasOrganSTNegPos)
M=$N/merlin_predictions/pancreas/${DS[313]}__${TR}__seg; F=$N/merlin_predictions/pancreas/Dataset313_report_filtered
R=$N/predictions/iid_test_fixed/seed1; CMP=$R/exp513_report_filtered
log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
die() { log "ERROR: $*"; exit 1; }
avail_gb() { awk '/MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo; }
ckpt() { echo $N/nnUNet_results/${DS[$1]}/${TR}__nnUNetPlans__3d_fullres/fold_all; }

predict() {  # <id> <input dir> <output dir> <log name> <gpus> [extra flags]
  local ID=$1 IN=$2 OUT=$3 NAME=$4 GPUS=$5 pids=() g want got; shift 5
  for g in $GPUS; do
    CUDA_VISIBLE_DEVICES=$g python $S/predict_compact.py -i $IN -o $OUT -d $ID -tr $TR --lesion_channel 2 --save_seg "$@" \
      --tag gpu$g >> $L/${NAME}_gpu$g.log 2>&1 &
    pids+=($!); sleep 20
  done
  wait "${pids[@]}"
  want=$(ls $IN | grep -c "_0000.nii.gz$"); got=$(ls $OUT | grep -c "_seg.nii.gz$")
  log "$NAME: $got / $want label maps"; [[ $got == $want ]]
}

move_plans() {  # <source id> <source dataset> <target id>; checks that only the name differs
  local D=${DS[$3]}; mkdir -p $PP/$D
  nnUNetv2_move_plans_between_datasets -s $1 -t $3 -sp nnUNetPlans -tp nnUNetPlans >> $LOG 2>&1 || die "move plans $1 -> $3"
  cp $RAW/$D/dataset.json $PP/$D/dataset.json
  python - <<PY 2>&1 | tee -a "$LOG" || die "plans of $3 differ from $1"
import json
a, b = (json.load(open(f"$PP/{d}/nnUNetPlans.json")) for d in ("$2", "$D"))
for x in (a, b): x.pop("dataset_name")
assert a == b
print("plans $3 = $1; patch", b["configurations"]["3d_fullres"]["patch_size"], "spacing", b["configurations"]["3d_fullres"]["spacing"])
PY
}

train() {  # <id> <gpu>: train (or resume), then predict val
  local ID=$1 G=$2 FD=$(ckpt $1) C=""
  if [[ ! -f $FD/checkpoint_final.pth ]]; then
    compgen -G "$FD/checkpoint_*.pth" > /dev/null && C=--c
    log "train $ID on GPU$G ${C:+(resume)}; RAM available $(avail_gb) GB"
    $S/train_on_gpu.sh $ID $G $C >> $L/train_${ID}_driver.log 2>&1 || log "WARNING: train_on_gpu.sh $ID failed"
    [[ -f $FD/checkpoint_final.pth ]] || { log "ERROR: no checkpoint_final.pth for $ID"; return 1; }
    log "$ID training done"
  fi
  predict $ID $N/val_set/pancreas/images $N/predictions/iid_train_val/seed1/pancreas/${DS[$ID]}__$TR val$ID $G
}

score_val() {
  python $S/score_val.py --root $N --csv $N/val_set/iid_train_val.csv --seed 1 > $L/score_val.log 2>&1 || die "val scoring"
  log "val scored -> $N/predictions/iid_train_val/seed1/val_results_seed1.csv"
}

test_models() {  # predict both test sets with the given models; the 109 / 209 subsets are links into pancreas_lesion_all
  local ID SET
  for ID in "$@"; do for SET in pancreas_lesion_all pancreas_healthy200; do
    predict $ID $N/test_set/$SET/images $R/$SET/${DS[$ID]}__$TR test${ID}_$SET "0 1" || die "$ID $SET incomplete"
  done; done
  python - "$@" <<PY 2>&1 | tee -a "$LOG" || die "linking subsets"
import csv, os, sys
ds = dict(x.split("=") for x in "$(for k in "${!DS[@]}"; do echo -n "$k=${DS[$k]} "; done)".split())
for m in sys.argv[1:]:
    src = f"$R/pancreas_lesion_all/{ds[m]}__$TR"
    for s in ("pancreas_lesion", "pancreas_lesion_supp"):
        dst = f"$R/{s}/{ds[m]}__$TR"; os.makedirs(dst, exist_ok=True)
        ids = [r["BDMAP ID"] for r in csv.DictReader(open(f"$N/test_set/{s}/test.csv"))]
        for i in ids:
            for suf in (".nii.gz", "_seg.nii.gz"):
                if not os.path.exists(f"{dst}/{i}{suf}"): os.link(f"{src}/{i}{suf}", f"{dst}/{i}{suf}")
        print(m, s, len(ids), "linked")
PY
}

score_all() {  # every model predicted so far: lesion metrics (4 sets at once), organ Dice, then the paired-comparison inputs
  local SET ID pids=() ids=() ok=0
  for ID in 313 513 813 913; do [[ -d $R/pancreas_healthy200/${DS[$ID]}__$TR ]] && ids+=($ID); done
  for SET in pancreas_lesion pancreas_lesion_supp pancreas_lesion_all pancreas_healthy200; do
    python $S/score_test.py --set_dir $N/test_set/$SET --pred_dir $R/$SET --reference Dataset313 --reference2 Dataset513 \
      > $L/score_$SET.log 2>&1 & pids+=($!)
  done
  for p in "${pids[@]}"; do wait $p || ok=1; done; [[ $ok == 0 ]] || die "lesion scoring (logs/seed1/score_*.log)"
  for SET in pancreas_lesion_all pancreas_healthy200; do
    mkdir -p $R/organ_dice/$SET
    python $S/score_organ.py --set_dir $N/test_set/$SET --out $R/organ_dice/$SET/results.csv --reference 313 \
      $(for ID in "${ids[@]}"; do echo --model $ID=$R/$SET/${DS[$ID]}__$TR; done) > $L/score_organ_$SET.log 2>&1 || die "organ scoring $SET"
  done
  python $S/eval_report_filtered.py score --seed 1 --root $N --out $CMP --models "${ids[@]}" -j 8 >> $L/score_compare.log 2>&1 \
    || die "paired scoring (logs/seed1/score_compare.log)"
  log "scored ${ids[*]} -> $R/<set>/results.csv, organ_dice/, exp513_report_filtered/"
}

# ---------------------------------------------------------------- stages
prep313() {
  python - <<PY || die "TotalSegmentator masks missing"
import os
ids = open("$N/organ_masks/seed1_pancreas_ids.txt").read().split()
miss = [i for i in ids if not os.path.exists(f"$N/organ_masks/totalseg_2.18.0/masks/{i}.nii.gz")]
print(len(ids), "scans, missing masks:", miss); assert len(ids) == 50 and not miss
PY
  python src/totalseg/build_organ_datasets.py --root $N --masks $N/organ_masks/totalseg_2.18.0/masks --seed 1 --organs pancreas \
    > $L/build_213.log 2>&1 || die "build 213"
  python src/totalseg/derive_multiclass_dataset.py --root $N --seed 1 --organs pancreas > $L/build_313.log 2>&1 || die "build 313"
  tail -n1 $L/build_313.log | tee -a "$LOG"
  nnUNetv2_extract_fingerprint -d 313 -np 2 --verify_dataset_integrity > $L/fingerprint_313.log 2>&1 || die "fingerprint / integrity 313"
  move_plans 303 $T0 313
  nnUNetv2_preprocess -d 313 -c 3d_fullres -np 1 > $L/preprocess_313.log 2>&1 || die "preprocess 313"
  local n=$(ls $PP/${DS[313]}/$PL | grep -c "\.pkl$"); log "313 preprocessed: $n / 50"; [[ $n == 50 ]] || die "313 case count"
}
train313() { train 313 0 || die "313"; score_val; }
test313() { test_models 313; score_all; }

merlin() {
  predict 313 $N/merlin_pool/pancreas $M merlin_313 "0 1" --save_logit || die "Merlin predictions incomplete"
  python - <<PY 2>&1 | tee -a "$LOG" || die "pseudo stats"
import csv, glob, os, numpy as np, nibabel as nib
from concurrent.futures import ProcessPoolExecutor
def f(p):
    im = nib.load(p); s = np.asanyarray(im.dataobj); z = np.prod(im.header.get_zooms()[:3]) / 1000
    return os.path.basename(p)[:-len("_seg.nii.gz")], float((s == 1).sum() * z), float((s == 2).sum() * z)
with ProcessPoolExecutor(8) as ex: r = list(ex.map(f, sorted(glob.glob("$M/*_seg.nii.gz")), chunksize=8))
with open("$M/pseudo_stats.csv", "w") as fh:
    fh.write("id,pancreas_cm3,lesion_cm3\n"); fh.writelines(f"{a},{b:.4f},{c:.4f}\n" for a, b, c in r)
g = {x["study_id"]: x["pool_group"][0] for x in csv.DictReader(open("data/merlin_pancreas_scan_fields.csv"))}
for k in "ABCD":
    v = [c > 0 for a, _, c in r if g[a] == k]; print(f"group {k}: lesion predicted in {sum(v)} / {len(v)}")
e = [a for a, b, _ in r if b == 0]
print("empty pancreas:", len(e), e); print("EMPTY PANCREAS ON C/D SCANS:", [a for a in e if g[a] in "CD"])
PY
}

prep513() {
  [[ -f $RAW/${DS[513]}/dataset.json ]] || python $S/build_st_dataset.py --root $N --teacher ${DS[313]} --pseudo $M --pseudo_suffix _seg \
    --pool $N/merlin_pool/pancreas --name ${DS[513]} --repeat 5 -j 5 > $L/build_513.log 2>&1 || die "build 513"
  tail -n1 $L/build_513.log | tee -a "$LOG"
  move_plans 313 ${DS[313]} 513
  cp $PP/${DS[313]}/dataset_fingerprint.json $PP/${DS[513]}/
  local Q=$RAW/${DS[513]} V=$PP/_verify_513 MS=AC4243b5a R1 R2   # same preprocessing checks as 503
  R1=$(sed -n 1p $Q/real_ids.txt); R2=$(sed -n 2p $Q/real_ids.txt); mkdir -p $V
  printf "%s\n" $R1 $R2 $MS > $V/ids_stock; echo $MS > $V/ids_lowmem
  python $S/preprocess_lowmem.py -d 513 -np 1 --stock --ids_file $V/ids_stock --out $V/stock > $V/log.txt 2>&1 || die "stock preprocess"
  python $S/preprocess_lowmem.py -d 513 -np 1 --ids_file $V/ids_lowmem --out $V/lowmem >> $V/log.txt 2>&1 || die "lowmem preprocess"
  python $S/preprocess_lowmem.py --compare $V/stock $V/lowmem --ids $MS 2>&1 | tee -a "$LOG" || die "lowmem != stock"
  python $S/preprocess_lowmem.py --compare $V/stock $PP/${DS[313]}/$PL --ids $R1 $R2 2>&1 | tee -a "$LOG" || die "313's real cases != stock 513"
  python $S/preprocess_lowmem.py -d 513 --link_from $PP/${DS[313]}/$PL --ids_file $Q/real_ids.txt --repeat 5 2>&1 | tee -a "$LOG" || die link
  python $S/preprocess_lowmem.py -d 513 -np 2 --ids_file $Q/pseudo_ids.txt > $L/preprocess_513.log 2>&1 || die "preprocess 513"
  local n=$(ls $PP/${DS[513]}/$PL | grep -c "\.pkl$") s=$(ls $PP/${DS[513]}/$PL | grep -c "_seg.b2nd$")
  log "513 preprocessed: $n cases, $s segs / 1247"; [[ $n == 1247 && $s == 1247 ]] || die "513 case count"
}
train513() { train 513 0 || die "513"; score_val; }
test513() { test_models 513; score_all; }

filter() {
  [[ -f $F/merlin_filter_manifest.csv ]] || python $S/filter_pseudo_masks.py --seed 1 --root $N --out $F -j 8 > $L/filter.log 2>&1 || die "filter"
  tee -a "$LOG" < $L/filter.log
}

prep89() {
  local W="Removed lesion voxels are 1 inside the TotalSegmentator pancreas and 0 elsewhere. See src/nnunet/filter_pseudo_masks.py." ID Q REP C
  local K=$(ls $F/pool_negpos | grep -c "_0000.nii.gz$"); local REP9=$(python -c "print(round($K / 200))")
  log "913: $K Merlin scans kept -> real scans x$REP9"
  [[ -f $RAW/${DS[813]}/dataset.json ]] || python $S/build_st_dataset.py --root $N --teacher ${DS[313]} --pseudo $F/neg --pseudo_suffix _seg \
    --pool $N/merlin_pool/pancreas --name ${DS[813]} --repeat 5 -j 5 > $L/build_813.log 2>&1 \
    --filter_note "every lesion voxel removed on the 398 scans without a reported lesion (C, D); A and B unchanged. $W" & local p8=$!
  [[ -f $RAW/${DS[913]}/dataset.json ]] || python $S/build_st_dataset.py --root $N --teacher ${DS[313]} --pseudo $F/negpos --pseudo_suffix _seg \
    --pool $F/pool_negpos --name ${DS[913]} --repeat $REP9 -j 5 > $L/build_913.log 2>&1 \
    --filter_note "as 813, and A/B scans keep only lesion components matching the reported location and size; A/B scans without one are left out. $W" & local p9=$!
  wait $p8 || die "813 build"; wait $p9 || die "913 build"
  tail -qn1 $L/build_813.log $L/build_913.log | tee -a "$LOG"
  for ID in 813 913; do
    move_plans 313 ${DS[313]} $ID; cp $PP/${DS[313]}/dataset_fingerprint.json $PP/${DS[$ID]}/
    Q=$RAW/${DS[$ID]}; REP=5; C=$F/changed_neg.txt; [[ $ID == 913 ]] && REP=$REP9 && C=$F/changed_negpos.txt
    sort $C > $Q/changed_ids.txt; comm -23 <(sort $Q/pseudo_ids.txt) $Q/changed_ids.txt > $Q/unchanged_ids.txt
    python $S/preprocess_lowmem.py -d $ID --link_from $PP/${DS[313]}/$PL --ids_file $Q/real_ids.txt --repeat $REP 2>&1 | tee -a "$LOG" || die link
    python $S/preprocess_lowmem.py -d $ID --link_from $PP/${DS[513]}/$PL --ids_file $Q/unchanged_ids.txt 2>&1 | tee -a "$LOG" || die link
  done
  local Q8=$RAW/${DS[813]} Q9=$RAW/${DS[913]}
  python $S/preprocess_lowmem.py -d 813 -np 2 --ids_file $Q8/changed_ids.txt > $L/preprocess_813.log 2>&1 || die "preprocess 813"
  comm -12 $Q8/changed_ids.txt $Q9/changed_ids.txt > $Q9/linked_to_813_ids.txt
  python $S/preprocess_lowmem.py -d 913 --link_from $PP/${DS[813]}/$PL --ids_file $Q9/linked_to_813_ids.txt 2>&1 | tee -a "$LOG" || die link
  python $S/preprocess_lowmem.py -d 913 -np 2 --ids_file $Q9/changed_ids.txt > $L/preprocess_913.log 2>&1 || die "preprocess 913"
  python $S/check_803_903.py --seed 1 --root $N 2>&1 | tee -a "$LOG" || die "checks 813/913"
}

train89() {
  until (( $(avail_gb) >= 20 )); do log "RAM $(avail_gb) GB < 20; waiting"; sleep 300; done
  local P8 P9 ok=0
  train 813 0 & P8=$!
  [[ -f $(ckpt 813)/checkpoint_final.pth ]] || sleep 600
  until (( $(avail_gb) >= 10 )); do log "RAM $(avail_gb) GB < 10; waiting"; sleep 300; done
  train 913 1 & P9=$!
  wait $P8 || ok=1; wait $P9 || ok=1; [[ $ok == 0 ]] || die "813 or 913 failed"
  score_val
}
test89() { test_models 813 913; score_all; }
compare() { python $S/eval_report_filtered.py compare --seed 1 --out $CMP 2>&1 | tee -a "$LOG" || die compare; }

STAGES="prep313 train313 test313 merlin prep513 train513 test513 filter prep89 train89 test89 compare"
run() {
  [[ -f $L/$1.done ]] && { log "$1: already done"; return; }
  log "== $1 start"; $1; touch $L/$1.done; log "== $1 finished"
}
case ${1:-} in
  all) for s in $STAGES; do run $s; done; log "ALL DONE";;
  *) [[ " $STAGES " == *" ${1:-none} "* ]] || { echo "usage: $0 all | $STAGES"; exit 1; }; run $1;;
esac
