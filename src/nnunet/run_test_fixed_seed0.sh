#!/bin/bash
# Pancreas test on the fixed test sets (2026-12-21): models 103, 303, 503, 603, 703 (seed 0).
# Sets (nnUNetv2/test_set/): pancreas_lesion (109), pancreas_lesion_supp (209), pancreas_healthy200 (200);
# pancreas_lesion_all (318) = lesion + supp, scored from links. See notes/test_set_qc/README.md.
# Output root: nnUNetv2/predictions/iid_test_fixed/seed0/<set>/<model>__nnUNetTrainer_250epochs/
#   1. reuse: CTs did not change, so old predictions are hard-linked, not recomputed:
#      103, 503 from predictions/iid_test/seed0/{pancreas_lesion,pancreas_healthy110_s0}/;
#      303 from predictions/organ_seg/... (same model; that run also has _seg/_pprob; its lesion masks differ from
#      the iid_test run by 27 voxels over 220 scans, GPU noise).
#   2. predict the rest with predict_compact.py exactly as before (TTA, checkpoint_final; --lesion_channel 1 for 103,
#      2 + --save_seg for 303/503/603/703). One model at a time on both RTX 2080 Tis (GPU 0 + 1, one worker each on
#      the same folder; work is shared by claims). The GTX 1080 Tis are not used, so every prediction comes from a 2080 Ti
#      like the reused ones.
#   3. score: score_test.py (--reference Dataset103; also a copy vs Dataset503 in results_vs503.csv) on all four sets,
#      score_organ.py (303/503/603/703, reference 303) on pancreas_lesion_all and pancreas_healthy200.
# Run in tmux on deep:  tmux new -d -s testfix "src/nnunet/run_test_fixed_seed0.sh"
# Log: nnUNetv2/logs/test_fixed/run.log; per-GPU logs next to it. Resumable (finished cases are skipped).
set -uo pipefail
cd /home/admin/ssd/Cancer-Detection-v2
source src/nnunet/env.sh
export MEMGUARD_SLOTS=2 MEMGUARD_RESERVE_GB=4
N=$NNUNET_ROOT; S=src/nnunet; TR=nnUNetTrainer_250epochs
R=$N/predictions/iid_test_fixed/seed0; L=$N/logs/test_fixed; mkdir -p $R $L
LOG=$L/run.log
log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
die() { log "ERROR: $*"; exit 1; }
declare -A DS=([103]=Dataset103_Seed0Pancreas [303]=Dataset303_Seed0PancreasOrganMC [503]=Dataset503_Seed0PancreasOrganST
               [603]=Dataset603_Seed0PancreasOrganSTAll [703]=Dataset703_Seed0PancreasOrganSTSolid)
MODELS="303 503 603 703 103"   # order requested by the user (Dec 21)
SETS="pancreas_lesion_supp pancreas_healthy200 pancreas_lesion"
nset() { tail -n +2 $N/test_set/$1/test.csv | grep -c .; }

# ---- 1. reuse old predictions (hard links; only IDs in the new set's test.csv)
log "1. linking old predictions"
python - <<PY 2>&1 | tee -a "$LOG" || die "linking failed"
import csv, os
N, R, TR = "$N", "$R", "$TR"
DS = {"103": "Dataset103_Seed0Pancreas", "303": "Dataset303_Seed0PancreasOrganMC", "503": "Dataset503_Seed0PancreasOrganST"}
SRC = {"103": "iid_test/seed0", "503": "iid_test/seed0", "303": "organ_seg"}
for m, ds in DS.items():
    for new, old in [("pancreas_lesion", "pancreas_lesion"), ("pancreas_healthy200", "pancreas_healthy110_s0")]:
        ids = [r["BDMAP ID"] for r in csv.DictReader(open(f"{N}/test_set/{new}/test.csv"))]
        src = f"{N}/predictions/{SRC[m]}/{old}/{ds}__{TR}"; dst = f"{R}/{new}/{ds}__{TR}"
        os.makedirs(dst, exist_ok=True)
        n = 0
        for i in ids:
            for suf in (".nii.gz", "_prob.nii.gz", "_seg.nii.gz", "_pprob.nii.gz"):
                s, d = f"{src}/{i}{suf}", f"{dst}/{i}{suf}"
                if os.path.exists(s) and not os.path.exists(d):
                    os.link(s, d)
                if suf == ".nii.gz" and os.path.exists(d):
                    n += 1
        print(f"{m} {new}: {n}/{len(ids)} scans linked from {src}")
PY

# ---- 2. predict what is missing: one worker per GPU, all on the same folder (claims share the work)
log "2. predictions"
for m in $MODELS; do
  for SET in $SETS; do
    D=${DS[$m]}; OUT=$R/$SET/${D}__$TR; IN=$N/test_set/$SET/images
    if [[ $m == 103 ]]; then FL="--lesion_channel 1"; else FL="--lesion_channel 2 --save_seg"; fi
    want=$(nset $SET)
    log "$m $SET: predicting into $OUT ($want scans)"
    pids=()
    for g in 0 1; do
      CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=$g python $S/predict_compact.py -i $IN -o $OUT -d $m -tr $TR \
        $FL --tag gpu$g >> $L/predict_${m}_${SET}_gpu$g.log 2>&1 &
      pids+=($!)
      sleep 20
    done
    wait "${pids[@]}"
    got=$(python -c "
import csv,os,sys
ids=[r['BDMAP ID'] for r in csv.DictReader(open('$N/test_set/$SET/test.csv'))]
seg = '$m' != '103'
ok=[i for i in ids if all(os.path.exists('$OUT/'+i+s) for s in ['.nii.gz','_prob.nii.gz']+(['_seg.nii.gz','_pprob.nii.gz'] if seg else []))]
print(len(ok))")
    log "$m $SET: $got / $want complete"
    [[ $got == $want ]] || die "$m $SET incomplete"
  done
done

# ---- pooled lesion set: links to the lesion + supp predictions
python - <<PY 2>&1 | tee -a "$LOG" || die "pooling failed"
import os, glob
R = "$R"
for m in glob.glob(f"{R}/pancreas_lesion/Dataset*") + glob.glob(f"{R}/pancreas_lesion_supp/Dataset*"):
    dst = f"{R}/pancreas_lesion_all/{os.path.basename(m)}"; os.makedirs(dst, exist_ok=True)
    for f in glob.glob(f"{m}/BDMAP_*.nii.gz"):
        d = f"{dst}/{os.path.basename(f)}"
        if not os.path.exists(d):
            os.link(f, d)
for m in sorted(glob.glob(f"{R}/pancreas_lesion_all/Dataset*")):
    print(os.path.basename(m), len(glob.glob(f"{m}/BDMAP_*[0-9].nii.gz")), "masks in pancreas_lesion_all")
PY

# ---- 3. scoring (same scorers as the Dec 2-3 test runs)
log "3. scoring"
for SET in pancreas_lesion pancreas_lesion_supp pancreas_lesion_all pancreas_healthy200; do
  python $S/score_test.py --set_dir $N/test_set/$SET --pred_dir $R/$SET --reference Dataset503 >> $L/score_${SET}.log 2>&1 \
    || die "scoring failed ($SET, vs 503)"
  mv $R/$SET/results.csv $R/$SET/results_vs503.csv
  python $S/score_test.py --set_dir $N/test_set/$SET --pred_dir $R/$SET --reference Dataset103 >> $L/score_${SET}.log 2>&1 \
    || die "scoring failed ($SET)"
  log "$SET scored -> $R/$SET/results.csv (vs 103), results_vs503.csv (vs 503)"
done
for SET in pancreas_lesion_all pancreas_healthy200; do
  mkdir -p $R/organ_dice/$SET
  python $S/score_organ.py --set_dir $N/test_set/$SET --out $R/organ_dice/$SET/results.csv --reference 303 \
    $(for m in 303 503 603 703; do echo --model $m=$R/$SET/${DS[$m]}__$TR; done) >> $L/score_organ_${SET}.log 2>&1 \
    || die "organ scoring failed ($SET)"
  log "organ Dice $SET -> $R/organ_dice/$SET/results.csv"
done
log "all done"
