#!/usr/bin/env python3
"""Build a self-training (student) nnU-Net raw dataset: real labelled cases + teacher pseudo-labelled Merlin CTs.

Dataset4{seed}{k}_Seed{seed}{Organ}ST:
  imagesTr  <ID>_0000.nii.gz        real cases   -> <root>/ct_canonical/<ID>_0000.nii.gz        (relative links)
            <ID>_r{j}_0000.nii.gz   repeats j=1..R-1 of every real case (links to the same CT)
            <study>_0000.nii.gz     Merlin CTs   -> <root>/merlin_canonical/<study>_0000.nii.gz (relative links)
            <study>_r{j}_0000.nii.gz  with --oversample_ids: repeats j=1..K-1 of the listed Merlin CTs
  labelsTr  <ID>.nii.gz             real GT lesion mask, copied byte for byte from the teacher's raw dataset
            <ID>_r{j}.nii.gz        links to <ID>.nii.gz
            <study>_r{j}.nii.gz     links to <study>.nii.gz (oversampled Merlin CTs only)
            <study>.nii.gz          teacher's mask (predict_compact output <study><pseudo_suffix>.nii.gz), byte for byte:
                                    binary lesion mask (2-class teacher, suffix "") or the full 0/1/2 label map
                                    (3-class teacher, predict_compact --save_seg, suffix "_seg")
  dataset.json   the teacher's labels exactly; numTraining = all case IDs incl. repeats
  README.md      sources, repeat count, real-sample ratio

Checks (all must pass before anything is written): every label has the same shape and affine (atol 1e-3) as its CT;
label values are a subset of the teacher's label values; every pseudo-labelled CT has a mask.
No report information is used, unless an --oversample_ids list was chosen from reports (say so in --oversample_note).

Usage (on deep):
    python build_st_dataset.py --root nnUNetv2 --teacher Dataset103_Seed0Pancreas \
        --pseudo nnUNetv2/merlin_predictions/pancreas/Dataset103_Seed0Pancreas__nnUNetTrainer_250epochs \
        --pool nnUNetv2/merlin_pool/pancreas --name Dataset403_Seed0PancreasST --repeat 5 -j 4
    python build_st_dataset.py --root nnUNetv2 --teacher Dataset303_Seed0PancreasOrganMC \
        --pseudo nnUNetv2/merlin_predictions/pancreas/Dataset303_Seed0PancreasOrganMC__nnUNetTrainer_250epochs__seg \
        --pseudo_suffix _seg --pool nnUNetv2/merlin_pool/pancreas --name Dataset503_Seed0PancreasOrganST --repeat 5 -j 4
"""
import argparse
import json
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import date
from pathlib import Path

import nibabel as nib
import numpy as np


def check(args):
    ct, lab, allowed = args
    ci, li = nib.load(ct), nib.load(lab)
    if ci.shape != li.shape:
        return f"{lab}: shape {li.shape} != CT {ci.shape}"
    if not np.allclose(ci.affine, li.affine, atol=1e-3):
        return f"{lab}: affine differs from CT"
    vals = set(np.unique(np.asanyarray(li.dataobj)).tolist())
    if not vals <= allowed:
        return f"{lab}: label values {sorted(vals)} not in {sorted(allowed)}"
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--teacher", required=True, help="teacher raw dataset name (real labels + label setup)")
    ap.add_argument("--pseudo", type=Path, required=True, help="folder with teacher masks <study>.nii.gz")
    ap.add_argument("--pseudo_suffix", default="", help='teacher mask file = <study><suffix>.nii.gz ("_seg" for 3-class)')
    ap.add_argument("--pool", type=Path, required=True, help="folder with pseudo-labelled CTs <study>_0000.nii.gz")
    ap.add_argument("--name", required=True)
    ap.add_argument("--repeat", type=int, default=5, help="each real case appears this many times (original + R-1)")
    ap.add_argument("--oversample_ids", type=Path, help="file of pool study IDs to repeat (one per line)")
    ap.add_argument("--oversample", type=int, default=1, help="each listed study appears this many times")
    ap.add_argument("--oversample_note", default="", help="how the oversample list was chosen (goes in README)")
    ap.add_argument("--filter_note", default="", help="if the pseudo-masks were filtered with reports: how (goes in README)")
    ap.add_argument("-j", type=int, default=4)
    args = ap.parse_args()

    raw = args.root / "nnUNet_raw"
    teacher = raw / args.teacher
    tj = json.loads((teacher / "dataset.json").read_text())
    allowed = set(tj["labels"].values())
    assert all(isinstance(v, int) for v in allowed) and "regions_class_order" not in tj, tj["labels"]
    real_ids = sorted(p.name[: -len(".nii.gz")] for p in (teacher / "labelsTr").glob("*.nii.gz"))
    pseudo_ids = sorted(p.name[: -len("_0000.nii.gz")] for p in args.pool.glob("*_0000.nii.gz"))
    missing = [i for i in pseudo_ids if not (args.pseudo / f"{i}{args.pseudo_suffix}.nii.gz").exists()]
    assert not missing, f"{len(missing)} pool CTs have no teacher mask, e.g. {missing[:3]}"
    assert not set(real_ids) & set(pseudo_ids)
    over_ids = sorted(set(args.oversample_ids.read_text().split())) if args.oversample_ids else []
    assert (args.oversample > 1) == bool(over_ids), "--oversample_ids and --oversample > 1 go together"
    assert set(over_ids) <= set(pseudo_ids), f"oversample IDs not in pool: {sorted(set(over_ids) - set(pseudo_ids))[:5]}"
    assert not args.oversample_ids or args.oversample_note, "--oversample_note is required with --oversample_ids"
    real_ct = {i: args.root / "ct_canonical" / f"{i}_0000.nii.gz" for i in real_ids}
    pseudo_ct = {i: (args.pool / f"{i}_0000.nii.gz").resolve(strict=True) for i in pseudo_ids}

    jobs = [(str(real_ct[i]), str(teacher / "labelsTr" / f"{i}.nii.gz"), allowed) for i in real_ids]
    jobs += [(str(pseudo_ct[i]), str(args.pseudo / f"{i}{args.pseudo_suffix}.nii.gz"), allowed) for i in pseudo_ids]
    print(f"checking {len(jobs)} label/CT pairs ({len(real_ids)} real, {len(pseudo_ids)} pseudo)", flush=True)
    with ProcessPoolExecutor(args.j) as ex:
        errors = [e for e in ex.map(check, jobs, chunksize=8) if e]
    if errors:
        print("\n".join(errors[:20]))
        sys.exit(f"{len(errors)} checks failed; nothing written")
    print("all checks passed", flush=True)

    dst = raw / args.name
    assert not dst.exists(), f"{dst} exists"
    (dst / "imagesTr").mkdir(parents=True)
    (dst / "labelsTr").mkdir()

    def link(target: Path, name: Path):
        name.symlink_to(os.path.relpath(target, name.parent))

    for i in real_ids:
        shutil.copyfile(teacher / "labelsTr" / f"{i}.nii.gz", dst / "labelsTr" / f"{i}.nii.gz")
        link(real_ct[i], dst / "imagesTr" / f"{i}_0000.nii.gz")
        for j in range(1, args.repeat):
            link(real_ct[i], dst / "imagesTr" / f"{i}_r{j}_0000.nii.gz")
            link(dst / "labelsTr" / f"{i}.nii.gz", dst / "labelsTr" / f"{i}_r{j}.nii.gz")
    for i in pseudo_ids:
        shutil.copyfile(args.pseudo / f"{i}{args.pseudo_suffix}.nii.gz", dst / "labelsTr" / f"{i}.nii.gz")
        link(pseudo_ct[i], dst / "imagesTr" / f"{i}_0000.nii.gz")
    for i in over_ids:
        for j in range(1, args.oversample):
            link(pseudo_ct[i], dst / "imagesTr" / f"{i}_r{j}_0000.nii.gz")
            link(dst / "labelsTr" / f"{i}.nii.gz", dst / "labelsTr" / f"{i}_r{j}.nii.gz")

    nlab = len(allowed)
    pseudo_desc = ("the teacher's binary lesion mask, threshold P(lesion) > 0.5 (softmax argmax)" if nlab == 2 else
                   f"the teacher's full {nlab}-class argmax label map ({json.dumps(tj['labels'])}; identical to "
                   "nnUNetv2_predict's output)")
    n_real = len(real_ids) * args.repeat
    n_over = len(over_ids) * (args.oversample - 1)
    n_pseudo = len(pseudo_ids) + n_over
    n_all = n_real + n_pseudo
    ds = {"channel_names": tj["channel_names"], "labels": tj["labels"], "numTraining": n_all,
          "file_ending": tj["file_ending"], "name": args.name,
          "description": (f"Self-training student: {len(real_ids)} real cases of {args.teacher} (x{args.repeat}) + "
                          f"{len(pseudo_ids)} CTs pseudo-labelled by {args.pseudo.name}"
                          + (f" ({len(over_ids)} of them x{args.oversample})" if over_ids else ""))}
    (dst / "dataset.json").write_text(json.dumps(ds, indent=2))
    (dst / "real_ids.txt").write_text("\n".join(real_ids) + "\n")
    (dst / "pseudo_ids.txt").write_text("\n".join(pseudo_ids) + "\n")
    if over_ids:
        (dst / "oversample_ids.txt").write_text("\n".join(over_ids) + "\n")
    over_md = (f"""
**Oversampled pseudo-labelled CTs: {len(over_ids)} studies x{args.oversample}** (original ID + `<study>_r1` ...
`<study>_r{args.oversample - 1}`, symlinks), listed in `oversample_ids.txt`. {args.oversample_note}
""" if over_ids else "")
    report_md = ("**Report information was used only to choose the oversampled studies (above).**" if over_ids else
                 "**No radiology report information was used** (no filtering, selection or weighting by reports).")
    filter_md = "no size / confidence filtering,\n  all {} CTs kept (incl. those with an empty mask).".format(len(pseudo_ids))
    if args.filter_note:
        report_md = "**Report information was used to filter the pseudo-masks.**"
        filter_md = "then filtered with the reports:\n  " + args.filter_note
    (dst / "README.md").write_text(f"""# {args.name}

Self-training student dataset (built {date.today()} by src/nnunet/build_st_dataset.py).

| | cases | case IDs in training |
|---|---|---|
| Real labelled cases ({args.teacher}) | {len(real_ids)} | {n_real} (each x{args.repeat}) |
| Pseudo-labelled CTs | {len(pseudo_ids)} | {n_pseudo}{f" ({len(over_ids)} x{args.oversample})" if over_ids else ""} |
| **Total** | {len(real_ids) + len(pseudo_ids)} | **{n_all}** |

**Real-mask weighting: every real case is repeated {args.repeat} times** (original ID + `<ID>_r1` ... `<ID>_r{args.repeat - 1}`,
symlinks to the same CT and label). nnU-Net samples case IDs uniformly, so real cases are
**{n_real} / {n_all} = {100 * n_real / n_all:.1f}% of samples**.
**Every later student must use the same real-sample ratio (~{100 * n_real / n_all:.0f}%)**: choose the repeat count
so that (n_real x repeat) / (n_real x repeat + n_pseudo) matches.
{over_md}
- Images: real CTs -> `ct_canonical/`; pseudo CTs -> `{os.path.relpath(args.pool, args.root)}/` -> `merlin_canonical/` (RAS canonical, int16 HU in [-1000, 1000]).
- Real labels: copied byte for byte from `nnUNet_raw/{args.teacher}/labelsTr` (ground truth).
- Pseudo labels: copied byte for byte from `{os.path.relpath(args.pseudo, args.root)}/<study>{args.pseudo_suffix}.nii.gz`:
  {pseudo_desc}, {filter_md}
- {report_md}
- Labels: {json.dumps(tj["labels"])}, identical to {args.teacher}.
- Checked: every label has the same shape and affine (atol 1e-3) as its CT; label values in {sorted(allowed)}.
- Plans: moved from {args.teacher} with nnUNetv2_move_plans_between_datasets (no re-fingerprinting).
- Lists: `real_ids.txt`, `pseudo_ids.txt`.
""")
    print(f"wrote {dst}: {n_all} case IDs ({len(real_ids)} real x{args.repeat} = {n_real}, {len(pseudo_ids)} pseudo + {n_over} oversample repeats); "
          f"real share {100 * n_real / n_all:.1f}%", flush=True)


if __name__ == "__main__":
    main()
