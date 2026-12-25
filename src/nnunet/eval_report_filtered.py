#!/usr/bin/env python3
"""Paired comparison of 303, 503, 803 (neg-only) and 903 (neg+pos) on the fixed pancreas test sets (318 lesion + 200 healthy).

Two steps:
  score    per scan and model: eval_val.score_case on the argmax mask (same metric as score_test.py) and a threshold sweep on the
           saved uint8 P(lesion) maps. Writes <out>/per_scan.csv and <out>/sweep.csv. Parallel; resumable per model.
  compare  iid_test_comparison.{csv,md} and the gate verdicts from those two files.
Rules, fixed 2026-12-22 before 803/903 were trained:
  * lesions = 26-connected components >= 0.1 cm3; a lesion / lesion scan is detected if any predicted voxel touches it
  * size = the CSV's largest diameter: [0,10) [10,20) [20,40) [40,inf) mm
  * matched FP: 303 stays at its own argmax mask. Another model's threshold is the lowest one from which its FP per healthy scan
    is <= 303's at every higher threshold too. In the bootstrap it is chosen again in every resample.
  * supplementary (added 2026-12-23 after a trial on 303/503 only, before any 803/903 score was seen; not used by the gate): the
    same matched-FP rates interpolated linearly in FP between that threshold and the next lower one, because 503's P(lesion)
    saturates at 1.0 and its highest threshold lands at 0.125 FP/healthy, not 0.160.
  * bootstrap: 10,000 resamples of lesion scans and, separately, healthy scans; seed 42; the same resamples for every model.
    p = two-sided, 2 * min(P(delta <= 0), P(delta >= 0)). Not corrected for multiple comparisons.
  * gate: clean rate >= 80 % and FP/healthy <= 0.20; detection rate above 303 with p < 0.05; detection rate at matched FP above
    503's (point estimate; p shown). 903 vs 803: higher detection rate at matched FP, and no 10-20 mm regression (the 95 % CI
    of the change in detection rate or Dice is not entirely below 0).
With --seed 1 the same comparison and rules apply to 313, 513, 813 and 913.
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eval_val import components, score_case  # noqa: E402

M3, M5, M8, M9 = "303", "503", "803", "903"  # setup() renames these for another labelled draw


def setup(seed):
    global SEED, M3, M5, M8, M9, MODELS, NAMES, PAIRS
    SEED = seed
    M3, M5, M8, M9 = (f"{k}{seed}3" for k in (3, 5, 8, 9))
    MODELS = {M3: f"Dataset{M3}_Seed{seed}PancreasOrganMC", M5: f"Dataset{M5}_Seed{seed}PancreasOrganST",
              M8: f"Dataset{M8}_Seed{seed}PancreasOrganSTNeg", M9: f"Dataset{M9}_Seed{seed}PancreasOrganSTNegPos"}
    NAMES = {M3: M3, M5: M5, M8: f"{M5}-neg-only ({M8})", M9: f"{M5}-neg+pos ({M9})"}
    PAIRS = [(M5, M3), (M8, M3), (M8, M5), (M9, M3), (M9, M5), (M9, M8)]


SETS = ("pancreas_lesion_all", "pancreas_healthy200")
SIZES = [("<10 mm", 0, 10), ("10-20 mm", 10, 20), ("20-40 mm", 20, 40), (">=40 mm", 40, 1e9)]
P = np.r_[0.01, 0.02, 0.03, np.arange(0.05, 0.951, 0.025), 0.96, 0.97, 0.98, 0.985, 0.99, 0.995, 1.0]
LEVELS = np.unique(np.ceil(P * 255).astype(int))
MIN_CM3, B = 0.1, 10000


def score_one(job):
    model, i, pred_dir, gt_path = job
    r = dict(model=model, id=i, **score_case(pred_dir / f"{i}.nii.gz", gt_path, MIN_CM3, 1))
    gi = nib.load(gt_path)
    prob = np.asanyarray(nib.load(pred_dir / f"{i}_prob.nii.gz").dataobj)
    gt = np.asanyarray(gi.dataobj) > 0
    vox = float(np.prod(gi.header.get_zooms()[:3])) / 1000
    gl, gids = components(gt, vox, MIN_CM3)
    sw = []
    for t in LEVELS:
        q = prob >= t
        fp = found = 0
        if prob.size and q.any():
            box = []
            for ax in range(3):  # crop to this threshold's voxels; higher thresholds are inside, components do not change
                k = np.flatnonzero(q.any(tuple(x for x in range(3) if x != ax)))
                box.append(slice(k[0], k[-1] + 1))
            prob, gt, gl, q = (x[tuple(box)] for x in (prob, gt, gl, q))
            pl, pids = components(q, vox, MIN_CM3)
            hit = set(np.unique(pl[gt]).tolist())
            fp = sum(p not in hit for p in pids)
            touched = set(np.unique(gl[q]).tolist())
            found = sum(g in touched for g in gids)
        else:
            prob = prob[:0]
        sw.append((model, i, int(t), fp, found))
    return r, sw


def score(a):
    a.out.mkdir(parents=True, exist_ok=True)
    for model in a.models:
        done = a.out / f"per_scan_{model}.csv"
        if done.exists():
            print(f"{model}: already scored", flush=True)
            continue
        jobs, meta = [], {}
        for s in SETS:
            for _, x in pd.read_csv(a.root / f"test_set/{s}/test.csv").iterrows():
                i = x["BDMAP ID"]
                meta[i] = (s, 10 * x["largest diameter (cm)"])
                jobs.append((model, i, a.root / f"predictions/iid_test_fixed/seed{SEED}/{s}/{MODELS[model]}__nnUNetTrainer_250epochs",
                             a.root / f"test_set/{s}/labels/{i}.nii.gz"))
        assert len(jobs) == len(meta) == 518
        with ProcessPoolExecutor(a.j) as ex:
            res = list(ex.map(score_one, jobs, chunksize=2))
        d = pd.DataFrame([r for r, _ in res])
        d["set"], d["diameter_mm"] = [meta[i][0] for i in d.id], [round(meta[i][1], 1) for i in d.id]
        pd.DataFrame([x for _, s in res for x in s], columns=["model", "id", "level", "fp", "found"]).to_csv(a.out / f"sweep_{model}.csv", index=False)
        for s in SETS:  # must reproduce score_test.py's saved per-case results
            f = a.root / f"predictions/iid_test_fixed/seed{SEED}/{s}/per_case__{MODELS[model]}__nnUNetTrainer_250epochs.csv"
            if f.exists():
                o, n = pd.read_csv(f).set_index("BDMAP ID"), d[d.set == s].set_index("id")
                c = ["dice", "gt_lesions", "gt_lesions_found", "pred_lesions", "false_pos_lesions"]
                assert np.allclose(o[c], n.loc[o.index, c], equal_nan=True), f"{model} {s}: differs from score_test.py"
                print(f"{model} {s}: identical to score_test.py", flush=True)
        d.to_csv(done, index=False)
        print(f"{model}: scored", flush=True)


def compare(a):
    ps = {m: pd.read_csv(a.out / f"per_scan_{m}.csv").set_index("id") for m in MODELS}
    sw = {m: pd.read_csv(a.out / f"sweep_{m}.csv") for m in MODELS}
    L = ps[M3].index[ps[M3].set == SETS[0]]
    H = ps[M3].index[ps[M3].set == SETS[1]]
    assert len(L) == 318 and len(H) == 200
    rng = np.random.default_rng(42)
    # resample weights (row 0 = the original sample): counts of each scan
    draw = lambda n: np.vstack([np.ones(n), [np.bincount(x, minlength=n) for x in rng.integers(0, n, (B, n))]]).astype(np.float32)
    wl, wh = draw(len(L)), draw(len(H))
    diam, ngt = ps[M3].diameter_mm[L].to_numpy(), ps[M3].gt_lesions[L].to_numpy(float)
    avg = lambda w, x, k=None: (w[:, k] @ x[k] / w[:, k].sum(1)) if k is not None else w @ x / w.sum(1)
    cap = avg(wh, ps[M3].false_pos_lesions[H].to_numpy(float))
    V, thr = {}, {}
    for m in MODELS:
        d = ps[m]
        det, nf = (d.gt_lesions_found[L] > 0).to_numpy(float), d.gt_lesions_found[L].to_numpy(float)
        dice = d.dice[L].to_numpy(float)
        v = {"healthy clean rate": avg(wh, (d.pred_lesions[H] == 0).to_numpy(float)),
             "FP / healthy scan": avg(wh, d.false_pos_lesions[H].to_numpy(float)),
             "FP / lesion scan": avg(wl, d.false_pos_lesions[L].to_numpy(float)),
             "lesion-scan detection rate": avg(wl, det), "lesion-level sensitivity": wl @ nf / (wl @ ngt), "mean Dice": avg(wl, dice)}
        for n, lo, hi in SIZES:
            k = np.flatnonzero((diam >= lo) & (diam < hi))
            v[f"detection rate, {n} (n={len(k)})"] = avg(wl, det, k)
            v[f"mean Dice, {n} (n={len(k)})"] = avg(wl, dice, k)
        f = sw[m].pivot(index="id", columns="level", values="fp")
        g = sw[m].pivot(index="id", columns="level", values="found")
        lev = f.columns.to_numpy()
        if m == M3:
            s1, s2, thr[m] = v["lesion-scan detection rate"], v["lesion-level sensitivity"], "argmax"
            i1, i2 = s1, s2
        else:
            FP = wh @ f.loc[H].to_numpy(np.float32) / wh.sum(1, keepdims=True)
            ok = np.flip(np.logical_and.accumulate(np.flip(FP <= cap[:, None] + 1e-6, 1), 1), 1)
            t = np.where(ok.any(1), ok.argmax(1), len(lev) - 1)
            r = np.arange(len(t))
            S1 = wl @ (g.loc[L].to_numpy() > 0).astype(np.float32) / wl.sum(1, keepdims=True)
            S2 = wl @ g.loc[L].to_numpy(np.float32) / (wl @ ngt)[:, None]
            s1, s2 = S1[r, t], S2[r, t]
            z = np.zeros((len(t), 1))  # a last level above 1.0, where nothing is predicted
            FPz, S1, S2 = np.hstack([FP, z]), np.hstack([S1, z]), np.hstack([S2, z])
            hi = np.where(ok.any(1), t, len(lev))
            lo = np.maximum(hi - 1, 0)
            gap = FPz[r, lo] - FPz[r, hi]
            u = np.where((hi > lo) & (gap > 1e-9), (cap - FPz[r, hi]) / np.where(gap > 1e-9, gap, 1), 0).clip(0, 1)
            i1, i2 = (S[r, hi] + u * (S[r, lo] - S[r, hi]) for S in (S1, S2))
            thr[m] = f"P >= {lev[t[0]] / 255:.3f}, FP/healthy {FP[0, t[0]]:.3f}"
        v[f"detection rate at {M3}'s FP/healthy"], v[f"lesion-level sensitivity at {M3}'s FP/healthy"] = s1, s2
        v[f"detection rate at {M3}'s FP/healthy, interpolated"] = i1
        v[f"lesion-level sensitivity at {M3}'s FP/healthy, interpolated"] = i2
        V[m] = v
    pct = lambda k: "Dice" not in k and not k.startswith("FP")
    fmt = lambda k, x: f"{100 * x:.1f}%" if pct(k) else f"{x:.3f}"
    dfm = lambda k, x: f"{100 * x:+.1f}" if pct(k) else f"{x:+.3f}"
    rows, delta = [], {}
    for k in V[M3]:
        r = {"metric": k}
        for m in MODELS:
            x = V[m][k]
            lo, hi = np.nanpercentile(x[1:], [2.5, 97.5])
            r[NAMES[m]] = f"{fmt(k, x[0])} [{fmt(k, lo)}, {fmt(k, hi)}]"
        for p, q in PAIRS:
            x = V[p][k] - V[q][k]
            b = x[1:][~np.isnan(x[1:])]
            lo, hi = np.percentile(b, [2.5, 97.5])
            pv = min(1.0, 2 * min((b <= 0).mean(), (b >= 0).mean()))
            delta[k, p, q] = (x[0], lo, hi, pv)
            r[f"{p} - {q}"] = f"{dfm(k, x[0])} [{dfm(k, lo)}, {dfm(k, hi)}], p{'<0.001' if pv < 0.001 else f'={pv:.3f}'}"
        rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(a.out / "iid_test_comparison.csv", index=False)
    pt = lambda m, k: float(V[m][k][0])
    mk, dk = f"detection rate at {M3}'s FP/healthy", "lesion-scan detection rate"
    out = []
    for m in (M8, M9):
        g1 = pt(m, "healthy clean rate") >= 0.8 and pt(m, "FP / healthy scan") <= 0.2
        d1, d2 = delta[dk, m, M3], delta[mk, m, M5]
        g2, g3 = d1[0] > 0 and d1[3] < 0.05, d2[0] > 0
        yn = lambda x: "pass" if x else "FAIL"
        out += [f"{NAMES[m]}: {'PASS' if g1 and g2 and g3 else 'FAIL'}",
                f"  specificity: clean {pt(m, 'healthy clean rate'):.1%}, FP/healthy {pt(m, 'FP / healthy scan'):.3f} -> {yn(g1)}",
                f"  detection vs {M3}: {100 * d1[0]:+.1f} points, p={d1[3]:.4f} -> {yn(g2)}",
                f"  detection vs {M5} at matched FP: {100 * d2[0]:+.1f} points, p={d2[3]:.4f} -> {yn(g3)}"]
    small = [k for k in V[M3] if ", 10-20 mm" in k]
    reg = [k for k in small if delta[k, M9, M8][2] < 0]
    d = delta[mk, M9, M8]
    out.append(f"{M9} vs {M8}: matched-FP detection {100 * d[0]:+.1f} points, p={d[3]:.4f}; 10-20 mm regression: {reg or 'none'} -> "
               f"{f'{M9} is better' if d[0] > 0 and not reg else f'{M9} is not better'}")
    ik = f"detection rate at {M3}'s FP/healthy, interpolated"
    out.append("supplementary, matched-FP detection interpolated (not in the gate): " + "; ".join(
        f"{p} - {q} {100 * delta[ik, p, q][0]:+.1f}, p={delta[ik, p, q][3]:.4f}" for p, q in PAIRS))
    verdict = "\n".join(out)
    md = lambda df: "\n".join("| " + " | ".join(x) + " |" for x in [list(df.columns), ["---"] * df.shape[1], *df.astype(str).values.tolist()])
    n = list(NAMES.values())
    (a.out / "iid_test_comparison.md").write_text(
        f"# {M3} vs {M5} vs report-filtered students (seed {SEED})\n\nImage-only, 318 lesion scans (`pancreas_lesion_all`) and 200 healthy scans "
        "(`pancreas_healthy200`). 95% CIs and p-values: 10,000 paired bootstrap resamples, seed 42, not corrected for multiple comparisons.\n\n"
        f"## Gate\n\n```\n{verdict}\n```\n\n## Metrics\n\n{md(t[['metric', *n]])}\n\n"
        f"Thresholds for matched FP: {'; '.join(f'{NAMES[m]} {x}' for m, x in thr.items())}\n\n"
        f"## Paired differences\n\nRates in percentage points.\n\n{md(t[['metric', *(f'{p} - {q}' for p, q in PAIRS)]])}\n\n"
        "The test set has no solid/cystic label, so that split is not reported.\n")
    print(verdict)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["score", "compare"])
    ap.add_argument("--root", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--models", nargs="+", help="default: all four")
    ap.add_argument("--seed", type=int, default=0, help="labelled draw")
    ap.add_argument("-j", type=int, default=6)
    a = ap.parse_args()
    setup(a.seed)
    a.models = a.models or list(MODELS)
    assert set(a.models) <= set(MODELS), a.models
    {"score": score, "compare": compare}[a.step](a)
