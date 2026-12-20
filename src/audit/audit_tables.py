#!/usr/bin/env python3
"""Stage 3 of the 303 Merlin candidate audit (task 1): match candidates to the report and write the tables.

Location match: any voxel of the candidate within 20 mm of a reported sub-segment (neck = head or body; several reported
sub-segments = any of them). Size match: |candidate axial diameter - report| <= 30 % or 50 % of the report diameter.
Chance level: each group A report is given to other scans (mean of 20 random draws) with the candidates left unchanged:
  same-group = another A scan's candidates, C+D = a scan with no reported lesion.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

SEG = ("head", "body", "tail")
THR = ("faint", "sure", "p01", "p10", "binary")
BINS = ["<10", "10-20", "20-50", ">=50"]
TYPES = ["solid", "mixed", "cystic", "indeterminate"]


def segs(loc):
    s = set(str(loc).split(";")) if isinstance(loc, str) else set()
    if "neck" in s:
        s |= {"head", "body"}
    return tuple(x in s for x in SEG)


def wilson(k, n):
    if n == 0:
        return ""
    p, z = k / n, 1.96
    c, h = (p + z * z / 2 / n) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return f"{100 * (c - h):.0f}-{100 * (c + h):.0f}"


def match(loc, size, near, d):
    """loc (3,) bool, size mm, near (n,3) bool, d (n,) mm -> loc match, loc+30 %, loc+50 %, best |rel err| of loc-matched"""
    m = (near & loc).any(1)
    rel = np.abs(d - size) / size
    r = rel[m].min() if m.any() else np.inf
    return bool(m.any()), bool(r <= 0.3), bool(r <= 0.5), r


def md(df):
    r = [list(map(str, df.columns)), ["---"] * len(df.columns), *df.astype(object).map(str).values.tolist()]
    return "\n".join("| " + " | ".join(x) + " |" for x in r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fields", type=Path, default=Path("data/merlin_pancreas_scan_fields.csv"))
    ap.add_argument("--exclude", type=Path, default=Path("data/merlin_exclude.csv"))
    ap.add_argument("--in_dir", type=Path, required=True)
    ap.add_argument("--organ", default="totalseg")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    f = pd.read_csv(a.fields)
    n0 = len(f)
    f = f[~f.study_id.isin(pd.read_csv(a.exclude).study_id)].set_index("study_id")
    s1 = pd.read_csv(a.in_dir / "stage1.csv").set_index("study_id")
    org = pd.read_csv(a.in_dir / f"organ_{a.organ}.csv").set_index("study_id")
    print(f"IDs: CSV {n0} -> {len(f)} after exclusion | predictions {len(s1)} | CSV only {len(set(f.index) - set(s1.index))} "
          f"| predictions only {len(set(s1.index) - set(f.index))} | organ masks {len(org)}, errors {org.error.notna().sum()}")
    f["loc_used"] = f.largest_lesion_location.fillna(f.head_body_tail_all)
    f["size_bin"] = pd.cut(f.largest_axial_diameter_mm, [0, 10, 20, 50, 1e4], right=False, labels=BINS).astype(object)
    c = pd.read_csv(a.in_dir / f"candidates_{a.organ}.csv").set_index("study_id")

    # ---- table 1: group x detection
    f["binary"] = s1.n_mask_vox.reindex(f.index) > 0
    f["binary_005"] = s1.mask_cm3.reindex(f.index) >= 0.005  # the count used in CONTEXT.md (427)
    f["faint"] = s1.n_faint_vox.reindex(f.index) > 0
    rows = []
    for g, x in [*f.groupby("pool_group"), ("all", f)]:
        r = dict(group=g, scans=len(x))
        for k in ("binary", "binary_005", "faint"):
            r[k] = f"{x[k].sum()} ({100 * x[k].mean():.1f}%, CI {wilson(x[k].sum(), len(x))})"
        r["share of binary calls"] = f"{100 * x.binary.sum() / f.binary.sum():.1f}%"
        rows.append(r)
    t1 = pd.DataFrame(rows)
    t1.to_csv(a.out / "table1_group_detection.csv", index=False)
    print("\n## Table 1\n" + md(t1))

    # ---- per-scan matching
    # scans without any faint voxel need no organ mask: they have no candidate whatever the organ is
    no_mask = f.index[f.faint & ~f.index.isin(org.index[org.error.isna()])]
    if len(no_mask):
        print(f"WARNING: {len(no_mask)} scans with faint voxels have no usable organ mask and are left out of tables 2-5")
    f = f.drop(no_mask)
    data = {}
    for t in THR:
        q = c[c.threshold == t]
        data[t] = {s: (x[[f"dist_{k}_mm" for k in SEG]].to_numpy() <= 20, x.axial_diameter_mm.to_numpy(), x)
                   for s, x in q.groupby(level=0)}
    none = (np.zeros((0, 3), bool), np.zeros(0), None)
    out = f[["pool_group", "split", "lesion_type_overall", "lesion_count", "largest_lesion_type", "largest_lesion_location",
             "loc_used", "largest_axial_diameter_mm", "size_bin"]].copy()
    for k in ("organ_source", "pancreas_cm3", "pieces"):
        out[k] = org[k].reindex(out.index)
    for t in THR:
        r = []
        for s, x in f.iterrows():
            near, d, q = data[t].get(s, none)
            v = dict(n=len(d), largest_diam_mm=d.max() if len(d) else np.nan, n_near_pancreas=int(near.any(1).sum()))
            if isinstance(x.loc_used, str):
                loc = np.array(segs(x.loc_used))
                v["loc"] = bool((near & loc).any())
                if x.largest_axial_diameter_mm > 0:
                    _, v["loc30"], v["loc50"], e = match(loc, x.largest_axial_diameter_mm, near, d)
                    hit = (near & loc).any(1)
                    if hit.any():
                        i = np.where(hit, np.abs(d - x.largest_axial_diameter_mm), np.inf).argmin()
                        v["best_candidate"] = int(q.candidate.iloc[i])
                        v["best_diam_mm"] = d[i]
            r.append(v)
        out = out.join(pd.DataFrame(r, index=f.index).add_prefix(f"{t}_"))
    for t in THR:  # count columns as integers, never object (a sum over object bools is a logical OR)
        for k in ("loc", "loc30", "loc50"):
            out[f"{t}_{k}"] = out[f"{t}_{k}"].astype("boolean").astype("Int64")
    out.to_csv(a.out / "per_scan.csv", float_format="%.4g")

    A = out[out.pool_group == "A_localized_lesion"]

    def strat(x, t):
        n, z, l, l3, l5 = len(x), (x[f"{t}_n"] == 0).sum(), x[f"{t}_loc"].sum(), x[f"{t}_loc30"].sum(), x[f"{t}_loc50"].sum()
        return {"n": n, "no candidate": z, "candidate elsewhere only": n - z - l, "location": l, "location+size 30%": l3,
                "location+size 50%": l5, "zero overlap %": round(100 * (n - l) / n, 1) if n else np.nan,
                "zero overlap CI": wilson(n - l, n), "location %": round(100 * l / n, 1) if n else np.nan}

    rows = []
    for ty in [*TYPES, "all"]:
        for b in [*BINS, "all"]:
            x = A[(True if ty == "all" else A.lesion_type_overall == ty) & (True if b == "all" else A.size_bin == b)] \
                if not (ty == "all" and b == "all") else A
            rows.append(dict(type=ty, size_mm=b, **strat(x, "faint")))
    t2 = pd.DataFrame(rows)
    t2.to_csv(a.out / "table2_candidate_overlap.csv", index=False)
    print("\n## Table 2 (margin > -6.907)\n" + md(t2))

    t3 = pd.DataFrame([dict(threshold=t, type=ty, **strat(A if ty == "all" else A[A.lesion_type_overall == ty], t))
                       for t in THR for ty in ("solid", "all")])
    t3.to_csv(a.out / "table3_thresholds.csv", index=False)
    print("\n## Table 3 (thresholds)\n" + md(t3))

    # ---- chance level
    rng = np.random.default_rng(0)
    rep = [(np.array(segs(l)), s) for l, s in zip(A.loc_used, A.largest_axial_diameter_mm)]
    CD = out.index[out.pool_group.isin(["C_clean_normal", "D_hard_negative"])].to_numpy()
    rows = []
    for t in THR:
        real = [match(l, s, *data[t].get(i, none)[:2])[:3] for i, (l, s) in zip(A.index, rep)]
        rows.append(dict(threshold=t, candidates_from="own scan", **dict(zip(("location %", "loc+30 %", "loc+50 %"), 100 * np.mean(real, 0)))))
        for name, pool in (("another A scan", A.index.to_numpy()), ("C+D scan", CD)):
            if len(pool) == 0:
                continue
            m = [np.mean([match(l, s, *data[t].get(i, none)[:2])[:3] for i, (l, s) in
                          zip(rng.permutation(pool) if len(pool) == len(rep) else rng.choice(pool, len(rep)), rep)], 0) for _ in range(20)]
            rows.append(dict(threshold=t, candidates_from=name, **dict(zip(("location %", "loc+30 %", "loc+50 %"), 100 * np.mean(m, 0)))))
    t4 = pd.DataFrame(rows).round(1)
    t4.to_csv(a.out / "table4_chance.csv", index=False)
    print("\n## Table 4 (chance)\n" + md(t4))

    # ---- candidates per scan
    t5 = pd.DataFrame([dict(threshold=t, group=g, **{"median n": x[f"{t}_n"].median(), "mean n": round(x[f"{t}_n"].mean(), 2),
                       "max n": x[f"{t}_n"].max(), "% none": round(100 * (x[f"{t}_n"] == 0).mean(), 1),
                       "% none within 20 mm of pancreas": round(100 * (x[f"{t}_n_near_pancreas"] == 0).mean(), 1)})
                       for t in ("faint", "binary") for g, x in out.groupby("pool_group")])
    t5.to_csv(a.out / "table5_burden.csv", index=False)
    print("\n## Table 5 (burden)\n" + md(t5))
    so, L = A[A.lesion_type_overall == "solid"], A.faint_loc.mean()
    print(f"\nPass (a) sized A with location-matched candidate: {A.faint_loc.sum()}/{len(A)} = {100 * L:.1f}% (need >= 60)")
    print(f"Unlock (b) solid A with zero overlap: {(so.faint_loc == 0).sum()}/{len(so)} = {100 * (1 - so.faint_loc.mean()):.1f}% (limit 30-40)")
