#!/usr/bin/env python3
"""Task 1 follow-up: location and location+size (50 %) matches of group A by lesion type and size, next to the luck rate.
Luck = the same report matched to the faint candidates of every C and D scan (exact mean over all 398, no random draws)."""
import numpy as np
import pandas as pd
from audit_tables import BINS, SEG, TYPES, md, segs

N = "notes/audit_303_merlin/"
p = pd.read_csv(N + "per_scan.csv", index_col=0)
c = pd.read_csv(N + "candidates.csv")
c = c[c.threshold == "faint"]
A = p[p.pool_group == "A_localized_lesion"].copy()
cd = p.index[p.pool_group.isin(["C_clean_normal", "D_hard_negative"])]
q = c[c.study_id.isin(cd)]
near, d, sid = q[[f"dist_{k}_mm" for k in SEG]].to_numpy() <= 20, q.axial_diameter_mm.to_numpy(), q.study_id.to_numpy()
luck = []
for l, s in zip(A.loc_used, A.largest_axial_diameter_mm):
    m = (near & np.array(segs(l))).any(1)
    luck.append((len(set(sid[m])) / len(cd), len(set(sid[m & (np.abs(d - s) <= 0.5 * s)])) / len(cd)))
A[["luck_loc", "luck_both"]] = luck
rows = []
for t in [*TYPES, "all"]:
    for b in [*BINS, "all"]:
        x = A[((A.lesion_type_overall == t) | (t == "all")) & ((A.size_bin == b) | (b == "all"))]
        n, l, s = len(x), int(x.faint_loc.sum()), int(x.faint_loc50.sum())
        rows.append({"type": t, "size_mm": b, "reports": n, "location": f"{l} ({100*l/n:.1f}%)", "luck location": f"{100*x.luck_loc.mean():.1f}%",
                     "location+size": f"{s} ({100*s/n:.1f}%)", "luck location+size": f"{100*x.luck_both.mean():.1f}%"})
t = pd.DataFrame(rows)
t.to_csv(N + "table6_match_by_type_size.csv", index=False)
print(len(cd), "C/D scans\n" + md(t))
for k in ("faint_loc", "faint_loc50"):
    v = A[A[k] == 1].lesion_type_overall.value_counts()
    print(k, v.to_dict(), (100 * v / v.sum()).round(1).to_dict())
print("all A", (100 * A.lesion_type_overall.value_counts(normalize=True)).round(1).to_dict())
