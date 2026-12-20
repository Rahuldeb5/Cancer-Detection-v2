#!/usr/bin/env python3
"""Flag scans whose liver is not on the patient's right of the pancreas / kidneys (mirrored CT, situs inversus or a failed mask).
Head/body/tail (candidate_features.py) assumes the head is on the patient's right.   check_laterality.py <mask_dir> <out.csv>"""
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd


def one(p):
    im = nib.load(p)
    a = np.asanyarray(im.dataobj)
    txt = b"".join(bytes(e.get_content()) if isinstance(e.get_content(), (bytes, bytearray)) else str(e.get_content()).encode()
                   for e in im.header.extensions).decode(errors="ignore")
    r = dict(study_id=p.name[:-7])
    for v, n in re.findall(r'Key="(\d+)"[^>]*>\s*(?:<!\[CDATA\[)?(\w+)', txt):
        c = (a == int(v)).sum((1, 2))
        r[n + "_cm3"] = c.sum() * abs(np.linalg.det(im.affine[:3, :3])) / 1000
        r[n + "_x"] = (c @ np.arange(len(c))) / c.sum() * im.affine[0, 0] + im.affine[0, 3] if c.sum() else np.nan
    return r


if __name__ == "__main__":
    ps = sorted(p for p in Path(sys.argv[1]).glob("*.nii.gz") if ".tmp" not in p.name)
    with Pool(6) as pool:
        d = pd.DataFrame(pool.map(one, ps, chunksize=4))
    d["liver_minus_pancreas_x"] = d.liver_x - d.pancreas_x  # RAS: > 0 = liver on the patient's right of the pancreas
    d["mirrored"] = (d.liver_minus_pancreas_x < 0) | (d.kidney_right_x < d.kidney_left_x)
    d.to_csv(sys.argv[2], index=False, float_format="%.4g")
    print(len(d), "scans | flagged:")
    print(d[d.mirrored | (d.pancreas_cm3 < 15) | d.pancreas_cm3.isna()].to_string())
