#!/usr/bin/env python
"""Merlin frozen layer4 (MaskCLIP-style) spatial map probe for pancreatic lesions.

Zero training. Loads Merlin's CLIP checkpoint (I3D ResNet-152 + Clinical-Longformer), applies the frozen 1x1x1
`contrastive_head` to every layer4 cell before global average pooling, scores each cell against text prompts, and
runs a pointing game against AbdomenAtlas GT tumor masks with exact per-scan chance baselines.

Pool: pancreas lesion rows of data/iid_train_labeled_seed{0,1,2}.csv + data/iid_train_val.csv + the 5 clean unused
reserve 1-2 cm rows (notes/train_set_rebuild/reserve_status.csv). Stratified sample on native 3D max diameter.

Run from the repo root with the project venv:
    .venv/bin/python outputs/merlin_maskclip_probe/probe_merlin_maskclip.py --n-scans 50 --seed 42
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
import types
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import torch

REPO = Path(__file__).resolve().parents[2]
DATA_ROOT = Path("/home/rahuldeb5/datasets/AbdomenAtlasFiltered")
MERLIN_DIR = Path("/home/rahuldeb5/models/Cancer-Detection-v2/merlin")
CKPT = MERLIN_DIR / "weights/i3_resnet_clinical_longformer_best_clip_04-02-2024_23-21-36_epoch_99.pt"
LONGFORMER_DIR = MERLIN_DIR / "clinical_longformer"  # config + tokenizer only; weights come from CKPT
MERLIN_COMMIT = "e1552df771367aa2589ec7dcfd3151dc91f8ce74"

ROI = (224, 224, 160)  # RAS (x, y, z) after Merlin preprocessing
GRID = (10, 7, 7)  # layer4 (z', x', y'), verified at runtime
CELL = (16, 32, 32)  # stride (voxels per cell) along (z, x, y)
# Cell -> voxel footprints, per axis, as edges. "centered" (primary): measured layer4 receptive-field centres sit at
# voxel 16j (z) and ~32j (x, y) (stride-2 pad-1 convs; see rf_alignment.txt), so cell j owns [s*j - s/2, s*j + s/2),
# edge cells absorb the rest. "block" (sensitivity): naive [s*j, s*(j+1)) blocks, half a cell (24 mm) off-centre.
def _edges(n, s, L, centered):
    if not centered:
        return [s * j for j in range(n + 1)]
    return [0] + [s * j - s // 2 for j in range(1, n)] + [L]
EDGES = {fp: {"z": _edges(GRID[0], CELL[0], ROI[2], fp == "centered"),
              "x": _edges(GRID[1], CELL[1], ROI[0], fp == "centered"),
              "y": _edges(GRID[2], CELL[2], ROI[1], fp == "centered")} for fp in ("centered", "block")}
FP_SUFFIX = {"centered": "", "block": "_blk"}
SMALL_MM = 20.0
SPACING = (1.5, 1.5, 3.0)
DILATE_MM = 20.0

# Fixed before any scan was scored. No head/body/tail/neck/uncinate terms (spatial argmax must not be pulled to a
# sub-region). Report-style phrasing follows Merlin's training reports ("Pancreas: Normal." from Merlin's demo).
PROMPTS = {
    "short": {
        "pos": ["pancreatic mass", "pancreatic lesion", "pancreatic cyst"],
        "neg": ["normal pancreas", "no pancreatic lesion", "unremarkable pancreas"],
    },
    "report": {
        "pos": [
            "hypodense pancreatic lesion",
            "focal pancreatic mass",
            "Pancreas: There is a hypoattenuating mass in the pancreas.",
            "Pancreas: Cystic pancreatic lesion, likely a side branch IPMN.",
        ],
        "neg": [
            "Pancreas: Normal.",
            "Pancreas: Normal. No pancreatic lesions. No pancreatic ductal dilatation.",
            "The pancreas is unremarkable.",
        ],
    },
}
PRIMARY = dict(prompt="short_ens", metric="dot", score="diff", scope="box", k=1, crit="any", stratum="<20mm")
GATE_MARGIN = 0.15
GATE_ALPHA = 0.05


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------------------------- Merlin model
def load_merlin(device):
    """Build Merlin from the pinned repo (bypassing merlin/__init__, which imports peft for report generation),
    without downloading ImageNet ResNet-152 or Longformer weights: every weight comes from the CLIP checkpoint."""
    for name, sub in [("merlin", "merlin"), ("merlin.models", "merlin/models"), ("merlin.data", "merlin/data")]:
        mod = types.ModuleType(name)
        mod.__path__ = [str(MERLIN_DIR / "Merlin" / sub)]
        sys.modules[name] = mod
    import torchvision
    import transformers
    from merlin.models import build

    r152 = torchvision.models.resnet152
    build.torchvision.models.resnet152 = lambda pretrained=False, **k: r152(weights=None)
    tok = transformers.AutoTokenizer.from_pretrained(str(LONGFORMER_DIR))
    cfg = transformers.AutoConfig.from_pretrained(str(LONGFORMER_DIR))
    build.AutoTokenizer = types.SimpleNamespace(from_pretrained=lambda *a, **k: tok)
    build.AutoModel = types.SimpleNamespace(from_pretrained=lambda *a, **k: transformers.AutoModel.from_config(cfg))
    model = build.MerlinArchitecture()
    sd = torch.load(CKPT, map_location="cpu", weights_only=True)
    model.load_state_dict(sd, strict=True)
    model.eval().requires_grad_(False)
    return model.to(device)


@torch.no_grad()
def layer4_features(i3, x):
    """Exactly I3ResNet.forward up to layer4 (gradient checkpointing is a no-op without grad). x: (B,1,X,Y,Z)."""
    x = x.permute(0, 1, 4, 2, 3)  # -> (B, 1, Z, X, Y)
    x = torch.cat((x, x, x), dim=1)
    x = i3.maxpool(i3.relu(i3.bn1(i3.conv1(x))))
    x = i3.layer4(i3.layer3(i3.layer2(i3.layer1(x))))
    return x  # (B, 2048, Z', X', Y')


@torch.no_grad()
def project_cells(i3, f):
    return i3.contrastive_head(f)  # (B, 512, Z', X', Y'), 1x1x1 conv = per-cell linear map incl. bias


@torch.no_grad()
def encode_prompts(model, device):
    texts, idx = [], {}
    for fam, d in PROMPTS.items():
        for pol in ("pos", "neg"):
            for p in d[pol]:
                idx[(fam, pol, p)] = len(texts)
                texts.append(p)
    emb = model.encode_text(texts).float()
    emb = emb / emb.norm(dim=-1, keepdim=True)
    vecs = {}  # name -> unit vector (512,)
    for fam, d in PROMPTS.items():
        for pol in ("pos", "neg"):
            e = emb[[idx[(fam, pol, p)] for p in d[pol]]]
            m = e.mean(0)
            vecs[f"{fam}_{pol}_ens"] = m / m.norm()
        if fam == "short":
            for i, p in enumerate(d["pos"]):
                vecs[f"short_pos_{i}"] = emb[idx[(fam, "pos", p)]]
    cos = (emb @ emb.T).cpu().numpy()
    return vecs, texts, cos


# ----------------------------------------------------------------------------------------------- data
def safe_load(bid):
    """CT + tumor + pancreas in the CT's native voxel grid, with the CT affine (authoritative)."""
    ct_img = nib.load(DATA_ROOT / "image_only" / bid / "ct.nii.gz")
    ct = np.asanyarray(ct_img.dataobj.get_unscaled())
    seg = DATA_ROOT / "mask_only" / bid / "segmentations"
    masks = {}
    for name, f in [("tumor", "pancreatic_lesion"), ("pancreas", "pancreas")]:
        m = np.asanyarray(nib.load(seg / f"{f}.nii.gz").dataobj) > 0.5  # int8 -128/127 scaled masks
        if m.shape != ct.shape:
            raise ValueError(f"{bid}: {name} shape {m.shape} != CT {ct.shape}")
        masks[name] = m
    frac = masks["tumor"].mean()
    if not (0 < frac < 0.3):
        raise ValueError(f"{bid}: tumor fraction {frac}")
    return ct, masks, ct_img.affine


def max_diameter_mm(mask, affine):
    """Max 3D Feret diameter (voxel centres, world mm via the CT affine) of the largest 26-connected component."""
    from scipy import ndimage
    from scipy.spatial import ConvexHull, distance

    lab, n = ndimage.label(mask, structure=np.ones((3, 3, 3)))
    sizes = np.bincount(lab.ravel())[1:]
    big = lab == (np.argmax(sizes) + 1)
    surf = big & ~ndimage.binary_erosion(big, structure=np.ones((3, 3, 3)))
    pts = np.argwhere(surf).astype(np.float64)
    pts = nib.affines.apply_affine(affine, pts)
    if len(pts) > 4:
        try:
            pts = pts[ConvexHull(pts).vertices]
        except Exception:
            pass
    d = distance.pdist(pts).max() if len(pts) > 1 else 0.0
    vox_cm3 = abs(np.linalg.det(affine[:3, :3])) / 1000
    return float(d), int(n), float(sizes.max() * vox_cm3), float(sizes.sum() * vox_cm3)


def build_pool():
    rows = []
    for tag in ("seed0", "seed1", "seed2"):
        d = pd.read_csv(REPO / f"data/iid_train_labeled_{tag}.csv")
        d["source"] = tag
        rows.append(d)
    v = pd.read_csv(REPO / "data/iid_train_val.csv")
    v["source"] = "val"
    rows.append(v)
    pool = pd.concat(rows)
    pool = pool[(pool.organ == "pancreas") & (pool.label != "healthy")]
    pool = pool.groupby("BDMAP ID", as_index=False).agg(
        source=("source", lambda s: "+".join(s)), label=("label", "first"),
        csv_diam_cm=("largest diameter (cm)", "first"))
    rs = pd.read_csv(REPO / "notes/train_set_rebuild/reserve_status.csv")
    rs = rs[(rs.organ == "pancreas") & (rs.label == "lesion (1-2 cm)") & (rs.clean == True) & rs.used_in.isna()]
    rs = rs[~rs["BDMAP ID"].isin(pool["BDMAP ID"])]
    res = pd.read_csv(REPO / "data/iid_train_reserve.csv")
    res = res[(res.organ == "pancreas") & res["BDMAP ID"].isin(rs["BDMAP ID"])]
    extra = pd.DataFrame({"BDMAP ID": res["BDMAP ID"], "source": "reserve", "label": res["label"],
                          "csv_diam_cm": res["largest diameter (cm)"]})
    return pd.concat([pool, extra], ignore_index=True)


def diameters(pool, cache):
    if cache.exists():
        c = pd.read_csv(cache)
        if set(c["BDMAP ID"]) >= set(pool["BDMAP ID"]):
            return pool.merge(c, on="BDMAP ID")
    out = []
    for i, bid in enumerate(pool["BDMAP ID"]):
        img = nib.load(DATA_ROOT / "mask_only" / bid / "segmentations/pancreatic_lesion.nii.gz")
        ct_img = nib.load(DATA_ROOT / "image_only" / bid / "ct.nii.gz")
        m = np.asanyarray(img.dataobj) > 0.5
        d, n, big_cm3, tot_cm3 = max_diameter_mm(m, ct_img.affine)
        out.append(dict(**{"BDMAP ID": bid}, diam3d_mm=d, n_components=n, largest_cc_cm3=big_cm3,
                        tumor_cm3=tot_cm3, native_mvox=float(np.prod(ct_img.shape) / 1e6)))
        log(f"  diameter {i + 1}/{len(pool)} {bid}: {d:.1f} mm ({n} cc)")
    c = pd.DataFrame(out)
    c.to_csv(cache, index=False)
    return pool.merge(c, on="BDMAP ID")


def sample(pool, n, seed):
    rng = np.random.default_rng(seed)
    small = pool[pool.diam3d_mm < SMALL_MM]
    large = pool[pool.diam3d_mm >= SMALL_MM]
    n_small = min(len(small), n // 2)
    s = small.iloc[np.sort(rng.choice(len(small), n_small, replace=False))]
    l = large.iloc[np.sort(rng.choice(len(large), n - n_small, replace=False))]
    return pd.concat([s, l]).reset_index(drop=True)


def merlin_transforms():
    """Merlin's ImageTransforms (merlin/data/monai_transforms.py) minus LoadImaged/EnsureChannelFirstd, applied
    to CT + masks; masks use nearest. Split after Spacingd so the pre-crop tumor voxels can be counted."""
    from monai.transforms import (CenterSpatialCropd, Compose, Orientationd, ScaleIntensityRanged, Spacingd,
                                  SpatialPadd)

    k = ["image", "tumor", "pancreas"]
    a = Compose([
        Orientationd(keys=k, axcodes="RAS"),
        Spacingd(keys=k, pixdim=SPACING, mode=("bilinear", "nearest", "nearest")),
    ])
    b = Compose([
        ScaleIntensityRanged(keys=["image"], a_min=-1000, a_max=1000, b_min=0.0, b_max=1.0, clip=True),
        SpatialPadd(keys=k, spatial_size=list(ROI)),
        CenterSpatialCropd(keys=k, roi_size=list(ROI)),
    ])
    return a, b


def preprocess(ct, masks, affine):
    from monai.data import MetaTensor

    aff = torch.as_tensor(affine, dtype=torch.float64)
    d = {
        "image": MetaTensor(torch.from_numpy(ct.astype(np.float32))[None], affine=aff.clone()),
        "tumor": MetaTensor(torch.from_numpy(masks["tumor"].astype(np.float32))[None], affine=aff.clone()),
        "pancreas": MetaTensor(torch.from_numpy(masks["pancreas"].astype(np.float32))[None], affine=aff.clone()),
    }
    ta, tb = merlin_transforms()
    d = ta(d)
    tumor_pre = int((d["tumor"] > 0.5).sum())
    pre_shape = tuple(d["image"].shape[1:])
    d = tb(d)
    img = d["image"].as_tensor().float()  # (1, 224, 224, 160)
    tum = (d["tumor"].as_tensor()[0] > 0.5).numpy()
    pan = (d["pancreas"].as_tensor()[0] > 0.5).numpy()
    return img, tum, pan, tumor_pre, pre_shape


# ----------------------------------------------------------------------------------------------- geometry
def cell_counts(mask, fp="centered"):
    """(X,Y,Z) bool -> per-cell voxel counts in layer4 order (Z', X', Y') for footprint fp."""
    e = EDGES[fp]
    m = mask.astype(np.int64)
    m = np.add.reduceat(m, e["x"][:-1], axis=0)
    m = np.add.reduceat(m, e["y"][:-1], axis=1)
    m = np.add.reduceat(m, e["z"][:-1], axis=2)
    return m.transpose(2, 0, 1)


def _axis_cells(edges, lo, hi):
    return [j for j in range(len(edges) - 1) if edges[j] <= hi and edges[j + 1] > lo]


def box_cells(mask, dilate_vox=(0, 0, 0), fp="centered"):
    """Cells (Z',X',Y') whose footprint overlaps the bounding box of mask (optionally dilated, clipped)."""
    e = EDGES[fp]
    idx = np.argwhere(mask)
    lo = np.maximum(idx.min(0) - np.array(dilate_vox), 0)
    hi = np.minimum(idx.max(0) + np.array(dilate_vox), np.array(ROI) - 1)
    sel = np.zeros(GRID, bool)
    for z in _axis_cells(e["z"], lo[2], hi[2]):
        for x in _axis_cells(e["x"], lo[0], hi[0]):
            for y in _axis_cells(e["y"], lo[1], hi[1]):
                sel[z, x, y] = True
    return sel


def cell_of(edges, v):
    return int(np.searchsorted(edges, v, side="right") - 1)


def chance_topk(N, K, k):
    k = min(k, N)
    if N == 0 or K == 0:
        return 0.0
    return 1.0 - math.comb(N - K, k) / math.comb(N, k)


def topk_hit(score, cand, hit, k):
    s = np.where(cand, score, -np.inf).ravel()
    order = np.argsort(-s, kind="stable")[: min(k, int(cand.sum()))]
    return bool(hit.ravel()[order].any()), order


def poisson_binom_sf(k_obs, p):
    """P(X >= k_obs) for X = sum of independent Bernoulli(p_i)."""
    p = np.asarray(p, float)
    try:
        from scipy.stats import poisson_binom
        return float(poisson_binom.sf(k_obs - 1, p)) if len(p) else float("nan")
    except ImportError:
        dist = np.zeros(len(p) + 1)
        dist[0] = 1.0
        for pi in p:
            dist[1:] = dist[1:] * (1 - pi) + dist[:-1] * pi
            dist[0] *= 1 - pi
        return float(dist[k_obs:].sum())


# ----------------------------------------------------------------------------------------------- sanity checks
@torch.no_grad()
def sanity_checks(model, img, device, out):
    i3 = model.encode_image.i3_resnet
    rep = {}
    rep["contrastive_head"] = repr(i3.contrastive_head)
    rep["avgpool"] = repr(i3.avgpool)
    linear = isinstance(i3.contrastive_head, torch.nn.Conv3d) and i3.contrastive_head.kernel_size == (1, 1, 1)
    rep["head_is_single_1x1x1_conv"] = bool(linear)
    log(f"[sanity] contrastive_head = {rep['contrastive_head']} (single linear 1x1x1 conv: {linear})")
    log(f"[sanity] avgpool = {rep['avgpool']}")
    assert linear

    x = img[None].to(device)  # (1,1,224,224,160)
    f = layer4_features(i3, x)
    rep["layer4_shape"] = list(f.shape)
    log(f"[sanity] layer4 shape = {tuple(f.shape)}  (input permuted (B,1,X,Y,Z)->(B,1,Z,X,Y) inside Merlin)")
    assert tuple(f.shape[2:]) == GRID, f.shape

    # exact additive decomposition: mean over cells of projected features == Merlin's own global embedding
    v = project_cells(i3, f).flatten(2).mean(-1)
    g, _ = model.encode_image(x)
    diff = float((v - g).abs().max())
    rep["global_max_abs_diff"] = diff
    rep["global_embedding_max_abs"] = float(g.abs().max())
    log(f"[sanity] max|mean_cells(head(f_i)) - Merlin global| = {diff:.3e} (|g|max {g.abs().max():.3f})")
    assert diff < 1e-4 * max(1.0, float(g.abs().max())), diff

    # slab perturbation tests. (input axis in (X,Y,Z), feature axis in (Z',X',Y'), cell index, stride, thin width)
    tests = {"z": (2, 0, 4, CELL[0], 2), "x": (0, 1, 2, CELL[1], 4), "y": (1, 2, 5, CELL[2], 4)}

    def perturb(in_ax, a, b):
        xp = x.clone()
        sl = [slice(None)] * 5
        sl[2 + in_ax] = slice(a, b)
        xp[tuple(sl)] = 1.0 - xp[tuple(sl)]  # invert the slab
        return (layer4_features(i3, xp) - f)[0].abs().sum(0)  # (Z',X',Y')

    def profile(delta, ax):
        return delta.sum(dim=tuple(a for a in range(3) if a != ax)).cpu().numpy()

    rep["slab_tests"] = {}
    for name, (in_ax, f_ax, c, st, w) in tests.items():
        # (b) thin slab at the theoretical receptive-field centre s*c (asserted)
        a, b = st * c - w // 2, st * c + w // 2
        delta = perturb(in_ax, a, b)
        prof = profile(delta, f_ax)
        peak = int(np.argmax(prof))
        # (a) transposition: the matching feature axis must be the most concentrated one
        conc = {ax: float(profile(delta, ax).max() / profile(delta, ax).mean()) for ax in range(3)}
        rep["slab_tests"][f"thin_{name}"] = dict(cell=c, voxels=[a, b - 1], peak=peak, concentration=conc,
                                                profile=[round(float(v), 3) for v in prof / prof.max()])
        log(f"[sanity] thin {name}-slab at RF centre (voxels {a}-{b - 1}, cell {c}) -> feature axis {f_ax} peak "
            f"{peak}; profile {np.round(prof / prof.max(), 2).tolist()}; peak/mean by feature axis (Z',X',Y') "
            f"{[round(conc[k], 2) for k in range(3)]}")
        assert max(conc, key=conc.get) == f_ax, f"{name}: axes transposed? {conc}"
        assert peak == c, f"{name}: thin slab at RF centre peaks at {peak}, expected {c}"
        # full-cell slabs for both footprints (logged only)
        for fpn in ("centered", "block"):
            a, b = EDGES[fpn][name][c], EDGES[fpn][name][c + 1]
            prof = profile(perturb(in_ax, a, b), f_ax)
            pk = int(np.argmax(prof))
            rep["slab_tests"][f"{fpn}_{name}"] = dict(cell=c, voxels=[a, b - 1], peak=pk,
                                                    profile=[round(float(v), 3) for v in prof / prof.max()])
            log(f"[sanity]   {fpn} footprint {name}-slab cell {c} (voxels {a}-{b - 1}) -> peak {pk}; "
                f"profile {np.round(prof / prof.max(), 2).tolist()}")
    (out / "sanity_checks.json").write_text(json.dumps(rep, indent=2))
    return rep


def check_transform_equivalence(bid):
    """Our MetaTensor wrap vs Merlin's own ImageTransforms (LoadImaged) on the CT: must be identical."""
    from merlin.data.monai_transforms import ImageTransforms

    ref = ImageTransforms({"image": str(DATA_ROOT / "image_only" / bid / "ct.nii.gz")})["image"]
    ct, masks, aff = safe_load(bid)
    img, *_ = preprocess(ct, masks, aff)
    d = float((torch.as_tensor(ref).float() - img).abs().max())
    log(f"[sanity] {bid}: max|Merlin ImageTransforms - our pipeline| = {d:.3e}, shape {tuple(ref.shape)}")
    assert d < 1e-5, d
    return d


# ----------------------------------------------------------------------------------------------- main loop
def score_maps(v, vecs):
    """v: (512, Z',X',Y') projected cells. Returns dict variant -> (Z',X',Y') numpy score map."""
    flat = v.flatten(1)  # (512, N)
    vn = flat / flat.norm(dim=0, keepdim=True)
    sims = {}
    for name, t in vecs.items():
        sims[("dot", name)] = (t @ flat).view(GRID)
        sims[("cos", name)] = (t @ vn).view(GRID)
    maps = {}
    for metric in ("dot", "cos"):
        for fam in ("short", "report"):
            pos, neg = sims[(metric, f"{fam}_pos_ens")], sims[(metric, f"{fam}_neg_ens")]
            maps[(f"{fam}_ens", metric, "raw")] = pos
            maps[(f"{fam}_ens", metric, "diff")] = pos - neg
        for i in range(3):
            p = sims[(metric, f"short_pos_{i}")]
            maps[(f"short_p{i}", metric, "raw")] = p
            maps[(f"short_p{i}", metric, "diff")] = p - sims[(metric, "short_neg_ens")]
    return {k: m.cpu().numpy() for k, m in maps.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-scans", type=int, default=50)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out-dir", type=Path, default=REPO / "outputs/merlin_maskclip_probe")
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--summarize-only", action="store_true", help="rebuild tables/overlays from saved CSVs + cache")
    args = ap.parse_args()
    out = args.out_dir
    if args.summarize_only:
        per = pd.read_csv(out / "per_scan_results.csv")
        summarize(per, pd.read_csv(out / "per_scan_long.csv"), out)
        make_overlays(per, out)
        return
    out.mkdir(parents=True, exist_ok=True)
    (out / "cache").mkdir(exist_ok=True)

    sys.path.insert(0, str(REPO / "src/nnunet"))
    from memguard import mem_available_gb, mem_slot, set_oom_priority

    set_oom_priority(500)
    torch.backends.cudnn.allow_tf32 = False
    torch.backends.cuda.matmul.allow_tf32 = False
    device = torch.device(args.device)
    t0 = time.time()

    # ---- pool + sample
    pool = build_pool()
    log(f"pool: {len(pool)} lesion scans ({pool.source.value_counts().to_dict()})")
    pool = diameters(pool, out / "pool_diameters.csv")
    sel = sample(pool, args.n_scans, args.seed)
    sel.to_csv(out / "selected_scans.csv", index=False)
    log(f"pool <20 mm (3D): {(pool.diam3d_mm < SMALL_MM).sum()}, >=20 mm: {(pool.diam3d_mm >= SMALL_MM).sum()}; "
        f"selected {len(sel)}: <20 mm {(sel.diam3d_mm < SMALL_MM).sum()}, >=20 mm {(sel.diam3d_mm >= SMALL_MM).sum()}; "
        f"largest native scan {sel.native_mvox.max():.0f} Mvox")

    # ---- model + text
    model = load_merlin(device)
    vecs, texts, tcos = encode_prompts(model, device)
    pd.DataFrame(tcos, index=texts, columns=texts).round(4).to_csv(out / "prompt_cosine.csv")
    model.encode_text.cpu()
    del model.encode_text
    torch.cuda.empty_cache()
    log(f"text: {len(texts)} prompts encoded; pos/neg ensemble cosine short "
        f"{float(vecs['short_pos_ens'] @ vecs['short_neg_ens']):.4f}, report "
        f"{float(vecs['report_pos_ens'] @ vecs['report_neg_ens']):.4f}")

    i3 = model.encode_image.i3_resnet
    dil = (math.ceil(DILATE_MM / SPACING[0]), math.ceil(DILATE_MM / SPACING[1]), math.ceil(DILATE_MM / SPACING[2]))
    rows, long_rows = [], []
    sanity_done = False
    for i, r in sel.iterrows():
        bid = r["BDMAP ID"]
        need = max(3.0, r.native_mvox * 1e6 * 40 / 1e9)
        with mem_slot(need):
            ct, masks, aff = safe_load(bid)
            img, tum, pan, tumor_pre, pre_shape = preprocess(ct, masks, aff)
            del ct, masks
        if not sanity_done:
            check_transform_equivalence(bid)
            sanity_checks(model, img, device, out)
            sanity_done = True
        with torch.no_grad():
            f = layer4_features(i3, img[None].to(device))
            v = project_cells(i3, f)[0].float()
        maps = score_maps(v, vecs)
        organ = pan | tum
        n_after = int(tum.sum())
        row = dict(scan_id=bid, source=r.source, csv_label=r.label, csv_diam_cm=r.csv_diam_cm,
                   diam3d_mm=round(r.diam3d_mm, 1), stratum="<20mm" if r.diam3d_mm < SMALL_MM else ">=20mm",
                   n_components=r.n_components, tumor_cm3=round(r.tumor_cm3, 2), native_mvox=round(r.native_mvox, 1),
                   resampled_shape="x".join(map(str, pre_shape)), tumor_vox_before_crop=tumor_pre,
                   tumor_vox_after_crop=n_after,
                   fov="none" if n_after == 0 else ("partial" if n_after < tumor_pre else "full"),
                   pancreas_vox_after_crop=int(pan.sum()))
        if n_after == 0:
            log(f"[{i + 1}/{len(sel)}] {bid}: tumor fully outside 224x224x160 FOV -> excluded")
            rows.append(row)
            continue
        evals = []  # (scope, cand, crit, hit-mask)
        for fp, suf in FP_SUFFIX.items():
            tc = cell_counts(tum, fp)
            oc = cell_counts(organ, fp)
            scopes = {"whole": np.ones(GRID, bool), "box": box_cells(organ, fp=fp), "box20": box_cells(organ, dil, fp)}
            hits = {f"any{suf}": tc >= 1, f"major{suf}": tc >= 0.5 * n_after}
            for sc, cand in scopes.items():
                N = int(cand.sum())
                row[f"N_{sc}{suf}"] = N
                for cr, h in hits.items():
                    K = int((h & cand).sum())
                    row[f"K_{sc}_{cr}"] = K
                    row[f"N_{sc}_{cr}"] = N
                    for k in (1, 3):
                        row[f"chance_top{k}_{sc}_{cr}"] = chance_topk(N, K, k)
                        # oracle-assisted pancreas-prior baseline: cells with most (pancreas U tumor) voxels
                        row[f"prior_top{k}_{sc}_{cr}"] = topk_hit(oc.astype(float), cand, h, k)[0]
                    evals.append((sc, cand, cr, h))
        for (pr, metric, score), m in maps.items():
            for sc, cand, cr, h in evals:
                if True:
                    for k in (1, 3):
                        hit, order = topk_hit(m, cand, h, k)
                        long_rows.append(dict(scan_id=bid, stratum=row["stratum"], prompt=pr, metric=metric,
                                              score=score, scope=sc, crit=cr, k=k, hit=hit,
                                              chance=row[f"chance_top{k}_{sc}_{cr}"], K=row[f"K_{sc}_{cr}"],
                                              N=row[f"N_{sc}_{cr}"]))
                        row[f"top{k}_{pr}_{metric}_{score}_{sc}_{cr}"] = hit
        # cache for overlays: slice at tumor centroid + all score maps
        zc = int(round(np.argwhere(tum)[:, 2].mean()))
        np.savez_compressed(out / "cache" / f"{bid}.npz", ct=img[0, :, :, zc].numpy().astype(np.float16),
                            tum=tum[:, :, zc], pan=pan[:, :, zc], zc=zc,
                            organ_box=np.array([np.argwhere(organ).min(0), np.argwhere(organ).max(0)]),
                            **{"|".join(k): m for k, m in maps.items()})
        rows.append(row)
        pk = PRIMARY
        log(f"[{i + 1}/{len(sel)}] {bid} {row['diam3d_mm']:.0f} mm fov={row['fov']} N_box={row['N_box']} "
            f"K_box={row['K_box_any']} primary top1={row[f'top1_{pk['prompt']}_dot_diff_box_any']} "
            f"| GPU peak {torch.cuda.max_memory_allocated() / 2**30:.1f} GB, RAM free {mem_available_gb():.1f} GB, "
            f"{time.time() - t0:.0f}s")

    per = pd.DataFrame(rows)
    per.to_csv(out / "per_scan_results.csv", index=False)
    lg = pd.DataFrame(long_rows)
    lg.to_csv(out / "per_scan_long.csv", index=False)
    summarize(per, lg, out)
    make_overlays(per, out)
    log(f"done in {(time.time() - t0) / 60:.1f} min")


# ----------------------------------------------------------------------------------------------- summary
def summarize(per, lg, out):
    ev = per[per.tumor_vox_after_crop > 0]
    fov = per.fov.value_counts().to_dict()
    recs = []
    strata = {"<20mm": ev.stratum == "<20mm", ">=20mm": ev.stratum == ">=20mm", "All": slice(None)}
    for keys, g in lg.groupby(["prompt", "metric", "score", "scope", "crit", "k"]):
        for sname in strata:
            gg = g if sname == "All" else g[g.stratum == sname]
            gg = gg[gg.K > 0] if keys[4].startswith("major") else gg  # majority: scans with no majority cell are unhittable
            if len(gg) == 0:
                continue
            kobs = int(gg.hit.sum())
            recs.append(dict(prompt=keys[0], metric=keys[1], score=keys[2], scope=keys[3], crit=keys[4], k=keys[5],
                             stratum=sname, n=len(gg), hits=kobs, hit_rate=kobs / len(gg),
                             chance=gg.chance.mean(), margin=kobs / len(gg) - gg.chance.mean(),
                             p_poisson_binom=poisson_binom_sf(kobs, gg.chance.values)))
    # pancreas-prior baseline rows
    for sc in ("whole", "box", "box20"):
        for cr in ("any", "major", "any_blk", "major_blk"):
            for k in (1, 3):
                for sname, msk in strata.items():
                    gg = ev[msk]
                    if cr.startswith("major"):
                        gg = gg[gg[f"K_{sc}_{cr}"] > 0]
                    if len(gg) == 0:
                        continue
                    h = gg[f"prior_top{k}_{sc}_{cr}"].astype(bool)
                    ch = gg[f"chance_top{k}_{sc}_{cr}"]
                    recs.append(dict(prompt="pancreas_prior(oracle)", metric="-", score="-", scope=sc, crit=cr, k=k,
                                     stratum=sname, n=len(gg), hits=int(h.sum()), hit_rate=h.mean(),
                                     chance=ch.mean(), margin=h.mean() - ch.mean(),
                                     p_poisson_binom=poisson_binom_sf(int(h.sum()), ch.values)))
    s = pd.DataFrame(recs)
    scope_lbl = {"whole": "whole-volume", "box": "oracle box (pancreas∪tumor)", "box20": "oracle box +20 mm"}
    s["scope_label"] = s.scope.map(scope_lbl)
    s["footprint"] = np.where(s.crit.str.endswith("_blk"), "block", "centered")
    s.round(4).to_csv(out / "summary_table.csv", index=False)

    # markdown: main comparison (any-overlap, ensembles + prior)
    P = PRIMARY
    prim = s[(s.prompt == P["prompt"]) & (s.metric == P["metric"]) & (s.score == P["score"]) &
             (s.scope == P["scope"]) & (s.k == P["k"]) & (s.crit == P["crit"]) & (s.stratum == P["stratum"])].iloc[0]
    passed = (prim.margin >= GATE_MARGIN) and (prim.p_poisson_binom < GATE_ALPHA)

    def piv(df, k):
        d = df[df.k == k].copy()
        d["cell"] = d.apply(lambda r: f"{r.hit_rate:.2f} ({r.chance:.2f})", axis=1)
        d["variant"] = d.prompt + " " + d.metric + " " + d.score
        d = d.set_index(["scope_label", "variant", "stratum"])["cell"].astype(object).unstack("stratum")
        return d[[c for c in ["<20mm", ">=20mm", "All"] if c in d.columns]]

    main = s[(s.crit == "any") & (s.prompt.isin(["short_ens", "report_ens", "pancreas_prior(oracle)"]))]
    n_ev = ev.stratum.value_counts().to_dict()
    md = [
        "# Merlin frozen layer4 (MaskCLIP) spatial probe — pointing game",
        "",
        f"Scans: {len(per)} selected, {len(ev)} evaluable ({n_ev}); FOV after Merlin's 224×224×160 crop: {fov} "
        "(`none` = tumor fully cropped out, excluded).",
        "",
        "Cells: layer4 grid 10×7×7 (z', x', y') = 490 cells, stride 16×32×32 voxels (48 mm). Primary footprint is "
        "receptive-field-centred (cell j owns [s·j − s/2, s·j + s/2); measured RF centres at 16j / 32j, see "
        "`rf_alignment.txt`); the naive 32×32×16 block footprint (half a cell off) is the last section. "
        "Hit (any-overlap) = cell footprint holds ≥1 GT tumor voxel. Each entry: **hit rate (exact mean chance)**. "
        "`dot` = v·t̂ (additive decomposition of Merlin's global score), `cos` = per-cell cosine; `diff` = pos − neg "
        "ensemble. The box is an **oracle** (GT pancreas ∪ tumor bounding box, post hoc); "
        "`pancreas_prior(oracle)` picks the box cell(s) with the most GT pancreas∪tumor voxels.",
        "",
        f"**Gate ({P['stratum']}, {P['prompt']} {P['metric']} {P['score']}, Top-{P['k']}, oracle box, any-overlap):** "
        f"hit {prim.hits}/{prim.n} = {prim.hit_rate:.3f} vs exact chance {prim.chance:.3f} "
        f"(margin {prim.margin:+.3f}; one-sided Poisson-binomial p = {prim.p_poisson_binom:.3g}). "
        f"Pass needs margin ≥ {GATE_MARGIN} and p < {GATE_ALPHA} → **{'PASS' if passed else 'FAIL'}**.",
        "",
        "## Top-1 (any-overlap)",
        "",
        piv(main, 1).to_markdown(),
        "",
        "## Top-3 (any-overlap)",
        "",
        piv(main, 3).to_markdown(),
        "",
        "## Top-1, individual short prompts (any-overlap)",
        "",
        piv(s[(s.crit == "any") & s.prompt.str.startswith("short_p")], 1).to_markdown(),
        "",
        "## Top-1 / Top-3, majority-tumor hit (scans with a ≥50%-tumor cell only)",
        "",
        piv(s[(s.crit == "major") & (s.prompt.isin(["short_ens", "report_ens", "pancreas_prior(oracle)"]))], 1)
        .to_markdown(),
        "",
        piv(s[(s.crit == "major") & (s.prompt.isin(["short_ens", "report_ens", "pancreas_prior(oracle)"]))], 3)
        .to_markdown(),
        "",
        "## Sensitivity: naive block footprint [s·j, s·(j+1)), Top-1 / Top-3 (any-overlap)",
        "",
        piv(s[(s.crit == "any_blk") & (s.prompt.isin(["short_ens", "report_ens", "pancreas_prior(oracle)"]))], 1)
        .to_markdown(),
        "",
        piv(s[(s.crit == "any_blk") & (s.prompt.isin(["short_ens", "report_ens", "pancreas_prior(oracle)"]))], 3)
        .to_markdown(),
        "",
        "Full table with n, hits, margin and Poisson-binomial p for every variant: `summary_table.csv`.",
    ]
    (out / "summary_table.md").write_text("\n".join(md) + "\n")

    log("\n" + "=" * 100)
    log(f"FOV audit: {fov}; evaluable {len(ev)} ({n_ev})")
    for k in (1, 3):
        log(f"\nTop-{k}, any-overlap, hit rate (exact chance):\n" + piv(main, k).to_string())
    log("\n" + "=" * 100)
    log(f"GATE: Top-1 <20 mm, {P['prompt']} dot diff, oracle pancreas box: {prim.hits}/{prim.n} = "
        f"{prim.hit_rate:.3f} vs chance {prim.chance:.3f} (margin {prim.margin:+.3f}, Poisson-binomial "
        f"p = {prim.p_poisson_binom:.3g})  =>  {'PASS' if passed else 'FAIL'}")
    log("=" * 100)
    (out / "gate.json").write_text(json.dumps(dict(primary=P, hits=int(prim.hits), n=int(prim.n),
                                                   hit_rate=prim.hit_rate, chance=prim.chance, margin=prim.margin,
                                                   p=prim.p_poisson_binom, passed=bool(passed)), indent=2))


# ----------------------------------------------------------------------------------------------- overlays
def make_overlays(per, out, n_per_quadrant=(3, 2, 3, 2)):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from skimage import measure

    s = pd.read_csv(out / "summary_table.csv")
    cand = s[(s.metric == "dot") & (s.score == "diff") & (s.prompt.isin(["short_ens", "report_ens"])) &
             (s.scope == "box") & (s.crit == "any") & (s.k == 1) & (s.stratum == "All")]
    best = cand.sort_values("hit_rate", ascending=False).iloc[0].prompt
    log(f"overlays: best differential dot ensemble (Top-1, oracle box, All) = {best}")
    od = out / "overlays"
    od.mkdir(exist_ok=True)
    for f in od.glob("*.png"):
        f.unlink()
    ev = per[per.tumor_vox_after_crop > 0].copy()
    col = f"top1_{best}_dot_diff_box_any"
    rng = np.random.default_rng(0)
    quads = [("<20mm", True), ("<20mm", False), (">=20mm", True), (">=20mm", False)]
    picked = []
    for (st, hit), n in zip(quads, n_per_quadrant):
        g = ev[(ev.stratum == st) & (ev[col].astype(bool) == hit)]
        if len(g):
            picked += [(r, hit) for _, r in g.iloc[np.sort(rng.choice(len(g), min(n, len(g)), replace=False))].iterrows()]
    for r, hit in picked:
        c = np.load(out / "cache" / f"{r.scan_id}.npz")
        m = c[f"{best}|dot|diff"]  # (Z', X', Y')
        zc = int(c["zc"])
        E = EDGES["centered"]
        zcell = cell_of(E["z"], zc)
        heat = m[zcell]  # (X', Y') slice of the grid at the centroid -> nearest (block) upsample
        heat = np.repeat(np.repeat(heat, np.diff(E["x"]), 0), np.diff(E["y"]), 1)  # (224, 224)
        hu = c["ct"].astype(np.float32) * 2000 - 1000
        organ_box = c["organ_box"]
        cand_box = box_cells(np.zeros(ROI, bool) | _box_mask(organ_box))
        mf = m.ravel()
        top_w = np.unravel_index(int(np.argmax(mf)), GRID)
        top_b = np.unravel_index(int(np.argmax(np.where(cand_box.ravel(), mf, -np.inf))), GRID)
        fig, ax = plt.subplots(figsize=(7, 7))
        ax.imshow(np.clip(hu, -100, 240).T, cmap="gray", origin="lower", vmin=-100, vmax=240)
        ax.imshow(heat.T, cmap="magma", alpha=0.35, origin="lower")
        for msk, colr in ((c["tum"], "lime"), (c["pan"], "cyan")):
            for ctr in measure.find_contours(msk.astype(float), 0.5):
                ax.plot(ctr[:, 0], ctr[:, 1], color=colr, lw=1.2)
        for (z, x, y), colr, lbl in ((top_w, "white", "top-1 whole"), (top_b, "yellow", "top-1 box")):
            insl = z == zcell
            x0, x1, y0, y1 = E["x"][x], E["x"][x + 1], E["y"][y], E["y"][y + 1]
            ax.add_patch(Rectangle((x0 - 0.5, y0 - 0.5), x1 - x0, y1 - y0, fill=False, ec=colr,
                                   lw=2, ls="-" if insl else "--",
                                   label=f"{lbl} (z-cell {z}{'' if insl else ', not this slice'})"))
        ax.invert_xaxis()  # RAS: larger x = patient right -> image left (radiological)
        ax.set_xticks([]), ax.set_yticks([])
        ax.legend(loc="lower left", fontsize=7, framealpha=0.6)
        ax.set_title(f"{r.scan_id}  {r.diam3d_mm:.0f} mm ({r.stratum})  Top-1 box: {'HIT' if hit else 'MISS'}\n"
                     f"{best} dot diff, z={zc} (z-cell {zcell}), green=GT tumor, cyan=pancreas", fontsize=9)
        fig.tight_layout()
        tag = ("small" if r.stratum == "<20mm" else "large") + ("_hit" if hit else "_miss")
        fig.savefig(od / f"{tag}_{r.scan_id}.png", dpi=110)
        plt.close(fig)
    log(f"overlays: {len(picked)} PNGs in {od}")


def _box_mask(b):
    m = np.zeros(ROI, bool)
    m[b[0][0]:b[1][0] + 1, b[0][1]:b[1][1] + 1, b[0][2]:b[1][2] + 1] = True
    return m


if __name__ == "__main__":
    main()
