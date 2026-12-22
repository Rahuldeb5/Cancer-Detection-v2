import sys, numpy as np, torch
sys.path.insert(0, "/home/rahuldeb5/Cancer-Detection-v2/outputs/merlin_maskclip_probe")
import probe_merlin_maskclip as P
torch.backends.cudnn.allow_tf32 = False
dev = torch.device("cuda")
model = P.load_merlin(dev); del model.encode_text; torch.cuda.empty_cache()
i3 = model.encode_image.i3_resnet
for bid in sys.argv[1:]:
    ct, masks, aff = P.safe_load(bid)
    img, *_ = P.preprocess(ct, masks, aff)
    x = img[None].to(dev)
    f = P.layer4_features(i3, x)
    # input axis (X,Y,Z) index in x[:, :, X, Y, Z]; feature axis in (Z',X',Y')
    for name, in_ax, f_ax, L, w in (("z", 2, 0, 160, 2), ("x", 0, 1, 224, 4), ("y", 1, 2, 224, 4)):
        R = []
        for p in range(0, L, w):
            xp = x.clone(); sl = [slice(None)] * 5; sl[2 + in_ax] = slice(p, p + w)
            xp[tuple(sl)] = 1.0 - xp[tuple(sl)]
            d = (P.layer4_features(i3, xp) - f)[0].abs().sum(0)
            R.append(d.sum(dim=tuple(a for a in range(3) if a != f_ax)).cpu().numpy())
        R = np.array(R)  # (positions, cells)
        pos = np.arange(0, L, w) + (w - 1) / 2
        com = (R * pos[:, None]).sum(0) / R.sum(0)
        peak = pos[R.argmax(0)]
        owner = R.argmax(1)  # which cell responds most to each input position
        bounds = [float(pos[np.argmax(owner == j)] - (w-1)/2) if (owner == j).any() else None for j in range(R.shape[1])]
        print(bid, name, "COM", np.round(com, 1).tolist())
        print(bid, name, "peak", peak.tolist())
        print(bid, name, "first input voxel owned by cell j", bounds)
