import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import mlem

OUT = "results"
PREFIX = sys.argv[sys.argv.index("--prefix") + 1] if "--prefix" in sys.argv else "cask"
LOADINGS = ["full", "column", "one", "half"]
PIX = 50.0
HALFW = 2000.0
THETA_CAP = 300.0
MIN_COUNT = 1
SIDE, PITCH = 210.0, 220.0
SLOT = (-110.0, 110.0)
CAVITY_HALF = 1805.0
CASK_Z = 2245.0
ROW_COUNTS = [2, 4, 6, 6, 4, 2]

CENTRES = -HALFW + PIX * (np.arange(int(2 * HALFW / PIX)) + 0.5)
XX, YY = np.meshgrid(CENTRES, CENTRES, indexing="ij")

def assemblies():
    pos = []
    for r, n in enumerate(ROW_COUNTS):
        y = (2.5 - r) * PITCH
        pos += [((k - 0.5 * (n - 1)) * PITCH, y) for k in range(n)]
    return pos

def box(x0, x1, y0, y1):
    return (XX > x0) & (XX < x1) & (YY > y0) & (YY < y1)

def square(x, y, half=SIDE / 2):
    return box(x - half, x + half, y - half, y + half)

def regions(loading):
    sx, sy = SLOT
    neigh = [(sx + dx * PITCH, sy + dy * PITCH) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if (dx, dy) != (0, 0)]
    if loading == "column":
        missing = np.zeros_like(XX, bool)
        for x, y in assemblies():
            if abs(x - sx) < 1:
                missing |= square(x, y)
        neigh = [p for p in neigh if abs(p[0] - sx) > 1]
    elif loading == "half":
        missing = box(sx, sx + SIDE / 2, sy - SIDE / 2, sy + SIDE / 2)
    else:
        missing = square(sx, sy)
    ref = np.zeros_like(XX, bool)
    for x, y in neigh:
        ref |= square(x, y)
    kept_half = box(sx - SIDE / 2, sx, sy - SIDE / 2, sy + SIDE / 2)
    return missing, ref, kept_half

def paper_metrics(img, loading):
    missing, ref, kept = regions(loading)
    r, m = img[ref], img[missing]
    r, m = r[np.isfinite(r)], m[np.isfinite(m)]
    snr = r.mean() / r.std()
    cnr = (r.mean() - m.mean()) / max(r.std(), m.std())
    z = (r.mean() - m.mean()) / np.sqrt(r.var() / len(r) + m.var() / len(m))
    out = {"SNR": snr, "CNR": cnr, "DP": snr * cnr, "Contrast": m.mean() / r.mean(), "Z": z}
    if loading == "half":
        k = img[kept]; k = k[np.isfinite(k)]
        out["CNR_half"] = (k.mean() - m.mean()) / max(k.std(), m.std())
        out["Z_half"] = (k.mean() - m.mean()) / np.sqrt(k.var() / len(k) + m.var() / len(m))
    return out

def poca_map(reco):
    z, x, y = reco["PocaZ_mm"].to_numpy(), reco["PocaX_mm"].to_numpy(), reco["PocaY_mm"].to_numpy()
    sel = (np.abs(z) <= CASK_Z) & (np.abs(x) < HALFW) & (np.abs(y) < HALFW)
    val = (np.minimum(reco["Theta_mrad"].to_numpy(), THETA_CAP) ** 2)[sel]
    edges = np.arange(-HALFW, HALFW + PIX, PIX)
    cnt, _, _ = np.histogram2d(x[sel], y[sel], bins=(edges, edges))
    tot, _, _ = np.histogram2d(x[sel], y[sel], bins=(edges, edges), weights=val)
    return np.where(cnt >= MIN_COUNT, tot / np.maximum(cnt, 1), np.nan)

def mlem_map(run, calib):
    mlem.configure("cask")
    r = pd.read_csv(f"{run}_reco.csv")
    E = mlem.error_covariance(pd.read_csv(f"{calib}_reco.csv"))
    mu, vox, L, T, (nxy, nz) = mlem.path_pairs(r, "gmte")
    lam, _ = mlem.mlem(mu, vox, L, T, mlem.measurements(r), E, len(r), nxy * nxy * nz)
    hit = np.bincount(vox, minlength=nxy * nxy * nz)
    vol = np.where(hit >= mlem.MIN_COVERAGE * np.median(hit[hit > 0]), lam * 1e6, np.nan).reshape(nxy, nxy, nz)
    zc = -mlem.Z_RANGE + mlem.VOXEL_Z * (np.arange(nz) + 0.5)
    inner = np.abs(zc) + 0.5 * mlem.VOXEL_Z <= CAVITY_HALF
    return np.nanmean(vol[:, :, inner], axis=2), len(r)

PARTS = [
    ("p1", "Part 1: rect, PoCA", "rect", "poca"),
    ("p2", "Part 2: tri, PoCA", "tri", "poca"),
    ("p3a", "3a: GMTE-MLEM", "tri", "mlem"),
]

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    INFO = pd.read_csv(f"{PREFIX}_rect_full_info.csv").iloc[0]
    N_GEN = int(INFO["NEvents"])
    SOURCE = (f"{N_GEN:.0e} muons generated, gun at {INFO['GunP_GeV']:g} GeV/c, vertical" if INFO["Source"] == "gun"
              else f"{N_GEN:.0e} muons generated ({N_GEN / 2064:.0f} s of exposure on 16 m2)")
    rows, maps = [], {}
    lead_px = np.zeros_like(XX, bool)
    for x, y in assemblies():
        lead_px |= square(x, y, SIDE / 2 - 5)
    rr = np.hypot(XX, YY)
    shield_px = (rr > 1000) & (rr < 1600)
    for tag, label, det, method in PARTS:
        for loading in LOADINGS:
            run = f"{PREFIX}_{det}_{loading}"
            reco = pd.read_csv(f"{run}_reco.csv")
            if "--metrics-only" in sys.argv:
                img, used = np.load(os.path.join(OUT, f"{PREFIX}_{tag}_{loading}.npy")), np.nan
            elif method == "poca":
                img, used = poca_map(reco), len(reco)
            else:
                img, used = mlem_map(run, f"calib_{PREFIX}_tri")
            maps[(tag, loading)] = img
            np.save(os.path.join(OUT, f"{PREFIX}_{tag}_{loading}.npy"), img)
            m = paper_metrics(img, loading)
            row = {"Part": tag, "Label": label, "Loading": loading, "MuonsUsed": used, **m}
            if loading == "full":
                row["LeadLevel"] = np.nanmean(img[lead_px])
                row["ShieldLevel"] = np.nanmean(img[shield_px])
            rows.append(row)
            print(f"{label:34s} {loading:7s} muons {used:6.0f}  SNR {m['SNR']:6.2f}  CNR {m['CNR']:6.2f}  "
                  f"DP {m['DP']:7.2f}  contrast {m['Contrast']:5.2f}"
                  + (f"  CNR_half {m['CNR_half']:5.2f}" if 'CNR_half' in m else ""))
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(OUT, f"{PREFIX}_metrics.csv"), index=False)

    lines = [f"VSC-24 cask, solid-lead assemblies, {SOURCE} per run", ""]
    for loading in LOADINGS:
        lines.append(f"{loading}: " + {"full": "control - the slot is filled, CNR near 0 = no false alarm",
                                        "column": "column x = -11 cm missing", "one": "assembly at (-11, +11) cm missing",
                                        "half": "+x half of that assembly missing (CNR_half: kept vs missing half)"}[loading])
        sub = table[table.Loading == loading]
        for r in sub.itertuples():
            need = N_GEN / r.CNR ** 2 if r.CNR > 0.05 else np.inf
            extra = f"   CNR_half {r.CNR_half:5.2f}  Z_half {r.Z_half:5.1f}" if loading == "half" else ""
            lines.append(f"  {r.Label:34s} SNR {r.SNR:5.2f}  CNR {r.CNR:5.2f}  DP {r.DP:6.2f}  contrast {r.Contrast:5.2f}  "
                         f"Z {r.Z:5.1f}  muons for CNR 1: {need:8.1e}{extra}")
        lines.append("")
    full = table[table.Loading == "full"]
    lines.append("Absolute levels in the full cask (MLEM: lambda in mrad^2/cm at 3 GeV/c; physics: Pb 36.6, concrete 1.78)")
    for r in full.itertuples():
        lines.append(f"  {r.Label:34s} lead {r.LeadLevel:9.2f}   concrete shield {r.ShieldLevel:9.2f}   ratio {r.LeadLevel / r.ShieldLevel:6.2f}")
    print("\n" + "\n".join(lines))
    with open(os.path.join(OUT, f"{PREFIX}_summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    fig, ax = plt.subplots(len(PARTS), 4, figsize=(15, 3.6 * len(PARTS)))
    disk = rr < 1675
    for i, (tag, label, *_rest) in enumerate(PARTS):
        allv = np.concatenate([maps[(tag, l)][disk] for l in LOADINGS])
        lo, hi = np.nanpercentile(allv, [2, 98])
        for j, loading in enumerate(LOADINGS):
            a = ax[i, j]
            im = a.imshow(maps[(tag, loading)].T, origin="lower", extent=[-HALFW, HALFW, -HALFW, HALFW],
                          cmap="viridis", vmin=lo, vmax=hi)
            a.set_xlim(-1800, 1800); a.set_ylim(-1800, 1800)
            a.add_patch(plt.Rectangle((SLOT[0] - SIDE / 2, SLOT[1] - SIDE / 2), SIDE, SIDE, fill=False, ec="w", ls=":", lw=0.8))
            a.set_xticks([]); a.set_yticks([])
            if i == 0:
                a.set_title({"full": "Fully loaded", "column": "One column missing", "one": "One assembly missing",
                             "half": "Half assembly missing"}[loading], fontsize=11)
            if j == 0:
                a.set_ylabel(label, fontsize=10)
        fig.colorbar(im, ax=ax[i, :].tolist(), shrink=0.85, label="mean θ² [mrad²]" if "PoCA" in label else "λ [mrad²/cm]")
    fig.suptitle(f"VSC-24 cask, solid-lead assemblies: {SOURCE}, 5 cm pixels; dotted: the test slot", y=0.995)
    fig.savefig(os.path.join(OUT, f"{PREFIX}_images.png"), dpi=95, bbox_inches="tight")

    fig, ax = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    rowsel = (CENTRES > SLOT[1] - SIDE / 2) & (CENTRES < SLOT[1] + SIDE / 2)
    for k, loading in enumerate(["one", "half"]):
        for tag, label, *_rest in PARTS:
            img = maps[(tag, loading)]
            prof = np.nanmean(img[:, rowsel], axis=1)
            _, ref, _ = regions(loading)
            ax[k].plot(CENTRES, prof / np.nanmean(img[ref]), label=label, lw=2.2 if tag == "p3a" else 1.2)
        ax[k].axvspan(SLOT[0] - SIDE / 2 if loading == "one" else SLOT[0], SLOT[0] + SIDE / 2, color="red", alpha=0.12)
        ax[k].set_title(f"{'One assembly' if loading == 'one' else 'Half an assembly'} missing: profile along x through the slot's row "
                        "(normalised to the neighbouring assemblies)")
        ax[k].set_xlim(-1800, 1800); ax[k].set_ylabel("signal / neighbours")
        ax[k].axhline(1, color="0.5", lw=0.8)
    ax[1].set_xlabel("x [mm]"); ax[0].legend(fontsize=8, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{PREFIX}_profiles.png"), dpi=110)
    print(f"\nWrote {OUT}/{PREFIX}_metrics.csv, _summary.txt, _images.png, _profiles.png")
