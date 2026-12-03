import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = "results"
VOXEL = 50.0
XY_RANGE = 300.0
Z_RANGE = 200.0
THETA_CAP = 100.0
MIN_COUNT = 5
EXPOSURES_MIN = (15, 30, 60)

INSERTS = {"Pb": (-100, 100), "Fe": (100, 100), "water": (-100, -100), "air": (100, -100)}
HALF = 50.0
BLOCK_XY, BLOCK_Z = 200.0, 100.0

def central_rms(v, frac=0.98):
    """RMS of the central fraction of a distribution. Used instead of a Gaussian
    fit because a rectangular bar's position error is uniform (a box one pitch
    wide, RMS = pitch/sqrt(12)), not Gaussian."""
    v = v[np.isfinite(v)]
    lo, hi = np.quantile(v, [(1 - frac) / 2, 1 - (1 - frac) / 2])
    return v[(v >= lo) & (v <= hi)].std()

def voxel_image(reco):
    edges_xy = np.arange(-XY_RANGE, XY_RANGE + VOXEL, VOXEL)
    edges_z = np.arange(-Z_RANGE, Z_RANGE + VOXEL, VOXEL)
    pts = reco[["PocaX_mm", "PocaY_mm", "PocaZ_mm"]].to_numpy()
    w = reco["W"].to_numpy() if "W" in reco else np.minimum(reco["Theta_mrad"].to_numpy(), THETA_CAP) ** 2
    cnt, _ = np.histogramdd(pts, bins=(edges_xy, edges_xy, edges_z))
    tot, _ = np.histogramdd(pts, bins=(edges_xy, edges_xy, edges_z), weights=w)
    img = np.where(cnt >= MIN_COUNT, tot / np.maximum(cnt, 1), np.nan)
    centres = (0.5 * (edges_xy[1:] + edges_xy[:-1]), 0.5 * (edges_z[1:] + edges_z[:-1]))
    return img, cnt, centres

def roi_masks(cxy, cz):
    X, Y, Z = np.meshgrid(cxy, cxy, cz, indexing="ij")
    masks = {}
    column = np.zeros_like(X, bool)
    for name, (x0, y0) in INSERTS.items():
        in_col = (np.abs(X - x0) < HALF) & (np.abs(Y - y0) < HALF)
        masks[name] = in_col & (np.abs(Z) < HALF)
        column |= in_col
    masks["concrete"] = (np.abs(X) < BLOCK_XY) & (np.abs(Y) < BLOCK_XY) & (np.abs(Z) < BLOCK_Z) & ~column
    return masks

def metrics(img, masks):
    bg = img[masks["concrete"]]
    bg_mean, bg_std = np.nanmean(bg), np.nanstd(bg)
    out = {"concrete": (bg_mean, 1.0, 0.0)}
    for name in INSERTS:
        v = np.nanmean(img[masks[name]])
        out[name] = (v, v / bg_mean, (v - bg_mean) / bg_std)
    return out

def vertical_containment(img, cxy, cz, bg):
    """Share of the lead column's excess signal (above the concrete level) lying
    within the lead's true height |z| < 50 mm: 1 = no vertical smearing. Uses
    only the voxel image, so PoCA and MLEM are scored identically."""
    x0, y0 = INSERTS["Pb"]
    col = img[np.ix_(np.abs(cxy - x0) < HALF, np.abs(cxy - y0) < HALF, np.arange(len(cz)))]
    excess = np.nan_to_num(np.clip(np.nanmean(col, axis=(0, 1)) - bg, 0, None))
    total = excess.sum()
    return excess[np.abs(cz) < HALF].sum() / total if total > 0 else np.nan

def z_profile(reco, bin_mm=10.0):
    """Mean theta^2 of PoCA points inside the lead footprint, in fine z bins:
    shows how far PoCA smears a 100 mm object vertically."""
    x0, y0 = INSERTS["Pb"]
    sel = (np.abs(reco["PocaX_mm"] - x0) < HALF) & (np.abs(reco["PocaY_mm"] - y0) < HALF)
    zc = reco.loc[sel, "PocaZ_mm"].to_numpy()
    w = (reco.loc[sel, "W"] if "W" in reco else np.minimum(reco.loc[sel, "Theta_mrad"], THETA_CAP) ** 2).to_numpy()
    edges = np.arange(-Z_RANGE, Z_RANGE + bin_mm, bin_mm)
    cnt, _ = np.histogram(zc, bins=edges)
    tot, _ = np.histogram(zc, bins=edges, weights=w)
    centres = 0.5 * (edges[1:] + edges[:-1])
    prof = np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan)
    signal = tot / max(tot.sum(), 1)
    base = np.nanmedian(np.where(np.abs(centres) > 150, signal, np.nan))
    peak = np.nanmax(signal)
    above = centres[signal - base >= 0.5 * (peak - base)]
    fwhm = above.max() - above.min() + bin_mm if len(above) else np.nan
    return fwhm, centres, signal, base

if __name__ == "__main__":
    part, calib_run, image_run = sys.argv[1], sys.argv[2], sys.argv[3]
    label = sys.argv[4] if len(sys.argv) > 4 else f"Part {part}"
    tag = f"part{part}"
    os.makedirs(OUT, exist_ok=True)
    lines = [f"PART {part}: {label}", ""]

    cal = pd.read_csv(f"{calib_run}_reco.csv")
    res = np.concatenate([cal[f"ResL{l}_mm"].to_numpy() for l in range(8)])
    sig_x = central_rms(res)
    geo = pd.read_csv(f"{calib_run}_geometry.csv")
    pitch = geo["Pitch_mm"].iloc[0]
    shape = geo["Shape"].iloc[0] if "Shape" in geo else "rect"
    th_res = central_rms(np.concatenate([cal["ThetaX_mrad"].to_numpy(), cal["ThetaY_mrad"].to_numpy()]))
    lever = 300.0
    lines += ["CALIBRATION (no target)",
              f"  position resolution (RMS) {sig_x:6.2f} mm   (single-bar limit pitch/sqrt(12) = {pitch / np.sqrt(12):.2f} mm"
              + (", beaten by light sharing)" if shape == "tri" else ")"),
              f"  mean cluster size        {cal['MeanClusterSize'].mean():6.2f} bars",
              f"  angular resolution (RMS) {th_res:6.2f} mrad per projection "
              f"(position-only estimate 2 sigma_x / D = {2 * sig_x / lever * 1e3:.1f} mrad; the rest is scattering in the tracker and air)",
              f"  muons reconstructed      {len(cal)}"]
    calib_rows = [{"Part": part, "Quantity": "position_rms_mm", "Value": sig_x},
                  {"Part": part, "Quantity": "angle_rms_mrad", "Value": th_res},
                  {"Part": part, "Quantity": "mean_cluster_size", "Value": cal["MeanClusterSize"].mean()},
                  {"Part": part, "Quantity": "reco_fraction_image_run", "Value": np.nan}]
    th_all = lambda d: np.concatenate([d["ThetaX_mrad"].to_numpy(), d["ThetaY_mrad"].to_numpy()])
    for lo, hi in ((0, 1), (1, 3), (3, 1e9)):
        d = cal[(cal["P_GeV"] >= lo) & (cal["P_GeV"] < hi)]
        calib_rows.append({"Part": part, "Quantity": f"angle_rms_p{lo:g}-{hi if hi < 1e9 else 'inf'}_mrad",
                           "Value": central_rms(th_all(d))})
        lines.append(f"    true p {lo:g}-{hi if hi < 1e9 else 'inf'} GeV/c ({100 * len(d) / len(cal):4.1f} % of muons): "
                     f"RMS {central_rms(th_all(d)):6.2f} mrad   (diagnostic using Monte Carlo truth)")

    reco = pd.read_csv(f"{image_run}_reco.csv")
    theta2 = np.minimum(reco["Theta_mrad"].to_numpy(), THETA_CAP) ** 2
    reco["W"] = theta2
    info = pd.read_csv(f"{image_run}_info.csv").iloc[0]
    live = info["LiveTime_s"]
    n_gen = info["NEvents"]
    lines += ["", "IMAGING (1 hour exposure)",
              f"  muons generated {n_gen}, reconstructed {len(reco)}, exposure {live / 60:.1f} min"]

    calib_rows[3]["Value"] = len(reco) / n_gen
    pd.DataFrame(calib_rows).to_csv(os.path.join(OUT, f"{tag}_calibration.csv"), index=False)

    rows = []
    for minutes in EXPOSURES_MIN:
        n_keep = int(n_gen * min(1.0, minutes * 60 / live))
        sub = reco[reco["EventID"] < n_keep]
        img, cnt, (cxy, cz) = voxel_image(sub)
        mk = roi_masks(cxy, cz)
        m = metrics(img, mk)
        fw, zc_prof, prof, base = z_profile(sub)
        for name, (mean, con, cnr) in m.items():
            rows.append({"Part": part, "Exposure_min": minutes, "Region": name, "MeanTheta2_mrad2": mean,
                         "Contrast": con, "CNR": cnr})
        rows.append({"Part": part, "Exposure_min": minutes, "Region": "Pb_zFWHM_mm", "MeanTheta2_mrad2": fw,
                     "Contrast": np.nan, "CNR": np.nan})
        rows.append({"Part": part, "Exposure_min": minutes, "Region": "Pb_vertical_containment",
                     "MeanTheta2_mrad2": vertical_containment(img, cxy, cz, m["concrete"][0]),
                     "Contrast": np.nan, "CNR": np.nan})
        if minutes == max(EXPOSURES_MIN):
            full_img, full_cnt, full_prof, full_base, full_fw, full_m = img, cnt, prof, base, fw, m
            full_zc = zc_prof
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(OUT, f"{tag}_metrics.csv"), index=False)

    lines.append(f"\n  {'region':10s}" + "".join(f"{f'{t} min':>22s}" for t in EXPOSURES_MIN))
    lines.append(f"  {'':10s}" + "".join(f"{'contrast':>12s}{'CNR':>10s}" for _ in EXPOSURES_MIN))
    for name in ["Pb", "Fe", "water", "air"]:
        s = table[table.Region == name].sort_values("Exposure_min")
        lines.append(f"  {name:10s}" + "".join(f"{r.Contrast:12.2f}{r.CNR:10.2f}" for r in s.itertuples()))
    fw = table[table.Region == "Pb_zFWHM_mm"].sort_values("Exposure_min")
    lines.append(f"  {'Pb z FWHM':10s}" + "".join(f"{r.MeanTheta2_mrad2:16.0f} mm      " for r in fw.itertuples())
                 + "  (true height 100 mm)")
    vc = table[table.Region == "Pb_vertical_containment"].sort_values("Exposure_min")
    lines.append(f"  {'Pb vert.':10s}" + "".join(f"{r.MeanTheta2_mrad2:16.2f}      " for r in vc.itertuples())
                 + "  (fraction of lead signal inside its true height)")
    lines.append(f"  concrete mean theta^2 = {full_m['concrete'][0]:.0f} mrad^2 (1 h)")
    print("\n".join(lines))
    with open(os.path.join(OUT, f"{tag}_summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    ax[0].hist(res[np.isfinite(res)], bins=120, range=(-15, 15), histtype="step", lw=1.5)
    ax[0].set_xlabel("reconstructed - true position [mm]"); ax[0].set_ylabel("layer hits")
    ax[0].set_title(f"Position resolution σ = {sig_x:.2f} mm")
    th = np.concatenate([cal["ThetaX_mrad"], cal["ThetaY_mrad"]])
    ax[1].hist(th, bins=120, range=(-100, 100), histtype="step", lw=1.5)
    ax[1].set_yscale("log"); ax[1].set_xlabel("projected scattering angle, no target [mrad]")
    ax[1].set_title(f"Angular resolution σ = {th_res:.1f} mrad")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{tag}_calibration.png"), dpi=130)

    vmax = np.nanpercentile(full_img, 99)
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    zsel = np.abs(cz) < HALF
    sl = np.nanmean(full_img[:, :, zsel], axis=2)
    im = ax[0].imshow(sl.T, origin="lower", extent=[-XY_RANGE, XY_RANGE, -XY_RANGE, XY_RANGE], cmap="magma", vmin=0, vmax=vmax)
    ax[0].set_title("x-y view, |z| < 50 mm"); ax[0].set_xlabel("x [mm]"); ax[0].set_ylabel("y [mm]")
    for name, (x0, y0) in INSERTS.items():
        ax[0].add_patch(plt.Rectangle((x0 - HALF, y0 - HALF), 2 * HALF, 2 * HALF, fill=False, ec="cyan", ls="--"))
        ax[0].text(x0, y0 + HALF + 12, name, color="cyan", ha="center", fontsize=9)
    ax[0].add_patch(plt.Rectangle((-BLOCK_XY, -BLOCK_XY), 2 * BLOCK_XY, 2 * BLOCK_XY, fill=False, ec="w", lw=0.8))
    fig.colorbar(im, ax=ax[0], label="mean θ² [mrad²]")
    for k, (y0, label) in enumerate([(100, "Pb (left) and Fe (right)"), (-100, "water (left) and air (right)")]):
        ysel = np.abs(cxy - y0) < HALF
        xz = np.nanmean(full_img[:, ysel, :], axis=1)
        im = ax[k + 1].imshow(xz.T, origin="lower", extent=[-XY_RANGE, XY_RANGE, -Z_RANGE, Z_RANGE], cmap="magma",
                              vmin=0, vmax=vmax, aspect="auto")
        ax[k + 1].set_title(f"x-z view at y = {y0:+d} mm: {label}")
        ax[k + 1].set_xlabel("x [mm]"); ax[k + 1].set_ylabel("z [mm]")
        for x0 in (-100, 100):
            ax[k + 1].add_patch(plt.Rectangle((x0 - HALF, -HALF), 2 * HALF, 2 * HALF, fill=False, ec="cyan", ls="--"))
        ax[k + 1].add_patch(plt.Rectangle((-BLOCK_XY, -BLOCK_Z), 2 * BLOCK_XY, 2 * BLOCK_Z, fill=False, ec="w", lw=0.8))
        fig.colorbar(im, ax=ax[k + 1], label="mean θ² [mrad²]")
    fig.suptitle(f"Part {part}: {label}, PoCA - 1 hour")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{tag}_images.png"), dpi=130)
    np.save(os.path.join(OUT, f"{tag}_image.npy"), full_img)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.step(full_zc, full_prof, where="mid", label="share of scattering signal in the lead footprint")
    ax.axhline(full_base, color="0.5", ls=":", label="level far from the block")
    ax.axvspan(-HALF, HALF, color="orange", alpha=0.15, label="true lead height")
    ax.set_xlabel("z of PoCA point [mm]"); ax.set_ylabel("fraction of Σθ² per 10 mm")
    ax.set_title(f"Vertical profile: FWHM {full_fw:.0f} mm (true 100 mm)")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{tag}_lead_zprofile.png"), dpi=130)
    print(f"\nWrote {OUT}/{tag}_summary.txt, {tag}_metrics.csv, {tag}_calibration.csv and 3 plots")
