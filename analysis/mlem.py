import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analyse import (BLOCK_XY, BLOCK_Z, EXPOSURES_MIN, HALF, INSERTS, OUT, VOXEL, XY_RANGE, Z_RANGE,
                     metrics, roi_masks, vertical_containment)

P0_GEV = 3.0
Z_TOP, Z_BOT = Z_RANGE, -Z_RANGE
DEPTH = Z_TOP - Z_BOT
STEP = 2.0
VOXEL_Z = VOXEL
BATCH = int(os.environ.get("MUO_BATCH", 5000))
PAIR_BATCH = int(os.environ.get("MUO_PAIR_BATCH", 2_000_000))
_GMTE_CACHE = {}
ENVELOPE = (-BLOCK_Z, BLOCK_Z)
AIR_WEIGHT = 11.55 / 30390.
ITERATIONS = 200
LAMBDA0 = 2.0e-6
MIN_COVERAGE = 0.2

def configure(scene):
    """Grid and envelope per scene. block: 5 cm cubic voxels over the concrete
    block (Parts 1-3). cask: 5 cm voxels across (as in arXiv:2505.04821) and
    50 cm along the axis, because the VSC-24 assemblies do not change along
    their 361 cm length; the GMTE envelope is the cask's full height."""
    global XY_RANGE, Z_RANGE, VOXEL, VOXEL_Z, STEP, Z_TOP, Z_BOT, DEPTH, ENVELOPE
    if scene == "cask":
        XY_RANGE, Z_RANGE, VOXEL, VOXEL_Z, STEP = 2000.0, 2250.0, 50.0, 500.0, 10.0
        ENVELOPE = (-2245.0, 2245.0)
    else:
        import analyse
        XY_RANGE, Z_RANGE, VOXEL, VOXEL_Z, STEP = analyse.XY_RANGE, analyse.Z_RANGE, analyse.VOXEL, analyse.VOXEL, 2.0
        ENVELOPE = (-analyse.BLOCK_Z, analyse.BLOCK_Z)
    Z_TOP, Z_BOT = Z_RANGE, -Z_RANGE
    DEPTH = Z_TOP - Z_BOT

def gmte_coefficients(depths):
    """Linear maps y(d) = M y_A + N y_B for the most likely path at each depth."""
    fine = np.arange(0.0, DEPTH + 0.25, 0.25)
    z = Z_TOP - fine
    w = np.where((z >= ENVELOPE[0]) & (z <= ENVELOPE[1]), 1.0, AIR_WEIGHT)
    c0 = np.concatenate([[0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(fine))])
    c1 = np.concatenate([[0], np.cumsum(0.5 * (w[1:] * fine[1:] + w[:-1] * fine[:-1]) * np.diff(fine))])
    c2 = np.concatenate([[0], np.cumsum(0.5 * (w[1:] * fine[1:] ** 2 + w[:-1] * fine[:-1] ** 2) * np.diff(fine))])
    I = lambda c, a, b: np.interp(b, fine, c) - np.interp(a, fine, c)

    def moments(a, b):
        i0, i1, i2 = I(c0, a, b), I(c1, a, b), I(c2, a, b)
        s_tt = i0
        s_ty = b * i0 - i1
        s_yy = b * b * i0 - 2 * b * i1 + i2
        return np.array([[s_yy, s_ty], [s_ty, s_tt]])

    M = np.zeros((len(depths), 2, 2)); N = np.zeros((len(depths), 2, 2))
    for k, d in enumerate(depths):
        if d <= 0:
            M[k] = np.eye(2); continue
        if d >= DEPTH:
            N[k] = np.eye(2); continue
        Sj, SB = moments(0.0, d), moments(d, DEPTH)
        RA = np.array([[1.0, d], [0.0, 1.0]]); RB = np.array([[1.0, DEPTH - d], [0.0, 1.0]])
        Sj_inv, SB_inv = np.linalg.inv(Sj), np.linalg.inv(SB)
        H = Sj_inv + RB.T @ SB_inv @ RB
        M[k] = np.linalg.solve(H, Sj_inv @ RA)
        N[k] = np.linalg.solve(H, RB.T @ SB_inv)
    return M, N

def entry_exit_states(r):
    """Position (mm) and slope d(x)/d(depth) at the top (A) and bottom (B) of the volume."""
    out = {}
    for c in ("X", "Y"):
        s1, s2 = r[f"S{c.lower()}1"].to_numpy(), r[f"S{c.lower()}2"].to_numpy()
        out[c] = (r[f"{c}1_mm"].to_numpy() + s1 * Z_TOP, -s1,
                  r[f"{c}2_mm"].to_numpy() + s2 * Z_BOT, -s2)
    return out

def paths(r, model):
    depths = np.arange(0.0, DEPTH + STEP / 2, STEP)
    st = entry_exit_states(r)
    if model == "gmte":
        key = (Z_TOP, Z_BOT, STEP, ENVELOPE, AIR_WEIGHT)
        if key not in _GMTE_CACHE:
            _GMTE_CACHE[key] = gmte_coefficients(depths)
        M, N = _GMTE_CACHE[key]
        coord = {c: (st[c][0][:, None] * M[None, :, 0, 0] + st[c][1][:, None] * M[None, :, 0, 1]
                     + st[c][2][:, None] * N[None, :, 0, 0] + st[c][3][:, None] * N[None, :, 0, 1])
                 for c in ("X", "Y")}
    else:
        d_p = np.clip(Z_TOP - r["PocaZ_mm"].to_numpy(), 0, DEPTH)[:, None]
        coord = {}
        for c in ("X", "Y"):
            xa, sa, xb, sb = st[c]
            inc = xa[:, None] + sa[:, None] * depths[None, :]
            outg = xb[:, None] + sb[:, None] * (depths[None, :] - DEPTH)
            coord[c] = np.where(depths[None, :] <= d_p, inc, outg)
    return depths, coord["X"], coord["Y"]

def voxel_pairs(depths, X, Y):
    """(muon, voxel, L, T) for every voxel a path crosses; lengths in cm."""
    xm, ym = 0.5 * (X[:, 1:] + X[:, :-1]), 0.5 * (Y[:, 1:] + Y[:, :-1])
    zm = Z_TOP - 0.5 * (depths[1:] + depths[:-1])[None, :].repeat(len(X), 0)
    seg = np.sqrt(np.diff(X, axis=1) ** 2 + np.diff(Y, axis=1) ** 2 + STEP ** 2)
    after = seg[:, ::-1].cumsum(axis=1)[:, ::-1] - seg
    nxy, nz = int(round(2 * XY_RANGE / VOXEL)), int(round(2 * Z_RANGE / VOXEL_Z))
    ix = np.floor((xm + XY_RANGE) / VOXEL).astype(int)
    iy = np.floor((ym + XY_RANGE) / VOXEL).astype(int)
    iz = np.floor((zm + Z_RANGE) / VOXEL_Z).astype(int)
    ok = (ix >= 0) & (ix < nxy) & (iy >= 0) & (iy < nxy) & (iz >= 0) & (iz < nz)
    mu = np.broadcast_to(np.arange(len(X))[:, None], X[:, 1:].shape)
    sidx = np.broadcast_to(np.arange(seg.shape[1])[None, :], seg.shape)
    vox = (ix * nxy + iy) * nz + iz
    df = pd.DataFrame({"mu": mu[ok], "vox": vox[ok], "L": seg[ok], "s": sidx[ok], "after": after[ok]})
    g = df.groupby(["mu", "vox"], sort=False)
    out = g.agg(L=("L", "sum"), s=("s", "max")).reset_index()
    last = df.loc[g["s"].idxmax(), ["mu", "vox", "after"]]
    out = out.merge(last, on=["mu", "vox"])
    return out["mu"].to_numpy(), out["vox"].to_numpy(), out["L"].to_numpy() / 10, out["after"].to_numpy() / 10, (nxy, nz)

def path_pairs(r, model, batch=None):
    """paths() + voxel_pairs() over batches of muons. The per-muon path arrays
    (muons x depth samples) are the memory peak - about 4-6 GB for 1e5 cask
    muons in one go - while the (muon, voxel) pairs are small, so batching
    keeps memory flat. Identical result to the unbatched version."""
    batch = batch or BATCH
    mus, voxs, Ls, Ts = [], [], [], []
    shape = (int(round(2 * XY_RANGE / VOXEL)), int(round(2 * Z_RANGE / VOXEL_Z)))
    for start in range(0, len(r), batch):
        depths, X, Y = paths(r.iloc[start:start + batch], model)
        mu, vox, L, T, shape = voxel_pairs(depths, X, Y)
        mus.append(mu + start); voxs.append(vox); Ls.append(L); Ts.append(T)
    return np.concatenate(mus), np.concatenate(voxs), np.concatenate(Ls), np.concatenate(Ts), shape

def measurements(r):
    """Per projection: D = (dtheta [rad], dx [cm]); dx is the exit offset from the
    projected incoming line, taken perpendicular to the track."""
    D = {}
    for c in ("x", "y"):
        s1, s2 = r[f"S{c}1"].to_numpy(), r[f"S{c}2"].to_numpy()
        a1, a2 = r[f"{c.upper()}1_mm"].to_numpy(), r[f"{c.upper()}2_mm"].to_numpy()
        dtheta = np.arctan(-s2) - np.arctan(-s1)
        dx = ((a2 + s2 * Z_BOT) - (a1 + s1 * Z_BOT)) * np.cos(np.arctan(s1)) / 10
        D[c] = np.stack([dtheta, dx], 1)
    return D

def error_covariance(calib):
    """Tracker error per projection from the no-target run: one robust covariance E."""
    D = measurements(calib)
    def robust_cov(d):
        med = np.median(d, 0)
        mad = 1.4826 * np.median(np.abs(d - med), 0)
        keep = np.all(np.abs(d - med) < 5 * mad, axis=1)
        return np.cov(d[keep].T)
    return {c: robust_cov(D[c]) for c in ("x", "y")}

def _pair_blocks(mu, n_mu):
    """Split pairs into blocks of whole muons, about PAIR_BATCH pairs each.
    Returns the order to apply and a list of (pair slice, first muon, last muon + 1).
    One block (no reordering) whenever everything fits - then the arithmetic,
    and so the result, is exactly that of the unbatched code."""
    if len(mu) <= PAIR_BATCH:
        return None, [(slice(0, len(mu)), 0, n_mu)]
    order = np.argsort(mu, kind="stable")
    counts = np.bincount(mu, minlength=n_mu)
    ends = np.cumsum(counts)
    blocks, m0, p0 = [], 0, 0
    while m0 < n_mu:
        m1 = int(np.searchsorted(ends, p0 + PAIR_BATCH, side="right"))
        m1 = max(m1, m0 + 1)
        p1 = int(ends[m1 - 1])
        blocks.append((slice(p0, p1), m0, m1))
        m0, p0 = m1, p1
    return order, blocks

def mlem(mu, vox, L, T, D, E, n_mu, n_vox, iterations=ITERATIONS):
    """ML-EM over blocks of whole muons, so memory is bounded by PAIR_BATCH pairs
    rather than by the run size. Each muon's Sigma needs all its pairs, hence
    blocks never split a muon. Several blocks change only the order in which
    floating-point terms are added (agreement to about 1e-15)."""
    order, blocks = _pair_blocks(mu, n_mu)
    if order is not None:
        mu, vox, L, T = mu[order], vox[order], L[order], T[order]
    lam = np.full(n_vox, LAMBDA0)
    M = np.bincount(vox, minlength=n_vox) * 2.0
    history = []
    for it in range(iterations):
        U = np.zeros(n_vox); loglik = 0.0
        for sl, m0, m1 in blocks:
            bmu, bvox, bL, bT = mu[sl] - m0, vox[sl], L[sl], T[sl]
            W11, W12, W22 = bL, bL * bL / 2 + bL * bT, bL ** 3 / 3 + bL * bL * bT + bL * bT * bT
            lv = lam[bvox]
            nb = m1 - m0
            for c in ("x", "y"):
                Ec = E[c]
                s11 = np.bincount(bmu, lv * W11, nb) + Ec[..., 0, 0]
                s12 = np.bincount(bmu, lv * W12, nb) + Ec[..., 0, 1]
                s22 = np.bincount(bmu, lv * W22, nb) + Ec[..., 1, 1]
                det = s11 * s22 - s12 * s12
                i11, i12, i22 = s22 / det, -s12 / det, s11 / det
                d1, d2 = D[c][m0:m1, 0], D[c][m0:m1, 1]
                a1, a2 = i11 * d1 + i12 * d2, i12 * d1 + i22 * d2
                loglik += -0.5 * np.sum(np.log(det) + d1 * a1 + d2 * a2)
                A1, A2 = a1[bmu], a2[bmu]
                quad = W11 * A1 * A1 + 2 * W12 * A1 * A2 + W22 * A2 * A2
                trace = i11[bmu] * W11 + 2 * i12[bmu] * W12 + i22[bmu] * W22
                U += np.bincount(bvox, quad - trace, n_vox)
        upd = M > 0
        lam[upd] = lam[upd] + lam[upd] ** 2 / (2 * M[upd]) * U[upd]
        lam = np.maximum(lam, 1e-12)
        history.append(loglik)
    return lam, np.array(history)

def run(tag, run_name, calib_name, path_model="gmte"):
    configure("block")
    os.makedirs(OUT, exist_ok=True)
    reco = pd.read_csv(f"{run_name}_reco.csv")
    info = pd.read_csv(f"{run_name}_info.csv").iloc[0]
    calib = pd.read_csv(f"{calib_name}_reco.csv")
    E0 = error_covariance(calib)
    lines = [f"{tag}: MLEM, path = {path_model}, {ITERATIONS} iterations",
             f"  tracker error E ({calib_name}): sigma_theta = {np.sqrt(E0['x'][0, 0]) * 1e3:.1f} mrad, "
             f"sigma_dx = {np.sqrt(E0['x'][1, 1]) * 10:.1f} mm, corr = {E0['x'][0, 1] / np.sqrt(E0['x'][0, 0] * E0['x'][1, 1]):+.2f}"]
    nxy, nz = int(2 * XY_RANGE / VOXEL), int(2 * Z_RANGE / VOXEL)
    cxy = -XY_RANGE + VOXEL * (np.arange(nxy) + 0.5)
    cz = -Z_RANGE + VOXEL * (np.arange(nz) + 0.5)
    masks = roi_masks(cxy, cz)
    rows = []
    for minutes in EXPOSURES_MIN:
        n_keep = int(info["NEvents"] * min(1.0, minutes * 60 / info["LiveTime_s"]))
        r = reco[reco["EventID"] < n_keep].reset_index(drop=True)
        mu, vox, L, T, _ = path_pairs(r, path_model)
        D = measurements(r)
        lam, hist = mlem(mu, vox, L, T, D, E0, len(r), nxy * nxy * nz)
        img = (lam * 1e6).reshape(nxy, nxy, nz)
        hit = np.bincount(vox, minlength=nxy * nxy * nz).reshape(nxy, nxy, nz)
        img = np.where(hit >= MIN_COVERAGE * np.median(hit[hit > 0]), img, np.nan)
        m = metrics(img, masks)
        for name, (mean, con, cnr) in m.items():
            rows.append({"Part": tag, "Exposure_min": minutes, "Region": name, "MeanTheta2_mrad2": mean,
                         "Contrast": con, "CNR": cnr})
        rows.append({"Part": tag, "Exposure_min": minutes, "Region": "Pb_vertical_containment",
                     "MeanTheta2_mrad2": vertical_containment(img, cxy, cz, m["concrete"][0]),
                     "Contrast": np.nan, "CNR": np.nan})
        if minutes == max(EXPOSURES_MIN):
            full, full_hist, full_m, n_used = img, hist, m, len(r)
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(OUT, f"{tag}_metrics.csv"), index=False)
    np.save(os.path.join(OUT, f"{tag}_image.npy"), full)

    lines.append(f"  muons used (1 h): {n_used}")
    lines.append(f"  {'region':10s}" + "".join(f"{f'{t} min':>22s}" for t in EXPOSURES_MIN))
    for name in ["Pb", "Fe", "water", "air"]:
        s = table[table.Region == name].sort_values("Exposure_min")
        lines.append(f"  {name:10s}" + "".join(f"{r.Contrast:12.2f}{r.CNR:10.2f}" for r in s.itertuples()))
    vc = table[table.Region == "Pb_vertical_containment"].sort_values("Exposure_min")
    lines.append(f"  {'Pb vert.':10s}" + "".join(f"{r.MeanTheta2_mrad2:16.2f}      " for r in vc.itertuples())
                 + "  (fraction of lead signal inside its true height)")
    lam_true = {"Pb": 0.0136 ** 2 / P0_GEV ** 2 / 0.5612, "Fe": 0.0136 ** 2 / P0_GEV ** 2 / 1.757,
                "concrete": 0.0136 ** 2 / P0_GEV ** 2 / 11.55, "water": 0.0136 ** 2 / P0_GEV ** 2 / 36.08}
    lines.append("  lambda [mrad^2/cm], 1 h:  " + ", ".join(
        f"{k} {full_m[k][0]:.2f} (at {P0_GEV:g} GeV/c: {v * 1e6:.2f})" for k, v in lam_true.items()))
    print("\n".join(lines))
    with open(os.path.join(OUT, f"{tag}_summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    vmax = np.nanpercentile(full, 99)
    fig, ax = plt.subplots(1, 4, figsize=(22, 5))
    zsel = np.abs(cz) < HALF
    im = ax[0].imshow(np.nanmean(full[:, :, zsel], axis=2).T, origin="lower",
                      extent=[-XY_RANGE, XY_RANGE, -XY_RANGE, XY_RANGE], cmap="magma", vmin=0, vmax=vmax)
    ax[0].set_title("x-y view, |z| < 50 mm"); ax[0].set_xlabel("x [mm]"); ax[0].set_ylabel("y [mm]")
    for name, (x0, y0) in INSERTS.items():
        ax[0].add_patch(plt.Rectangle((x0 - HALF, y0 - HALF), 2 * HALF, 2 * HALF, fill=False, ec="cyan", ls="--"))
        ax[0].text(x0, y0 + HALF + 12, name, color="cyan", ha="center", fontsize=9)
    fig.colorbar(im, ax=ax[0], label="λ [mrad²/cm]")
    for k, (y0, label) in enumerate([(100, "Pb (left), Fe (right)"), (-100, "water (left), air (right)")]):
        ysel = np.abs(cxy - y0) < HALF
        im = ax[k + 1].imshow(np.nanmean(full[:, ysel, :], axis=1).T, origin="lower",
                              extent=[-XY_RANGE, XY_RANGE, -Z_RANGE, Z_RANGE], cmap="magma", vmin=0, vmax=vmax,
                              aspect="auto")
        ax[k + 1].set_title(f"x-z at y = {y0:+d} mm: {label}"); ax[k + 1].set_xlabel("x [mm]"); ax[k + 1].set_ylabel("z [mm]")
        for x0 in (-100, 100):
            ax[k + 1].add_patch(plt.Rectangle((x0 - HALF, -HALF), 2 * HALF, 2 * HALF, fill=False, ec="cyan", ls="--"))
        ax[k + 1].add_patch(plt.Rectangle((-BLOCK_XY, -BLOCK_Z), 2 * BLOCK_XY, 2 * BLOCK_Z, fill=False, ec="w", lw=0.8))
        fig.colorbar(im, ax=ax[k + 1], label="λ [mrad²/cm]")
    ax[3].plot(np.arange(1, len(full_hist) + 1), full_hist - full_hist[-1])
    ax[3].set_yscale("symlog"); ax[3].set_xlabel("iteration"); ax[3].set_ylabel("log-likelihood − final")
    ax[3].set_title("MLEM convergence (1 h)")
    fig.suptitle(f"{tag}: GMTE-MLEM" if path_model == "gmte" else f"{tag}: MLEM with PoCA paths")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{tag}_images.png"), dpi=120)
    print(f"Wrote {OUT}/{tag}_summary.txt, _metrics.csv, _image.npy, _images.png")

if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__ if __doc__ else "usage: mlem.py <tag> <run> <calib> [gmte|poca]")
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else "gmte")
