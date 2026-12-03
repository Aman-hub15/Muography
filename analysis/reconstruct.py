import itertools
import os
import sys

import numpy as np
import pandas as pd

PE_PER_MEV = 15.0
THRESHOLD_PE = 3
SEED = 11
HIT_ROWS = int(os.environ.get("MUO_HIT_ROWS", 2_000_000))

UPPER_X, UPPER_Y = (0, 2), (1, 3)
LOWER_X, LOWER_Y = (4, 6), (5, 7)

def digitise_and_cluster(hits, rng):
    """All clusters of adjacent fired bars, per event and layer."""
    hits = hits.copy()
    hits["PE"] = rng.poisson(hits["Edep_MeV"].to_numpy() * PE_PER_MEV)
    hits = hits[hits["PE"] >= THRESHOLD_PE].sort_values(["EventID", "Layer", "Bar"])
    new_cluster = (hits["Bar"].diff() != 1) | (hits["Layer"].diff() != 0) | (hits["EventID"].diff() != 0)
    hits["Cluster"] = new_cluster.cumsum()
    return hits

def cluster_table(hits, geo):
    pitch, first = geo["Pitch_mm"].iloc[0], geo["FirstCentre_mm"].iloc[0]
    h = hits.assign(wPos=hits["PE"] * (first + hits["Bar"] * pitch))
    cl = h.groupby("Cluster").agg(EventID=("EventID", "first"), Layer=("Layer", "first"),
                                  wPos=("wPos", "sum"), PE=("PE", "sum"), NBars=("Bar", "size"))
    cl["Pos"] = cl["wPos"] / cl["PE"]
    return cl[["EventID", "Layer", "Pos", "NBars"]].reset_index(drop=True)

def select_track(cl, z, layers):
    """For one projection, keep per event the clusters (one per layer) whose
    straight-line fit has the smallest residual sum. Returns positions and
    cluster sizes indexed by EventID, plus the number of ambiguous events."""
    c = cl[cl["Layer"].isin(layers)]
    n = c.groupby(["EventID", "Layer"]).size().unstack("Layer").reindex(columns=list(layers))
    complete = n.notna().all(axis=1)
    events = n.index[complete]
    single = (n.loc[events] == 1).all(axis=1)
    c = c[c["EventID"].isin(events)]

    easy = c[c["EventID"].isin(single.index[single])]
    pos = easy.pivot(index="EventID", columns="Layer", values="Pos").reindex(columns=list(layers))
    size = easy.pivot(index="EventID", columns="Layer", values="NBars").reindex(columns=list(layers))

    zz = np.array([z[l] for l in layers])
    A = np.vstack([zz, np.ones_like(zz)]).T
    proj = A @ np.linalg.pinv(A)
    rows_p, rows_s, ids = [], [], []
    hard = c[c["EventID"].isin(single.index[~single])]
    for eid, g in hard.groupby("EventID"):
        cand = [g[g["Layer"] == l][["Pos", "NBars"]].to_numpy() for l in layers]
        best, best_r = None, np.inf
        for combo in itertools.product(*[range(len(k)) for k in cand]):
            x = np.array([cand[i][j, 0] for i, j in enumerate(combo)])
            r = np.sum((x - proj @ x) ** 2)
            if r < best_r:
                best, best_r = combo, r
        rows_p.append([cand[i][j, 0] for i, j in enumerate(best)])
        rows_s.append([cand[i][j, 1] for i, j in enumerate(best)])
        ids.append(eid)
    if ids:
        pos = pd.concat([pos, pd.DataFrame(rows_p, index=ids, columns=list(layers))])
        size = pd.concat([size, pd.DataFrame(rows_s, index=ids, columns=list(layers))])
    return pos.sort_index(), size.sort_index(), len(ids)

def fit_line(pos, z, layers):
    a, b = layers
    slope = (pos[a] - pos[b]) / (z[a] - z[b])
    at_z0 = pos[b] - slope * z[b]
    return slope.to_numpy(), at_z0.to_numpy()

def poca(a1, u1, a2, u2):
    """Closest points of lines a1 + s u1 and a2 + t u2; returns their midpoint."""
    w0 = a1 - a2
    A = (u1 * u1).sum(1); B = (u1 * u2).sum(1); C = (u2 * u2).sum(1)
    D = (u1 * w0).sum(1); E = (u2 * w0).sum(1)
    den = A * C - B * B
    ok = den > 1e-12
    s = np.where(ok, (B * E - C * D) / np.where(ok, den, 1), 0.)
    t = np.where(ok, (A * E - B * D) / np.where(ok, den, 1), 0.)
    return 0.5 * ((a1 + s[:, None] * u1) + (a2 + t[:, None] * u2))

def event_blocks(path, rows=None, usecols=None, keep=None):
    """Read a CSV sorted by EventID in blocks of about `rows` rows without ever
    splitting an event (the last event of a block is carried to the next).
    keep(df) optionally filters rows. Rows come out in file order, so random
    draws made block by block equal those made on the whole file."""
    carry = None
    for chunk in pd.read_csv(path, chunksize=rows or HIT_ROWS, usecols=usecols):
        if keep is not None:
            chunk = chunk[keep(chunk)]
        if carry is not None and len(carry):
            chunk = pd.concat([carry, chunk], ignore_index=True)
        if len(chunk) == 0:
            continue
        ids = chunk["EventID"].to_numpy()
        tail = ids == ids[-1]
        carry = chunk[tail]
        if (~tail).any():
            yield chunk[~tail]
    if carry is not None and len(carry):
        yield carry

def read_truth(run, event_ids, columns, rows=None):
    """Truth columns for the given events only, read in blocks (the events file
    of a 1e7-muon run does not fit in memory)."""
    wanted = pd.Index(event_ids)
    keep = []
    for chunk in pd.read_csv(f"{run}_events.csv", chunksize=rows or HIT_ROWS, usecols=["EventID"] + list(columns)):
        keep.append(chunk[chunk["EventID"].isin(wanted)])
    return pd.concat(keep).set_index("EventID").loc[wanted]

def reconstruct_block(hits, geo, rng):
    """Everything from digitisation to PoCA for a block of whole events."""
    z = geo["Z_mm"]
    cl = cluster_table(digitise_and_cluster(hits, rng), geo)
    px, sx_, amb_x = select_track(cl, z, UPPER_X + LOWER_X)
    py, sy_, amb_y = select_track(cl, z, UPPER_Y + LOWER_Y)
    common = px.index.intersection(py.index)
    if len(common) == 0:
        return None
    pos = pd.concat([px.loc[common], py.loc[common]], axis=1)[list(range(8))]
    size = pd.concat([sx_.loc[common], sy_.loc[common]], axis=1)

    sx1, x1 = fit_line(pos, z, UPPER_X); sy1, y1 = fit_line(pos, z, UPPER_Y)
    sx2, x2 = fit_line(pos, z, LOWER_X); sy2, y2 = fit_line(pos, z, LOWER_Y)
    ones = np.ones_like(sx1)
    u1 = np.stack([sx1, sy1, ones], 1); u2 = np.stack([sx2, sy2, ones], 1)
    a1 = np.stack([x1, y1, 0 * ones], 1); a2 = np.stack([x2, y2, 0 * ones], 1)

    theta = np.arctan2(np.linalg.norm(np.cross(u1, u2), axis=1), (u1 * u2).sum(1))
    p = poca(a1, u1, a2, u2)

    reco = pd.DataFrame({
        "EventID": pos.index.to_numpy(),
        "Theta_mrad": theta * 1e3,
        "ThetaX_mrad": (np.arctan(sx2) - np.arctan(sx1)) * 1e3,
        "ThetaY_mrad": (np.arctan(sy2) - np.arctan(sy1)) * 1e3,
        "PocaX_mm": p[:, 0], "PocaY_mm": p[:, 1], "PocaZ_mm": p[:, 2],
        "MeanClusterSize": size.mean(axis=1).to_numpy(),
        "Sx1": sx1, "Sy1": sy1, "X1_mm": x1, "Y1_mm": y1,
        "Sx2": sx2, "Sy2": sy2, "X2_mm": x2, "Y2_mm": y2,
    })
    return reco, pos, amb_x, amb_y

if __name__ == "__main__":
    run = sys.argv[1] if len(sys.argv) > 1 else "part1_1h"
    geo = pd.read_csv(f"{run}_geometry.csv").set_index("Layer")
    n_events = int(pd.read_csv(f"{run}_info.csv")["NEvents"].iloc[0])
    rng = np.random.default_rng(SEED)

    parts, positions, amb_x, amb_y = [], [], 0, 0
    for block in event_blocks(f"{run}_hits.csv"):
        out = reconstruct_block(block, geo, rng)
        if out is None:
            continue
        r, pos, ax_, ay_ = out
        parts.append(r); positions.append(pos); amb_x += ax_; amb_y += ay_
    reco = pd.concat(parts, ignore_index=True)
    pos = pd.concat(positions)

    ev = read_truth(run, reco["EventID"], ["P_GeV"] + [f"TrueL{l}_mm" for l in range(8)])
    reco["P_GeV"] = ev["P_GeV"].to_numpy()
    for layer in range(8):
        reco[f"ResL{layer}_mm"] = pos[layer].to_numpy() - ev[f"TrueL{layer}_mm"].to_numpy()
    reco.to_csv(f"{run}_reco.csv", index=False)
    print(f"{run}: {n_events} muons generated, {len(reco)} reconstructed in all 8 layers "
          f"({100 * len(reco) / n_events:.1f} %), mean cluster size {reco['MeanClusterSize'].mean():.2f}, "
          f"track-based selection resolved {amb_x} x and {amb_y} y projections with extra clusters")
