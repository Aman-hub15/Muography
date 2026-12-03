import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = "results"
parts = sys.argv[1:] or ["1", "2"]
tag = "_".join(parts)
met = []
for p in parts:
    m = pd.read_csv(f"{OUT}/part{p}_metrics.csv")
    m["Part"] = p
    met.append(m)
met = pd.concat(met)
cals = [pd.read_csv(f"{OUT}/part{p}_calibration.csv").assign(Part=p) for p in parts
        if os.path.exists(f"{OUT}/part{p}_calibration.csv")]

lines = ["COMPARISON: " + ", ".join(f"part {p}" for p in parts), ""]
if cals:
    cal = pd.concat(cals)
    shown = [p for p in parts if p in set(cal.Part)]
    lines.append(f"{'tracker calibration':34s}" + "".join(f"{p:>12s}" for p in shown))
    for q, label in [("position_rms_mm", "position resolution [mm]"), ("angle_rms_mrad", "angular resolution [mrad]")]:
        lines.append(f"{label:34s}" + "".join(
            f"{cal[(cal.Part == p) & (cal.Quantity == q)]['Value'].iloc[0]:12.3f}" for p in shown))
    lines.append("")
for minutes in sorted(met.Exposure_min.unique()):
    lines.append(f"{int(minutes)} min exposure: contrast / CNR" + "".join(f"{p:>18s}" for p in parts))
    for region in ["Pb", "Fe", "water", "air"]:
        cells = [met[(met.Part == p) & (met.Exposure_min == minutes) & (met.Region == region)].iloc[0] for p in parts]
        lines.append(f"  {region:28s}" + "".join(f"{f'{r.Contrast:.2f} / {r.CNR:.2f}':>18s}" for r in cells))
    vc = [met[(met.Part == p) & (met.Exposure_min == minutes) & (met.Region == "Pb_vertical_containment")]
          ["MeanTheta2_mrad2"].iloc[0] for p in parts]
    lines.append(f"  {'Pb vertical containment':28s}" + "".join(f"{v:18.2f}" for v in vc))
print("\n".join(lines))
with open(f"{OUT}/comparison_{tag}.txt", "w") as fh:
    fh.write("\n".join(lines) + "\n")

n = len(parts)
fig, ax = plt.subplots(2, max(n, 3), figsize=(5.0 * max(n, 3), 9.5))
for k, p in enumerate(parts):
    img = np.load(f"{OUT}/part{p}_image.npy")
    bg = met[(met.Part == p) & (met.Exposure_min == 60) & (met.Region == "concrete")]["MeanTheta2_mrad2"].iloc[0]
    sl = np.nanmean(img[:, :, 3:5], axis=2) / bg
    h = ax[0, k].imshow(sl.T, origin="lower", extent=[-300, 300, -300, 300], cmap="magma", vmin=0,
                        vmax=np.nanpercentile(sl, 99))
    for (x0, y0), name in zip([(-100, 100), (100, 100), (-100, -100), (100, -100)], ["Pb", "Fe", "water", "air"]):
        ax[0, k].add_patch(plt.Rectangle((x0 - 50, y0 - 50), 100, 100, fill=False, ec="cyan", ls="--"))
        ax[0, k].text(x0, y0 + 62, name, color="cyan", ha="center", fontsize=8)
    ax[0, k].set_title(f"part {p}, 1 h, |z| < 50 mm"); ax[0, k].set_xlabel("x [mm]")
    fig.colorbar(h, ax=ax[0, k], label="relative to concrete", shrink=0.8)
for k in range(n, ax.shape[1]):
    ax[0, k].axis("off")
regions = ["Pb", "Fe", "water", "air"]
w = 0.8 / n
for k, p in enumerate(parts):
    sub = met[(met.Part == p) & (met.Exposure_min == 60)].set_index("Region")
    x = np.arange(len(regions)) + k * w
    ax[1, 0].bar(x, [sub.loc[r, "CNR"] for r in regions], w, label=f"part {p}")
    ax[1, 1].bar(x, [sub.loc[r, "Contrast"] for r in regions], w, label=f"part {p}")
    ax[1, 2].bar(k, sub.loc["Pb_vertical_containment", "MeanTheta2_mrad2"], 0.6, label=f"part {p}")
ticks = np.arange(len(regions)) + w * (n - 1) / 2
ax[1, 0].set_xticks(ticks, regions); ax[1, 0].axhline(0, color="k", lw=0.8)
ax[1, 0].set_ylabel("CNR after 1 h"); ax[1, 0].set_title("Contrast-to-noise vs concrete"); ax[1, 0].legend(fontsize=8)
ax[1, 1].set_xticks(ticks, regions); ax[1, 1].axhline(1, color="k", lw=0.8); ax[1, 1].set_yscale("log")
ax[1, 1].set_ylabel("contrast (insert / concrete)"); ax[1, 1].set_title("Contrast after 1 h (log)")
for name, ratio in [("Pb", 20.6), ("Fe", 6.6), ("water", 0.32)]:
    i = regions.index(name)
    ax[1, 1].plot([i - 0.1, i + 0.8 - 0.1], [ratio, ratio], "k--", lw=1)
ax[1, 1].text(0.02, 0.95, "dashed: true λ ratio from X0", transform=ax[1, 1].transAxes, fontsize=8, va="top")
ax[1, 2].set_xticks(range(n), [f"part {p}" for p in parts]); ax[1, 2].set_ylim(0, 1)
ax[1, 2].set_ylabel("fraction inside true height"); ax[1, 2].set_title("Lead vertical containment")
for k in range(3, ax.shape[1]):
    ax[1, k].axis("off")
fig.tight_layout(); fig.savefig(f"{OUT}/comparison_{tag}.png", dpi=115)
print(f"\nWrote {OUT}/comparison_{tag}.txt and .png")
