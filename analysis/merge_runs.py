import os
import sys

import pandas as pd

out, inputs = sys.argv[1], sys.argv[2:]
if not inputs:
    raise SystemExit("usage: merge_runs.py <output> <run1> <run2> ...")

ROWS = int(os.environ.get("MUO_HIT_ROWS", 2_000_000))

geo = pd.read_csv(f"{inputs[0]}_geometry.csv")
infos = []
for run in inputs:
    if not pd.read_csv(f"{run}_geometry.csv").equals(geo):
        raise SystemExit(f"{run}: geometry differs from {inputs[0]}")
    infos.append(pd.read_csv(f"{run}_info.csv"))

for kind in ("events", "hits"):
    first, offset = True, 0
    for run, i in zip(inputs, infos):
        for chunk in pd.read_csv(f"{run}_{kind}.csv", chunksize=ROWS):
            chunk["EventID"] += offset
            chunk.to_csv(f"{out}_{kind}.csv", mode="w" if first else "a", header=first, index=False)
            first = False
        offset += int(i["NEvents"].iloc[0])

info = infos[0].copy()
for col in ("NEvents", "NAllLayers", "LiveTime_s"):
    info[col] = sum(float(i[col].iloc[0]) for i in infos)
geo.to_csv(f"{out}_geometry.csv", index=False)
info.to_csv(f"{out}_info.csv", index=False)
print(f"{out}: {len(inputs)} runs, {int(info['NEvents'].iloc[0])} muons, "
      f"{float(info['LiveTime_s'].iloc[0]) / 60:.1f} min of exposure")
