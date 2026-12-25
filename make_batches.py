#!/usr/bin/env python3
"""Divide one kit into batches of samples with a similar coverage profile.

PCA on depth-normalised autosomal bins, Ward clustering on the leading components. Clusters above
--max are split, clusters below --min join the nearest one that has room. A kit of up to --max
samples stays in one batch. gCNV and cn.mops share these batches.
"""
import argparse

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage

ap = argparse.ArgumentParser()
for a in ("samples", "kit", "bins", "counts", "out"):
    ap.add_argument("--" + a, required=True)
ap.add_argument("--size", "--max", dest="max", type=int, default=200)
ap.add_argument("--min", type=int, default=80)
ap.add_argument("--pcs", type=int, default=10)
a = ap.parse_args()

s = pd.read_csv(a.samples, sep="\t", keep_default_na=False)
s = s[(s.kit == a.kit) & (s.call != "no")].reset_index(drop=True)
bins = pd.read_csv(a.bins, sep="\t", header=None)
auto = ~bins[0].isin(["chrX", "chrY"]).to_numpy()
idx = np.flatnonzero(auto)[::10]          # every tenth autosomal bin is plenty for a PCA
m = np.array([pd.read_csv(f"{a.counts}/{x}.txt", header=None)[0].to_numpy()[idx] for x in s["sample"]], float)
m = m[:, np.median(m, axis=0) >= 10]
m = np.log2(m / np.median(m, axis=1, keepdims=True) + 0.05)
m -= np.median(m, axis=0)
m = np.clip(m, -2, 2)
u, sv, _ = np.linalg.svd(m - m.mean(0), full_matrices=False)
k = min(a.pcs, len(sv))
pc = u[:, :k] * sv[:k]                    # components weighted by the variance they explain
print("variance explained:", np.round(sv[:k] ** 2 / (sv ** 2).sum(), 3).tolist())

todo, groups = [np.arange(len(s))], []
while todo:
    g = todo.pop()
    if len(g) <= a.max:
        groups.append(g)
        continue
    c = fcluster(linkage(pc[g], "ward"), 2, "maxclust")
    todo += [g[c == 1], g[c == 2]]
while len(groups) > 1:
    groups.sort(key=len)
    g = groups[0]
    if len(g) >= a.min:
        break
    d = [np.linalg.norm(pc[g].mean(0) - pc[h].mean(0)) for h in groups[1:]]
    room = [i for i, h in enumerate(groups[1:]) if len(g) + len(h) <= 1.25 * a.max]
    j = min(room or range(len(d)), key=d.__getitem__) + 1
    groups = [h for i, h in enumerate(groups) if i not in (0, j)] + [np.concatenate([g, groups[j]])]

if len(s) < 30:
    print(f"{a.kit}: {len(s)} samples in one batch")
batch = np.zeros(len(s), int)
for i, g in enumerate(sorted(groups, key=len, reverse=True), 1):
    batch[g] = i
out = s[["sample"]].assign(batch=batch)
for i in range(min(4, k)):
    out[f"pc{i + 1}"] = pc[:, i].round(3)
out.to_csv(a.out, sep="\t", index=False)
print(a.kit, out.batch.value_counts().sort_index().to_dict())
