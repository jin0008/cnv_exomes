#!/usr/bin/env python3
"""Find the capture kit of each BAM from its coverage on chr20 to chr22.

For every pair of kits, look at the regions that only one of the two targets (at least 150 bp away
from the other kit's targets, so that reads beside a target do not count). The right kit has coverage
in its own regions and little in those of the other kit.

  margin   own regions covered minus the other kit's regions covered, for the closest rival
  covered  share of all target bases of the kit that are covered

A kit is accepted if both are high enough. Otherwise the result is "unclear" and the kit has to be
given in the sample table. Only kits listed in the kit table can be found.
"""
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np

CHROMS = {"chr20": 64444167, "chr21": 46709983, "chr22": 50818468}     # hg38
NEAR = 150
MIN_COVERED, MIN_MARGIN = 0.80, 0.25
MIN_BASES = 5000            # smaller differences between two kits say nothing


def masks(bed):
    """Target bases of one kit, exact and with a margin."""
    out = {}
    for pad in (0, NEAR):
        m = {c: np.zeros(n, bool) for c, n in CHROMS.items()}
        with open(bed) as f:
            for line in f:
                t = line.split()
                if len(t) >= 3 and t[0] in m and t[1].isdigit():
                    m[t[0]][max(int(t[1]) - pad, 0):int(t[2]) + pad] = True
        out[pad] = m
    return out


def covered(bam, ref):
    """Bases with usable depth: at least 5 reads and a fifth of the typical on-target depth."""
    cov = {c: np.zeros(n, np.int32) for c, n in CHROMS.items()}
    for c, d in cov.items():
        p = subprocess.Popen(["samtools", "depth", "-Q", "20", "--reference", ref, "-r", c, bam], stdout=subprocess.PIPE)
        a = np.loadtxt(p.stdout, dtype=np.int64, usecols=(1, 2), ndmin=2)
        if p.wait():
            raise RuntimeError(f"samtools depth failed on {bam}")
        if len(a):
            d[a[:, 0] - 1] = a[:, 1]
    x = np.concatenate([d[d >= 5] for d in cov.values()])
    if len(x) < 100_000:
        raise RuntimeError(f"{bam}: hardly any coverage on chr20 to chr22, is it an hg38 exome?")
    cut = max(5, 0.2 * np.median(x))
    return {c: d >= cut for c, d in cov.items()}


def share(cov, regions):
    n = sum(int(r.sum()) for r in regions.values())
    return sum(int((cov[c] & r).sum()) for c, r in regions.items()) / n if n >= MIN_BASES else None


def only_in(a, b):
    return {c: a[0][c] & ~b[NEAR][c] for c in CHROMS}


def infer(bams, kits, ref, jobs=4):
    """bams: {sample: bam}, kits: {name: bed}. Returns {sample: (kit or 'unclear', {kit: (covered, margin)})}."""
    m = {k: masks(b) for k, b in kits.items()}
    for k, v in m.items():
        if not any(x.any() for x in v[0].values()):
            raise RuntimeError(f"{kits[k]}: no targets on chr20 to chr22. hg38 names (chr1, chr2, ...) are needed")

    own = {(a, b): only_in(m[a], m[b]) for a in m for b in m if a != b}

    def one(s):
        cov = covered(bams[s], ref)
        r = {}
        for k in m:
            d = []
            for j in m:
                if j != k:
                    x, y = share(cov, own[k, j]), share(cov, own[j, k])
                    # without regions of its own a kit is judged by the other side only
                    d.append((0.5 if x is None else x) - (0.5 if y is None else y))
            r[k] = (share(cov, m[k][0]) or 0, min(d) if d else 1.0)
        best = max(r, key=lambda k: r[k][1])
        good = r[best][0] >= MIN_COVERED and r[best][1] >= MIN_MARGIN
        return s, (best if good else "unclear", r)

    with ThreadPoolExecutor(jobs) as ex:
        return dict(ex.map(one, bams))
