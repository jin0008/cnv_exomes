#!/usr/bin/env python3
"""Work out the sex of every sample of one kit from its bin counts and write it to samples.tsv.

chrY: coverage of single-copy male-specific genes, compared with the autosomes. Present = male.
chrX: compared with the other samples of the same kit, because kits differ in chrX efficiency.
A sample whose chrX and chrY do not fit XX or XY gets sex NA and is called on the autosomes only.
A sex given by the user is checked. If the coverage clearly shows the other sex, the coverage is used
and the disagreement is written to qc_note, because it often means a sample swap.
"""
import argparse

import numpy as np
import pandas as pd

# single-copy genes of the male-specific region, hg38
Y_GENES = [(2786854, 2787682), (2935280, 2982506), (12701230, 12860839), (12903998, 12920478),
           (13248378, 13480673), (19703864, 19744939), (20575775, 20593154)]


def classify(x, y):
    """x, y: coverage of chrX and of the chrY genes relative to the autosomes. Returns a list of F, M, NA."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    male, female = y >= 0.10, y <= 0.03
    two = []                                  # what two copies of chrX look like in this kit
    if female.any():
        two.append(np.median(x[female]))
    if male.any():
        two.append(2 * np.median(x[male]))
    two = two[0] if len(two) == 1 or female.sum() >= male.sum() else two[1]
    r = x / two
    return ["M" if m and 0.35 <= v <= 0.65 else "F" if f and 0.75 <= v <= 1.25 else "NA"
            for v, m, f in zip(r, male, female)], r


def main():
    ap = argparse.ArgumentParser()
    for a in ("samples", "kit", "bins", "counts", "out"):
        ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    s = pd.read_csv(a.samples, sep="\t", keep_default_na=False, dtype=str)
    k = s[(s.kit == a.kit) & (s.call != "no")]
    b = pd.read_csv(a.bins, sep="\t", header=None, names=["c", "s", "e"])
    kb = (b.e - b.s).to_numpy() / 1000
    auto, isx = ~b.c.isin(["chrX", "chrY"]).to_numpy(), (b.c == "chrX").to_numpy()
    isy = np.array([c == "chrY" and any(s < q and e > p for p, q in Y_GENES) for c, s, e in zip(b.c, b.s, b.e)])
    if isx.sum() < 100 or isy.sum() < 10:
        print(f"{a.kit}: too few chrX or chrY targets to infer the sex, sexes stay as given")
        return
    x, y = [], []
    for n in k["sample"]:
        d = pd.read_csv(f"{a.counts}/{n}.txt", header=None)[0].to_numpy(float) / kb
        m = np.median(d[auto])
        x.append(np.median(d[isx]) / m)
        y.append(np.median(d[isy]) / m)
    sex, r = classify(x, y)
    rows = []
    for i, n, given, seen in zip(k.index, k["sample"], k.sex, sex):
        note = ""
        if given in ("F", "M") and seen in ("F", "M") and given != seen:
            note = f"sex given as {given}, coverage shows {seen}"
        elif seen == "NA":
            note = "chrX and chrY coverage fit neither XX nor XY"
        s.loc[i, "sex"] = seen
        if note and note not in s.loc[i, "qc_note"]:
            s.loc[i, "qc_note"] = "; ".join(v for v in (s.loc[i, "qc_note"], note) if v)
        rows.append((n, given, seen, note))
    pd.DataFrame(rows, columns=["sample", "given", "used", "note"]).assign(
        chrX_vs_two_copies=np.round(r, 3), chrY_vs_autosomes=np.round(y, 3)).to_csv(a.out, sep="\t", index=False)
    s.to_csv(a.samples, sep="\t", index=False)
    print(f"{a.kit}: sex", pd.Series([v[2] for v in rows]).value_counts().to_dict(),
          "disagreements with the given sex:", sum("given as" in v[3] for v in rows))


if __name__ == "__main__":
    main()
