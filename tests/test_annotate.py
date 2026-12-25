"""Checks of the added annotation columns. Run: python3 tests/test_annotate.py"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from annotate_calls import exon_text, gnomad_af, parse_annotsv  # noqa: E402

# exons are numbered along the transcript, so on the minus strand exon 1 has the highest position
plus = ("chr1", [(100, 200, 1), (300, 400, 2), (500, 600, 3)])
minus = ("chr1", [(1500, 1600, 1), (1300, 1400, 2), (1100, 1200, 3)])
ex = {"A": plus, "B": minus}
assert exon_text(ex, "chr1", 300, 600, ["A"]) == "A:ex2-3/3"
assert exon_text(ex, "chr1", 350, 1350, ["A", "B"]) == "A:ex2-3/3,B:ex2-3/3"
assert exon_text(ex, "chr1", 1550, 1700, ["B"]) == "B:ex1/3" and exon_text(ex, "chr1", 200, 300, ["A"]) == ""


class B:        # ten bins of 10 bp, every 100 bp
    chr = {"chr1": (np.arange(0, 1000, 100), np.arange(0, 1000, 100) + 10)}

    def span(self, c, s, e):
        a, b = self.chr[c]
        return int(np.searchsorted(b, s, side="right")), int(np.searchsorted(a, e, side="left"))


v = pd.DataFrame([("chr1", 150, 450, "DEL", 0.02), ("chr1", 0, 1000, "DEL", 0.5), ("chr1", 220, 280, "DEL", 0.9)],
                 columns=["chrom", "start", "end", "type", "af"])
calls = pd.DataFrame([("chr1", 200, 310, "DEL"), ("chr1", 200, 310, "DUP"), ("chr1", 900, 910, "DEL")],
                     columns=["chrom", "start", "end", "type"], index=[5, 6, 7])
# the variant found is the one of similar size in bins, not the huge one and not the one between bins
af = gnomad_af(calls, {("chr1", "DEL"): v}, B())
assert af[5] == 0.02 and np.isnan(af[6]) and np.isnan(af[7])

# many AnnotSV lines give one row per call; genes without coding overlap are left out; newest OMIM wins
d = pd.DataFrame([("cnv0", "full", "A;B;C", None, None, None, "5"), ("cnv0", "split", "A", "90", "old", "new", "5"),
                  ("cnv0", "split", "B", "0", "x", "x", "5"), ("cnv0", "split", "C", "9", None, "c", "5"),
                  ("cnv1", "full", "", None, None, None, "NA")],
                 columns=["Samples_ID", "Annotation_mode", "Gene_name", "Overlapped_CDS_length", "OMIM_phenotype",
                          "OMIM_phenotype.1", "ACMG_class"])
r = parse_annotsv(d)
assert len(r) == 2 and r.OMIM[0] == "A: new | C: c" and r.ACMG_class[0] == 5 and pd.isna(r.ACMG_class[1])
print("all checks passed")
