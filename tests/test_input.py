"""Checks of sex and kit inference and of the sample table. Run: python3 tests/test_input.py"""
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import infer_kit as ik  # noqa: E402
from infer_sex import classify  # noqa: E402
from prepare_samples import read_input  # noqa: E402

# XX, XY, X0 and XXY; chrX efficiency differs between kits, the result must not
for eff in (1.0, 1.6):
    x = np.array([1, 1.02, 0.98, 0.5, 0.52, 0.5, 1.0]) * eff
    assert classify(x, [0, 0, 0, 0.4, 0.4, 0, 0.4])[0] == ["F", "F", "F", "M", "M", "NA", "NA"]
assert classify([0.5, 0.51, 0.49], [0.3, 0.3, 0.3])[0] == ["M"] * 3          # one sex only
assert classify([1.6, 1.59, 1.61], [0, 0, 0])[0] == ["F"] * 3

# kit: a sample with coverage in the regions of kit a, and one with coverage of neither
with tempfile.TemporaryDirectory() as t:
    beds = {}
    for k, off in (("a", 0), ("b", 1000)):
        beds[k] = f"{t}/{k}.bed"
        with open(beds[k], "w") as f:
            for i in range(200):
                f.write(f"chr20\t{100000 + i * 5000}\t{100000 + i * 5000 + 200}\n")                 # shared
                f.write(f"chr21\t{100000 + i * 5000 + off}\t{100000 + i * 5000 + off + 200}\n")     # own
    m = {k: ik.masks(b) for k, b in beds.items()}
    full = {"like_a": m["a"][0], "shared_only": {c: m["a"][0][c] & m["b"][0][c] for c in ik.CHROMS}}
    ik.covered = lambda bam, ref: full[bam]
    r = ik.infer({"s1": "like_a", "s2": "shared_only"}, beds, "ref")
    assert r["s1"][0] == "a" and r["s2"][0] == "unclear"

    p = f"{t}/samples.tsv"
    with open(p, "w") as f:
        f.write("BAM\tsex\nx/s1.dedup.bam\tfemale\n/abs/s2.bam\t\n")
    d = read_input(p)
    assert d["sample"].tolist() == ["s1", "s2"] and d.sex.tolist() == ["F", ""] and d.call.tolist() == ["yes", "yes"]
    assert d.bam[0] == os.path.join(os.path.realpath(t), "x/s1.dedup.bam") or d.bam[0] == os.path.join(t, "x/s1.dedup.bam")
print("all checks passed")
