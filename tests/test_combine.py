"""Checks of the merge and filter rules. Run: python3 tests/test_combine.py"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from combine_calls import expected_cn, gcnv_min_qs, judge_snv, merge_callers, stitch, tier  # noqa: E402


def call(caller, lo, hi, ok=True, score=100.0):
    return dict(caller=caller, lo=lo, hi=hi, start=lo * 100, end=hi * 100, ok=ok, score=score)


def event(**k):
    d = dict(flags="", noisy_callers="", n_bins=5, gcnv_ok=False, exomedepth_ok=False, cnmops_ok=False, exomedepth_score=20)
    return {**d, **k}


# a het deletion on an autosome is CN 1; a male has one chrX, a female no chrY
assert [expected_cn(*x) for x in (("M", "chr1"), ("M", "chrX"), ("F", "chrX"), ("F", "chrY"))] == [2, 1, 2, 0]
# size dependent gCNV cut-offs
assert (gcnv_min_qs(1, "DEL", 3), gcnv_min_qs(0, "DEL", 3), gcnv_min_qs(3, "DUP", 3)) == (100, 400, 50)
assert (gcnv_min_qs(1, "DEL", 500), gcnv_min_qs(3, "DUP", 500)) == (1000, 400)
# fragments of one event are joined, distant ones are not
assert len(stitch([call("exomedepth", 0, 10), call("exomedepth", 12, 20)])) == 1
assert len(stitch([call("exomedepth", 0, 3), call("exomedepth", 30, 33)])) == 2
# callers that agree become one event, a passing gCNV call anchors it
ev = merge_callers([call("cnmops", 1, 9), call("exomedepth", 0, 10), call("gcnv", 0, 11)])
assert len(ev) == 1 and ev[0][0]["caller"] == "gcnv"
assert len(merge_callers([call("gcnv", 0, 5), call("cnmops", 8, 12)])) == 2
# SNV evidence
assert judge_snv("DEL", 1, 5, 2, 0.5) == "against" and judge_snv("DEL", 1, 0, 4, float("nan")) == "for"
assert judge_snv("DUP", 3, 6, 0, 0.48) == "against" and judge_snv("DUP", 3, 6, 0, 0.34) == "for"
# tiers
two = dict(gcnv_ok=True, exomedepth_ok=True)
assert tier(event(**two)) == "HIGH"
assert tier(event(**two, n_bins=2)) == "MEDIUM"
assert tier(event(exomedepth_ok=True, cnmops_ok=True, flags="NO_GCNV")) == "MEDIUM"
assert tier(event(gcnv_ok=True)) == "MEDIUM" and tier(event(exomedepth_ok=True)) == "LOW"
assert tier(event(**two, flags="SNV_AGAINST")) == "FILTERED"
# a caller that is noisy in this sample gives no support, the other callers still count
assert tier(event(**two, noisy_callers="cnmops")) == "HIGH"
assert tier(event(**two, noisy_callers="exomedepth")) == "MEDIUM"
assert tier(event(exomedepth_ok=True, cnmops_ok=True, noisy_callers="cnmops")) == "LOW"
assert tier(event(**two, flags="GCNV_MANY_RAW")) == "MEDIUM"
assert tier(event(**two, flags="SAMPLE_OUTLIER", noisy_callers="gcnv,cnmops")) == "LOW"
print("all checks passed")
