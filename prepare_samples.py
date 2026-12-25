#!/usr/bin/env python3
"""Check the input and write WORK/samples.tsv: sample, kit, sex, family, call, reason, bam, gvcf, qc_note.

Input is a folder with BAM/CRAM files, or a tab-separated table with a header. Only `bam` is needed.
  sample   default: file name up to the first dot
  kit      name from the kit table. Empty: found from the coverage
  sex      F or M. Empty: found from the coverage (see infer_sex.py)
  family   same value for relatives. Empty: treated as unrelated
  call     yes (default), reference (helps the callers, not reported) or no
  gvcf     single-sample VCF or gVCF with its index, for the SNV check. Optional
"""
import argparse
import glob
import os
import re
import subprocess
import sys

import pandas as pd

COLS = ["sample", "kit", "sex", "family", "call", "reason", "bam", "gvcf", "qc_note"]
CHR1 = 248956422            # hg38


def read_input(path):
    if os.path.isdir(path):
        f = sorted(p for x in ("bam", "cram") for p in glob.glob(f"{path}/**/*.{x}", recursive=True))
        if not f:
            sys.exit(f"no BAM or CRAM files in {path}")
        d = pd.DataFrame({"bam": f})
    else:
        d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        d.columns = [c.strip().lower() for c in d.columns]
        if "bam" not in d:
            sys.exit(f"{path}: a tab-separated table with a header and a 'bam' column is needed")
        base = os.path.dirname(os.path.abspath(path))
        for c in {"bam", "gvcf"} & set(d.columns):       # relative paths are relative to the table
            d[c] = [os.path.normpath(os.path.join(base, v.strip())) if v.strip() else "" for v in d[c]]
    d["bam"] = [os.path.abspath(b) for b in d.bam]
    for c in COLS:
        if c not in d:
            d[c] = ""
        d[c] = d[c].str.strip()
    d.loc[d["sample"] == "", "sample"] = [os.path.basename(b).split(".")[0] for b in d.bam[d["sample"] == ""]]
    d.loc[d.call == "", "call"] = "yes"
    d["sex"] = d.sex.str.upper().map({"F": "F", "FEMALE": "F", "XX": "F", "M": "M", "MALE": "M", "XY": "M", "": "", "NA": "NA"})
    return d[COLS]


def check(d):
    """All problems at once, so that the user does not fix them one by one."""
    bad = [f"unknown sex for {s}, use F, M or leave it empty" for s in d["sample"][d.sex.isna()]]
    bad += [f"sample name appears twice: {s}" for s in d["sample"][d["sample"].duplicated()].unique()]
    bad += [f"use only letters, digits, . _ - in sample names: {s!r}" for s in d["sample"] if not re.fullmatch(r"[A-Za-z0-9._-]+", s)]
    bad += [f"call must be yes, reference or no: {s}" for s in d["sample"][~d.call.isin(["yes", "reference", "no"])]]
    for r in d[d.call != "no"].itertuples():
        if re.search(r"\s", r.bam):
            bad.append(f"spaces in the path: {r.bam}")
        elif not os.path.exists(r.bam):
            bad.append(f"file not found: {r.bam}")
        elif not any(os.path.exists(p) for p in (r.bam + ".bai", r.bam + ".crai", re.sub(r"\.bam$", ".bai", r.bam) if r.bam.endswith(".bam") else r.bam + ".crai")):
            bad.append(f"no index, run: samtools index {r.bam}")
        else:
            h = subprocess.run(["samtools", "view", "-H", r.bam], capture_output=True, text=True).stdout
            if not re.search(rf"^@SQ\t.*SN:chr1\t.*LN:{CHR1}\b", h, re.M):
                bad.append(f"not aligned to hg38 with chr names: {r.bam}")
            n = set(re.findall(r"^@RG\t.*?\bSM:([^\t\n]+)", h, re.M))
            if len(n) != 1:
                bad.append(f"the read groups need exactly one sample name (SM), found {len(n)}: {r.bam}")
        if r.gvcf and not os.path.exists(r.gvcf + ".tbi"):
            bad.append(f"VCF or its .tbi index not found: {r.gvcf}")
    if bad:
        sys.exit("\n".join(["Please fix the input:"] + ["  " + b for b in bad[:50]] + ([f"  and {len(bad) - 50} more"] if len(bad) > 50 else [])))


def main():
    ap = argparse.ArgumentParser()
    for a in ("input", "kits", "ref", "work"):
        ap.add_argument("--" + a, required=True)
    ap.add_argument("--min-kit-n", type=int, default=5)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    kits = pd.read_csv(a.kits, sep="\t", dtype=str, keep_default_na=False).set_index("kit")["bed"].to_dict()
    d = read_input(a.input)
    check(d)
    on = d.call != "no"
    wrong = sorted(set(d.kit[on]) - set(kits) - {""})
    if wrong:
        sys.exit(f"kits not in the kit table: {', '.join(wrong)}. Known: {', '.join(kits)}")

    # the same WORK must not mix two sample lists: batches and finished files would no longer fit
    snap = f"{a.work}/input.tsv"
    if os.path.exists(snap) and os.path.exists(f"{a.work}/samples.tsv"):
        if not pd.read_csv(snap, sep="\t", dtype=str, keep_default_na=False).equals(d.reset_index(drop=True)):
            sys.exit(f"{a.work} was made with another sample list. Use a new --out folder.")
        print("sample list unchanged, samples.tsv is kept")
        return

    todo = d[on & (d.kit == "")]
    if len(todo) and len(kits) == 1:
        d.loc[todo.index, "kit"] = next(iter(kits))
        print(f"one BED given, all samples are taken as {next(iter(kits))}")
    elif len(todo):
        from infer_kit import infer
        print(f"finding the kit of {len(todo)} samples ...", flush=True)
        r = infer(dict(zip(todo["sample"], todo.bam)), kits, a.ref, a.jobs)
        rows = []
        for i, s in zip(todo.index, todo["sample"]):
            d.loc[i, "kit"] = r[s][0]
            rows += [dict(sample=s, result=r[s][0], kit=k, covered=round(v[0], 3), margin=round(v[1], 3)) for k, v in r[s][1].items()]
        pd.DataFrame(rows).to_csv(f"{a.work}/kit_check.tsv", sep="\t", index=False)
        un = todo["sample"][d.kit[todo.index] == "unclear"].tolist()
        if un:
            sys.exit(f"the kit of {len(un)} samples is unclear: {', '.join(un[:20])}\nsee {a.work}/kit_check.tsv. "
                     "Give their kit in the sample table, or set call to no.")
    raw = read_input(a.input)
    d.loc[d.sex == "", "sex"] = "NA"
    d.loc[d.family == "", "family"] = "own_" + d["sample"]
    n = d[on].groupby("kit").size()
    small = on & (d.kit.map(n).fillna(0) < a.min_kit_n)
    d.loc[small, "reason"] = f"fewer than {a.min_kit_n} samples with this kit"
    d.loc[small, "call"] = "no"
    d.loc[d.kit == "", "kit"] = "none"
    d.to_csv(f"{a.work}/samples.tsv", sep="\t", index=False)
    raw.to_csv(snap, sep="\t", index=False)
    print(d.groupby(["kit", "call"]).size().to_string())
    if small.any():
        print(f"NOT CALLED, {int(small.sum())} samples: " + ", ".join(d["sample"][small]) + f" (fewer than {a.min_kit_n} with the same kit)")
    if (raw.family[on] == "").all():
        print("no family column: all samples are treated as unrelated. Give the same family to relatives, "
              "otherwise their shared CNVs can be missed.")
    if not (d.call == "yes").any():
        sys.exit("no sample left to call")


if __name__ == "__main__":
    main()
