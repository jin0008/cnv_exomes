#!/usr/bin/env python3
"""Add exons, OMIM, gnomad_af and ACMG_class to the combined calls. One call stays one row.

Changes WORK/results/cnv_all.tsv and cnv_filtered.tsv. A column is only added if its source is given.
  exons       exons of the MANE Select transcript inside the call, "GENE:ex2-5/12" = exons 2 to 5 of 12
  OMIM        OMIM diseases of the genes whose coding part the call touches (AnnotSV)
  gnomad_af   total allele frequency of the matching gnomAD SV, empty = no match
  ACMG_class  1 benign to 5 pathogenic, computed by AnnotSV
"""
import argparse
import gzip
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

import numpy as np
import pandas as pd

from combine_calls import Bins

KEY = ["chrom", "start", "end", "type"]
NEW = ["exons", "OMIM", "gnomad_af", "ACMG_class"]


# ---------------------------------------------------------------- exons
def read_exons(path):
    """gene -> (chrom, [(start, end, exon number)]) for MANE Select."""
    out = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            t = line.split("\t")
            if line[0] == "#" or t[2] != "exon" or 'tag "MANE Select"' not in t[8]:
                continue
            gene = re.search(r'gene "([^"]+)"', t[8]).group(1)
            n = int(re.search(r'exon_number "?(\d+)', t[8]).group(1))
            out.setdefault(gene, (t[0], []))[1].append((int(t[3]) - 1, int(t[4]), n))
    return out


def exon_text(exons, chrom, start, end, genes):
    out = []
    for g in genes:
        c, ex = exons.get(g, ("", []))
        hit = [n for s, e, n in ex if c == chrom and s < end and e > start]
        if hit:
            a, b = min(hit), max(hit)
            out.append(f"{g}:ex{a}{f'-{b}' if b > a else ''}/{len(ex)}")
    return ",".join(out)


# ---------------------------------------------------------------- gnomAD
def read_gnomad(path):
    g = pd.read_csv(path, sep="\t", names=["chrom", "start", "end", "type", "af"])
    return {k: x for k, x in g.groupby(["chrom", "type"])}


def gnomad_af(calls, gnomad, bins):
    """Highest AF among variants of the same type that share at least half of the capture bins, both
    ways. Bins and not bp: the exome only shows the captured part of a variant."""
    af = pd.Series(np.nan, index=calls.index)
    for (c, t), g in calls.groupby(["chrom", "type"]):
        v = gnomad.get((c, t))
        if v is None or c not in bins.chr:
            continue
        s, e = bins.chr[c]
        lo, hi = np.searchsorted(e, v.start.to_numpy(), side="right"), np.searchsorted(s, v.end.to_numpy(), side="left")
        keep = hi > lo
        lo, hi, f = lo[keep], hi[keep], v.af.to_numpy()[keep]
        for r in g.itertuples():
            a, b = bins.span(c, r.start, r.end)
            o = np.minimum(hi, b) - np.maximum(lo, a)
            m = (o > 0) & (o >= 0.5 * (hi - lo)) & (o >= 0.5 * (b - a))
            if m.any():
                af[r.Index] = f[m].max()
    return af


# ---------------------------------------------------------------- AnnotSV
def last_column(d, name):
    """Two OMIM releases in the AnnotSV folder give the same column twice; the newer one comes last."""
    c = [x for x in d.columns if re.fullmatch(re.escape(name) + r"(\.\d+)?", x)]
    if not c:
        sys.exit(f"AnnotSV gave no column {name}")
    return d[c[-1]]


def run_annotsv(annotsv, calls, log):
    """-> per unique call (index = row of calls): OMIM text and ACMG class."""
    exe = f"{annotsv}/bin/AnnotSV"
    if not os.path.exists(exe):
        sys.exit(f"{exe} not found, check ANNOTSV in config.local.sh")
    with tempfile.TemporaryDirectory(dir=os.path.dirname(log)) as tmp:
        # the row number travels in column 5, so nothing depends on how AnnotSV writes positions
        calls[KEY].assign(row=[f"cnv{i}" for i in calls.index]).to_csv(f"{tmp}/in.bed", sep="\t", header=False, index=False)
        with open(log, "w") as f:
            rc = subprocess.run([exe, "-SVinputFile", f"{tmp}/in.bed", "-svtBEDcol", "4", "-samplesidBEDcol", "5",
                                 "-genomeBuild", "GRCh38", "-annotationMode", "both", "-outputDir", tmp,
                                 "-outputFile", "out.tsv"], stdout=f, stderr=subprocess.STDOUT,
                                env={**os.environ, "ANNOTSV": annotsv}).returncode
        if rc or not os.path.exists(f"{tmp}/out.tsv"):
            sys.exit(f"AnnotSV failed, see {log}")
        d = pd.read_csv(f"{tmp}/out.tsv", sep="\t", dtype=str, low_memory=False)
    return parse_annotsv(d)


def parse_annotsv(d):
    d = d.assign(row=d.Samples_ID.str.removeprefix("cnv").astype(int), pheno=last_column(d, "OMIM_phenotype"))
    full = d[d.Annotation_mode == "full"].set_index("row")
    if not full.index.is_unique:
        sys.exit("AnnotSV returned a call twice")
    genes = d[(d.Annotation_mode == "split") & d.pheno.notna() &
              (pd.to_numeric(d.Overlapped_CDS_length, errors="coerce") > 0)]
    omim = defaultdict(list)
    for r in genes.itertuples():
        omim[r.row].append(f"{r.Gene_name}: {r.pheno}")
    return pd.DataFrame({"OMIM": pd.Series({k: " | ".join(dict.fromkeys(v)) for k, v in omim.items()}, dtype=object),
                         "ACMG_class": pd.to_numeric(full.ACMG_class, errors="coerce").astype("Int64")}, index=full.index)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--mane")
    ap.add_argument("--gnomad", help="table made by get_resources.sh gnomad")
    ap.add_argument("--annotsv", help="AnnotSV folder")
    a = ap.parse_args()
    res = f"{a.work}/results"
    # text in, text out: the existing columns must not change
    d = pd.read_csv(f"{res}/cnv_all.tsv", sep="\t", dtype=str, keep_default_na=False)
    d = d.drop(columns=[c for c in NEW if c in d])
    n, pos = len(d), d[KEY].astype({"start": int, "end": int})
    new = {}
    if a.mane:
        ex = read_exons(a.mane)
        new["exons"] = [exon_text(ex, r.chrom, r.start, r.end, g.split(",") if g else [])
                        for r, g in zip(pos.itertuples(), d.genes)]
    if a.annotsv:
        u = pos.drop_duplicates().reset_index(drop=True)
        print(f"AnnotSV: {len(u)} different calls", file=sys.stderr)
        ann = run_annotsv(a.annotsv, u, f"{res}/annotsv.log").reindex(u.index)
        if ann.ACMG_class.isna().any():
            print(f"AnnotSV gave no class for {ann.ACMG_class.isna().sum()} calls", file=sys.stderr)
        m = pos.merge(pd.concat([u, ann], axis=1), on=KEY, how="left", validate="many_to_one")
        new["OMIM"] = m.OMIM.fillna("").to_list()
        new["ACMG_class"] = m.ACMG_class.astype("string").fillna("").to_list()
    if a.gnomad:
        g = read_gnomad(a.gnomad)
        af = pd.concat([gnomad_af(pos[d.kit == k], g, Bins(f"{a.work}/{k}/bins.bed")) for k in d.kit.unique()])
        new["gnomad_af"] = ["" if np.isnan(x) else f"{x:.3g}" for x in af.reindex(d.index)]
    at = d.columns.get_loc("panel_gene") + 1
    for i, c in enumerate(c for c in NEW if c in new):
        d.insert(at + i, c, new[c])
    assert len(d) == n
    d.to_csv(f"{res}/cnv_all.tsv", sep="\t", index=False)
    d[d.tier.isin(["HIGH", "MEDIUM"])].to_csv(f"{res}/cnv_filtered.tsv", sep="\t", index=False)
    print("annotated:", ", ".join(c for c in NEW if c in new) or "nothing, no source given")


if __name__ == "__main__":
    main()
