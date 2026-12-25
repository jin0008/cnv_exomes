#!/usr/bin/env python3
"""Merge ExomeDepth, cn.mops and gCNV calls per sample, flag likely false positives, rank the rest.

Overlap is measured in capture bins, not base pairs, so that a large intron does not decide it.
Output in WORK/results: raw_calls.tsv, cnv_all.tsv (every merged call with its flags),
cnv_filtered.tsv (HIGH and MEDIUM), sample_qc.tsv.
"""
import argparse
import glob
import gzip
import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CALLERS = ["gcnv", "exomedepth", "cnmops"]
MIN_BINS = 3                # fewer bins than this is never HIGH
ED_BF = 10                  # log10 Bayes factor
MAX_FREQ = 0.01             # families carrying the call within the kit
DGV_MIN_N, DGV_FREQ = 500, 0.01
HLA = ("chr6", 29_600_000, 33_200_000)   # read depth follows the HLA type here, not copy number


# ---------------------------------------------------------------- intervals
class Track:
    """Merged intervals per chromosome with a fast covered-bp query."""

    def __init__(self, paths):
        iv = defaultdict(list)
        for p in filter(None, paths):
            op = gzip.open if p.endswith(".gz") else open
            with op(p, "rt") as f:
                for line in f:
                    t = line.split("\t")
                    if len(t) >= 3 and t[1].strip().isdigit():
                        iv[t[0]].append((int(t[1]), int(t[2])))
        self.iv = {}
        for c, v in iv.items():
            v.sort()
            out = [list(v[0])]
            for s, e in v[1:]:
                if s <= out[-1][1]:
                    out[-1][1] = max(out[-1][1], e)
                else:
                    out.append([s, e])
            x = np.array(out)
            self.iv[c] = (x[:, 0], x[:, 1], np.concatenate([[0], np.cumsum(x[:, 1] - x[:, 0])]))

    def _upto(self, c, x):
        s, e, cum = self.iv[c]
        k = np.searchsorted(s, x, side="right") - 1
        kk = np.maximum(k, 0)
        return np.where(k >= 0, cum[kk] + np.clip(x - s[kk], 0, e[kk] - s[kk]), 0)

    def fraction(self, c, starts, ends):
        starts, ends = np.asarray(starts), np.asarray(ends)
        if c not in self.iv:
            return np.zeros(len(starts))
        return (self._upto(c, ends) - self._upto(c, starts)) / np.maximum(ends - starts, 1)


class Bins:
    def __init__(self, path):
        b = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end"])
        self.chr = {c: (g.start.to_numpy(), g.end.to_numpy()) for c, g in b.groupby("chrom")}

    def span(self, c, start, end):
        """Half-open index range of the bins touched by [start, end)."""
        if c not in self.chr:
            return 0, 0
        s, e = self.chr[c]
        return int(np.searchsorted(e, start, side="right")), int(np.searchsorted(s, end, side="left"))


# ---------------------------------------------------------------- readers
def expected_cn(sex, chrom):
    if chrom not in ("chrX", "chrY"):
        return 2
    return {("F", "chrX"): 2, ("M", "chrX"): 1, ("M", "chrY"): 1}.get((sex, chrom), 0)


def called_cn(copies, exp, typ):
    """Whole copies, at least one away from the expected number."""
    return max(round(copies), exp + 1) if typ == "DUP" else max(0, min(round(copies), exp - 1))


def read_nonempty(p, **kw):
    try:
        return pd.read_csv(p, sep="\t", dtype={"sample": str}, **kw)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def read_exomedepth(kitdir, sex):
    for p in glob.glob(f"{kitdir}/exomedepth/*.tsv"):
        for r in read_nonempty(p).rename(columns={"reads.ratio": "ratio"}).itertuples():
            typ = "DEL" if r.type == "deletion" else "DUP"
            ratio = r.ratio
            exp = expected_cn(sex[r.sample], r.chromosome)
            ok = r.BF >= ED_BF and (ratio <= 0.75 if typ == "DEL" else ratio >= 1.25)
            yield (r.sample, "exomedepth", r.chromosome, int(r.start), int(r.end), typ,
                   called_cn(ratio * exp, exp, typ), r.BF, ratio, ok)


def read_cnmops(kitdir, sex):
    for p in glob.glob(f"{kitdir}/cnmops/*.tsv"):
        for r in read_nonempty(p).itertuples():
            cn = int(str(r.CN).replace("CN", ""))
            if cn == 2:
                continue
            exp = expected_cn(sex[r.sample], r.chromosome)
            typ = "DEL" if cn < 2 else "DUP"
            ratio = 2 ** max(float(r.median), -10)
            ok = ratio <= 0.7 if typ == "DEL" else ratio >= 1.3
            # cn.mops scales every group to two copies, males on chrX included
            yield (r.sample, "cnmops", r.chromosome, int(r.start), int(r.end), typ,
                   called_cn(cn * exp / 2, exp, typ), float("nan"), ratio, ok)


def gcnv_min_qs(cn, typ, n):
    """Size dependent QS cut-offs, Babadi et al. 2023 (Nat Genet 55:1589), Table 1."""
    if typ == "DUP":
        return min(400, max(50, 4 * n))
    return min(1000, max(400 if cn == 0 else 100, 10 * n))


def read_gcnv(kitdir, sex):
    for p in glob.glob(f"{kitdir}/gcnv/batch*/segments/*.segments.vcf.gz"):
        s = os.path.basename(p)[:-len(".segments.vcf.gz")]
        with gzip.open(p, "rt") as f:
            for line in f:
                if line[0] == "#":
                    continue
                t = line.rstrip("\n").split("\t")
                d = dict(zip(t[8].split(":"), t[9].split(":")))
                cn, n, qs = int(d["CN"]), int(d["NP"]), float(d["QS"])
                if t[0] in ("chrX", "chrY") and sex[s] == "NA":
                    continue
                exp = expected_cn(sex[s], t[0])
                if cn == exp:
                    continue
                typ = "DEL" if cn < exp else "DUP"
                end = int(re.search(r"END=(\d+)", t[7]).group(1))
                yield (s, "gcnv", t[0], int(t[1]) - 1, end, typ, cn, qs, cn / exp if exp else float("nan"),
                       qs >= gcnv_min_qs(cn, typ, n))


COLS = ["sample", "caller", "chrom", "start", "end", "type", "cn", "score", "ratio", "ok"]


# ---------------------------------------------------------------- merging
def stitch(d):
    """Join same-type pieces of one caller when the gap is at most 20% of the joined length."""
    out = []
    for r in sorted(d, key=lambda r: r["lo"]):
        if out:
            p = out[-1]
            if r["lo"] - p["hi"] <= 0.2 * (r["hi"] - p["lo"]):
                big = p if p["hi"] - p["lo"] >= r["hi"] - r["lo"] else r
                out[-1] = {**big, "lo": p["lo"], "hi": max(p["hi"], r["hi"]), "start": p["start"],
                           "end": max(p["end"], r["end"]), "ok": p["ok"] or r["ok"],
                           "score": np.nanmax([p["score"], r["score"]]) if big["caller"] != "cnmops" else np.nan}
                continue
        out.append(dict(r))
    return out


def shared(a, b):
    return max(0, min(a["hi"], b["hi"]) - max(a["lo"], b["lo"]))


def similar(a, b, small=0.5, large=0.2):
    o = shared(a, b)
    la, lb = a["hi"] - a["lo"], b["hi"] - b["lo"]
    return o >= small * min(la, lb) and o >= large * max(la, lb) and o > 0


def merge_callers(calls):
    """calls: one sample, chromosome and type. The first caller in CALLERS anchors each event."""
    calls = sorted(calls, key=lambda r: (not r["ok"], CALLERS.index(r["caller"])))
    events = []
    for r in calls:
        for ev in events:
            if similar(ev[0], r):
                ev.append(r)
                break
        else:
            events.append([r])
    return events


# ---------------------------------------------------------------- SNV evidence
def snv_evidence(gvcf, chrom, regions):
    """Good heterozygous SNVs, homozygous SNVs and the median minor allele fraction of the hets."""
    import pysam
    het = hom = 0
    maf = []
    with pysam.TabixFile(gvcf) as tb:
        for s, e in regions:
            for line in tb.fetch(chrom, s, e):
                t = line.split("\t")
                alts = [x for x in t[4].split(",") if x != "<NON_REF>"]
                if len(t[3]) != 1 or len(alts) != 1 or len(alts[0]) != 1 or alts[0] in "*.":
                    continue
                d = dict(zip(t[8].split(":"), t[9].split(":")))
                try:
                    ad = [int(x) for x in d["AD"].split(",")[:2]]
                    gq = int(d.get("GQ", 0))
                except (KeyError, ValueError):
                    continue
                if sum(ad) < 10 or gq < 20:
                    continue
                gt = set(re.split(r"[/|]", d["GT"]))
                af = min(ad) / sum(ad)
                if gt == {"0", "1"} and af >= 0.2:
                    het += 1
                    maf.append(af)
                elif gt == {"1"}:
                    hom += 1
    return het, hom, float(np.median(maf)) if maf else float("nan")


def judge_snv(typ, cn, het, hom, maf):
    if typ == "DEL":
        # one stray het can be a mapping error; two or more cannot sit in one remaining copy
        return "against" if het >= 2 and het >= 0.2 * (het + hom) else ("for" if het == 0 and hom >= 3 else "")
    if cn == 3 and het >= 4:
        return "against" if maf >= 0.45 else ("for" if maf <= 0.39 else "")
    return ""


# ---------------------------------------------------------------- annotation
def read_mane(path):
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.split("\t")
            if t[2] == "CDS" and 'tag "MANE Select"' in t[8]:
                rows.append((t[0], int(t[3]) - 1, int(t[4]), re.search(r'gene "([^"]+)"', t[8]).group(1)))
    return {c: g for c, g in pd.DataFrame(rows, columns=["chrom", "start", "end", "gene"]).groupby("chrom")}


def read_dgv(path):
    use = ["chr", "start", "end", "samplesize", "observedgains", "observedlosses"]
    d = pd.read_csv(path, sep="\t", usecols=use, dtype={"chr": str}, low_memory=False).dropna()
    d = d[d.samplesize >= DGV_MIN_N]
    out = {}
    for typ, col in (("DEL", "observedlosses"), ("DUP", "observedgains")):
        x = d[d[col] / d.samplesize >= DGV_FREQ]
        for c, g in x.groupby("chr"):
            out[typ, "chr" + c] = (g.start.to_numpy() - 1, g.end.to_numpy())
    return out


def in_dgv(dgv, typ, c, s, e):
    if (typ, c) not in dgv:
        return False
    a, b = dgv[typ, c]
    o = np.minimum(b, e) - np.maximum(a, s)
    # common variant that covers most of the call and is not vastly larger than it
    return bool(np.any((o >= 0.7 * (e - s)) & (o >= 0.3 * (b - a))))


# ---------------------------------------------------------------- main
def tier(r):
    """HIGH, MEDIUM, LOW or FILTERED. See README for the rules in words."""
    hard = {"COMMON_COHORT", "COMMON_DGV", "SNV_AGAINST", "HARD_REGION", "NO_CALLER_PASS"}
    flags = set(r["flags"].split(";")) - {""}
    if flags & hard:
        return "FILTERED"
    if flags & {"SAMPLE_OUTLIER", "CONFLICT"}:
        return "LOW"
    noisy = set(filter(None, r["noisy_callers"].split(",")))   # these do not count as support
    good = [k for k in CALLERS if r[f"{k}_ok"] and k not in noisy]
    if len(good) >= 2:
        return "HIGH" if r["n_bins"] >= MIN_BINS and not flags & {"NO_GCNV", "GCNV_MANY_RAW"} else "MEDIUM"
    if "GCNV_MANY_RAW" in flags:
        return "LOW"
    strong = ("gcnv" in good and r["n_bins"] >= MIN_BINS) or \
             ("exomedepth" in good and r["exomedepth_score"] >= 50 and r["n_bins"] >= 5)
    return "MEDIUM" if strong else "LOW"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--callers", nargs="+", choices=CALLERS, default=CALLERS, help="callers that were run")
    for x in ("segdup", "mappability", "blacklist", "centromere", "dgv", "mane", "panel"):
        ap.add_argument("--" + x, help="optional, without it this filter or annotation is skipped")
    ap.add_argument("--min-gcnv-n", type=int, default=10)
    ap.add_argument("--min-cnmops-n", type=int, default=6)
    ap.add_argument("--allow-incomplete", action="store_true", help="combine even if a caller has not finished")
    a = ap.parse_args()
    out = f"{a.work}/results"
    os.makedirs(out, exist_ok=True)

    sm = pd.read_csv(f"{a.work}/samples.tsv", sep="\t", keep_default_na=False, dtype=str)
    sm = sm[sm.call != "no"].set_index("sample")
    reported = set(sm.index[sm.call == "yes"])
    sex = sm.sex.to_dict()
    segdup, bad = Track([a.segdup]), Track([a.blacklist, a.centromere])
    mapp = Track([a.mappability]) if a.mappability else None
    dgv, mane = read_dgv(a.dgv) if a.dgv else {}, read_mane(a.mane) if a.mane else {}
    panel_iv = {}
    if a.panel:
        panel = pd.read_csv(a.panel, sep="\t", header=None)
        panel_iv = {c: g[[1, 2]].to_numpy() for c, g in panel.groupby(0)}

    raw_all, events, qc = [], [], []
    for kit, ks in sm.groupby("kit"):
        kd = f"{a.work}/{kit}"
        if not os.path.exists(f"{kd}/bins.bed"):
            continue
        bins = Bins(f"{kd}/bins.bed")
        missing = []
        if "exomedepth" in a.callers:
            missing += [f"ExomeDepth {s}" for s in ks.index if not os.path.exists(f"{kd}/exomedepth/{s}.tsv")]
        if "gcnv" in a.callers and len(ks) >= a.min_gcnv_n:
            missing += [f"gCNV {s}" for s in ks.index if not glob.glob(f"{kd}/gcnv/batch*/segments/{s}.done")]
        if "cnmops" in a.callers and len(ks) >= a.min_cnmops_n and not glob.glob(f"{kd}/cnmops/*.autosome.tsv"):
            missing.append("cn.mops")
        if missing:
            print(f"{kit}: {len(missing)} caller outputs are missing, e.g. {missing[0]}", file=sys.stderr)
            if not a.allow_incomplete:
                sys.exit("finish the callers first, or pass --allow-incomplete")
        raw = pd.DataFrame([r for c, f in zip(CALLERS, (read_gcnv, read_exomedepth, read_cnmops)) if c in a.callers for r in f(kd, sex)], columns=COLS)
        raw = raw[raw["sample"].isin(ks.index) & raw.chrom.isin(CHROMS)]
        if raw.empty:
            print(f"{kit}: no calls found", file=sys.stderr)
            continue
        ran = sorted(raw.caller.unique(), key=CALLERS.index)
        for c in a.callers:
            if c not in ran:
                print(f"{kit}: no {c} calls, the consensus uses {ran}", file=sys.stderr)
        sp = [bins.span(c, s, e) for c, s, e in zip(raw.chrom, raw.start, raw.end)]
        raw["lo"], raw["hi"] = [x[0] for x in sp], [x[1] for x in sp]
        raw = raw[raw.hi > raw.lo]
        raw.insert(0, "kit", kit)
        raw_all.append(raw)

        # sample level: far more calls than the rest of the kit, per caller, on the autosomes
        auto = raw[~raw.chrom.isin(["chrX", "chrY"])]
        outlier = defaultdict(list)
        cnt = {}
        for c in ran:
            n = auto[(auto.caller == c) & auto.ok].groupby("sample").size().reindex(ks.index, fill_value=0)
            cnt[c] = n
            med = n.median()
            mad = max(1.4826 * (n - med).abs().median(), 1, 0.2 * med)
            for s in n.index[n > med + 5 * mad]:
                outlier[s].append(c)
        if "gcnv" in ran:       # Babadi et al. 2023: >200 raw calls, or >35 with QS > 20
            g = auto[auto.caller == "gcnv"]
            n_raw, n20 = g.groupby("sample").size(), g[g.score > 20].groupby("sample").size()
            many = set(n_raw.index[n_raw > 200]) | set(n20.index[n20 > 35])
            if len(many) > len(ks) / 2:     # says something about a small or mixed cohort, not about a sample
                print(f"{kit}: many raw gCNV calls in {len(many)} of {len(ks)} samples, not used to judge samples", file=sys.stderr)
                many = set()
            for s in many:
                outlier[s].append("gcnv_raw")
        cors = {}
        for s in ks.index:
            p = f"{kd}/exomedepth/{s}.stats"
            if os.path.exists(p):
                st = read_nonempty(p)
                if len(st) and (st.part == "autosome").any():
                    cors[s] = float(st.loc[st.part == "autosome", "cor"].iloc[0])
        for s in ks.index:
            qc.append(dict(sample=s, role=ks.call[s], kit=kit, sex=sex[s], **{f"n_{c}": int(cnt[c][s]) for c in ran},
                           exomedepth_ref_cor=cors.get(s), outlier=",".join(outlier.get(s, []))))

        evs = []
        for (s, c), g in raw.groupby(["sample", "chrom"]):
            recs = g.to_dict("records")
            by = {t: [x for cl in CALLERS for x in stitch([r for r in recs if r["type"] == t and r["caller"] == cl])]
                  for t in ("DEL", "DUP")}
            for t in by:
                other = [x for x in by["DUP" if t == "DEL" else "DEL"] if x["ok"]]
                for ev in merge_callers(by[t]):
                    best = {}
                    for r in ev:
                        if r["caller"] not in best or r["hi"] - r["lo"] > best[r["caller"]]["hi"] - best[r["caller"]]["lo"]:
                            best[r["caller"]] = r
                    an = ev[0]
                    e = dict(sample=s, kit=kit, sex=sex[s], chrom=c, start=an["start"], end=an["end"], type=t,
                             cn=an["cn"], n_bins=an["hi"] - an["lo"], lo=an["lo"], hi=an["hi"],
                             outer_start=min(r["start"] for r in ev), outer_end=max(r["end"] for r in ev),
                             callers=",".join(k for k in CALLERS if k in best),
                             n_callers_pass=sum(any(r["ok"] for r in ev if r["caller"] == k) for k in best))
                    for k in CALLERS:
                        e[f"{k}_ok"] = any(r["ok"] for r in ev if r["caller"] == k)
                        e[f"{k}_score"] = best[k]["score"] if k in best else np.nan
                        e[f"{k}_ratio"] = best[k]["ratio"] if k in best else np.nan
                    e["conflict"] = any(shared(an, x) >= 0.5 * (an["hi"] - an["lo"]) for x in other)
                    evs.append(e)

        # carriers: families with a similar passing event of the same type
        fam = ks.family.to_dict()
        n_fam = len(set(fam.values()))
        groups = defaultdict(list)
        for e in evs:
            groups[e["chrom"], e["type"]].append(e)
        for g in groups.values():
            lo, hi = np.array([e["lo"] for e in g]), np.array([e["hi"] for e in g])
            ok = np.array([e["n_callers_pass"] > 0 for e in g])
            fams = np.array([fam[e["sample"]] for e in g])
            for i, e in enumerate(g):
                o = np.minimum(hi, hi[i]) - np.maximum(lo, lo[i])
                m = ok & (o >= 0.5 * (hi - lo)) & (o >= 0.5 * (hi[i] - lo[i]))
                e["families"] = len(set(fams[m]) | {fams[i]})
                e["family_freq"] = e["families"] / n_fam

        evs = [e for e in evs if e["sample"] in reported]    # references only informed the frequency
        for e in evs:
            e["qc_note"] = sm.qc_note[e["sample"]]
            bs, be = bins.chr[e["chrom"]]
            bs, be = bs[e["lo"]:e["hi"]], be[e["lo"]:e["hi"]]
            e["segdup_frac"] = float(np.mean(segdup.fraction(e["chrom"], bs, be) >= 0.5))
            e["lowmap_frac"] = float(np.mean(mapp.fraction(e["chrom"], bs, be) < 0.5)) if mapp else 0.0
            e["bad_frac"] = float(np.mean(bad.fraction(e["chrom"], bs, be) > 0))
            f = []
            if e["n_callers_pass"] == 0:
                f.append("NO_CALLER_PASS")
            # two other families is the least that counts as common, so small kits are not over-filtered
            if e["family_freq"] > MAX_FREQ and e["families"] >= 3:
                f.append("COMMON_COHORT")
            if in_dgv(dgv, e["type"], e["chrom"], e["start"], e["end"]):
                f.append("COMMON_DGV")
            hla = e["chrom"] == HLA[0] and e["start"] < HLA[2] and e["end"] > HLA[1]
            if hla or e["segdup_frac"] >= 0.5 or e["lowmap_frac"] >= 0.5 or e["bad_frac"] >= 0.5:
                f.append("HARD_REGION")
            if e["conflict"]:
                f.append("CONFLICT")
            noisy = [k for k in outlier.get(e["sample"], []) if k in CALLERS]
            e["noisy_callers"] = ",".join(noisy)
            if len(noisy) >= 2:
                f.append("SAMPLE_OUTLIER")
            if "gcnv_raw" in outlier.get(e["sample"], []):
                f.append("GCNV_MANY_RAW")
            if "gcnv" not in ran:
                f.append("NO_GCNV")
            e["snv"] = ""
            gv = sm.gvcf[e["sample"]]
            hemi = expected_cn(e["sex"], e["chrom"]) < 2
            if gv and not hemi and not set(f) & {"NO_CALLER_PASS", "COMMON_COHORT", "HARD_REGION"}:
                het, hom, maf = snv_evidence(gv, e["chrom"], list(zip(bs.tolist(), be.tolist())))
                e.update(snv_het=het, snv_hom=hom, snv_maf=maf, snv=judge_snv(e["type"], e["cn"], het, hom, maf))
                if e["snv"] == "against":
                    f.append("SNV_AGAINST")
            g = mane.get(e["chrom"])
            hit = g[(g.start < e["end"]) & (g.end > e["start"])] if g is not None else []
            e["genes"] = ",".join(dict.fromkeys(hit.gene)) if len(hit) else ""
            e["n_cds_exons"] = len(hit)
            pv = panel_iv.get(e["chrom"])
            e["panel_gene"] = "yes" if pv is not None and np.any((pv[:, 0] < e["end"]) & (pv[:, 1] > e["start"])) else ""
            e["flags"] = ";".join(f)
            e["tier"] = tier(e)
        events += evs

    if not events:
        sys.exit("no calls to combine")
    pd.concat(raw_all).drop(columns=["lo", "hi"]).to_csv(f"{out}/raw_calls.tsv", sep="\t", index=False)
    pd.DataFrame(qc).to_csv(f"{out}/sample_qc.tsv", sep="\t", index=False)
    ev = pd.DataFrame(events).drop(columns=["lo", "hi", "bad_frac", "conflict"])
    for c in ("snv_het", "snv_hom", "snv_maf"):
        if c not in ev:
            ev[c] = np.nan
    first = ["sample", "kit", "sex", "tier", "flags", "chrom", "start", "end", "type", "cn", "n_bins",
             "callers", "n_callers_pass", "genes", "panel_gene"]
    ev = ev[first + [c for c in ev if c not in first]]
    order = {"HIGH": 0, "MEDIUM": 1, "LOW": 2, "FILTERED": 3}
    ev = ev.assign(_t=ev.tier.map(order), _c=ev.chrom.map(CHROMS.index)).sort_values(["_t", "sample", "_c", "start"])
    ev = ev.drop(columns=["_t", "_c"])
    ev.to_csv(f"{out}/cnv_all.tsv", sep="\t", index=False, float_format="%.4g")
    ev[ev.tier.isin(["HIGH", "MEDIUM"])].to_csv(f"{out}/cnv_filtered.tsv", sep="\t", index=False, float_format="%.4g")
    print(ev.groupby(["kit", "tier"]).size().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
