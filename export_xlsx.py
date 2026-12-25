#!/usr/bin/env python3
"""WORK/results as one workbook. usage: export_xlsx.py WORK"""
import os
import sys

import pandas as pd
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

W = sys.argv[1]


def rd(p):
    return pd.read_csv(p, sep="\t", dtype={"sample": str, "ACMG_class": "Int64"}, low_memory=False)


a = rd(f"{W}/results/cnv_all.tsv")
a.insert(8, "size_kb", ((a.end - a.start) / 1000).round(1))
f = a[a.tier.isin(["HIGH", "MEDIUM"])]
# One- or two-exon deletions rarely reach the callers' cut-offs. These are for review by eye
# and a second method (MLPA, qPCR); they are not calls. Gene panel only: genome-wide this
# adds thousands of rows.
fl = a["flags"].fillna("")
rev = a[(a.panel_gene == "yes") & (a["type"] == "DEL") & (a.n_cds_exons > 0) & (a.tier == "FILTERED")
        & fl.str.contains("NO_CALLER_PASS")
        & ~fl.str.contains("COMMON|HARD_REGION|SNV_AGAINST|SAMPLE_OUTLIER|CONFLICT")
        & (a.exomedepth_score >= 5) & (a.exomedepth_ratio <= 0.65) & (a.families <= 5)
        ].sort_values("exomedepth_score", ascending=False)
sheets = {"HIGH_MEDIUM": f, "panel": f[f.panel_gene == "yes"],
          "panel_LOW": a[(a.panel_gene == "yes") & (a.tier == "LOW")],
          "panel_DEL_review": rev,
          "sample_qc": rd(f"{W}/results/sample_qc.tsv").query("role == 'yes'")}
if not (a.panel_gene == "yes").any():       # no gene panel given
    sheets = {k: v for k, v in sheets.items() if not k.startswith("panel")}
out = f"{W}/results/cnv_results.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as w:
    for n, d in sheets.items():
        d.to_excel(w, sheet_name=n, index=False)
        ws = w.sheets[n]
        ws.freeze_panes = "B2"
        ws.auto_filter.ref = ws.dimensions
        for i, c in enumerate(d.columns, 1):
            ws.cell(1, i).font = Font(bold=True)
            ws.column_dimensions[get_column_letter(i)].width = 40 if c in ("genes", "qc_note", "flags", "exons", "OMIM") else max(10, len(c) + 3)
print(out, {k: len(v) for k, v in sheets.items()})
