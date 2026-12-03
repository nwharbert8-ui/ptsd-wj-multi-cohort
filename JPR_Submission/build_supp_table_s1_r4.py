# -*- coding: utf-8 -*-
"""
Pipeline: Supplementary Table S1 (revised for R4)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Per-cohort, per-magnitude-stratum sign-flip counts with the within-condition
    permutation null, so the denominators behind Figure 1 are explicit.

    Correction relative to the R3 version of this table: strata containing fewer than 100
    flipped pairs now carry no p-value. In R3 this table reported p = 0.003 for the military
    cohort at minimum absolute r of 0.5, a stratum holding 34,311,015 pairs and 9 flipped
    pairs, and p = 1.000 for strata in the other two cohorts holding zero flipped pairs.
    A rate computed on a handful of events, or on none, cannot support inference regardless
    of how many pairs the stratum contains. An excess column is also added. It is the
    observed rate minus its matched null, and it is descriptive only: the interpretable
    quantity in each row is its p-value against its own null.

Dependencies: python-docx
Input:  ../results/jpr_round2/round2_results_full.json
Output: Supplementary_Tables/Supplementary_Table_S1.docx
"""
import os
import sys
import json

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
SRC = os.path.join(BASE, "results", "jpr_round2", "round2_results_full.json")
OUTDIR = os.path.join(HERE, "Supplementary_Tables")
os.makedirs(OUTDIR, exist_ok=True)

MIN_FLIP_EVENTS = 100
NAMES = {
    "GSE97356": "World Trade Center responders (n = 324)",
    "GSE81761": "Military service members, baseline samples (n = 66)",
    "GSE67663": "PTSD with depression (n = 184)",
}
ORDER = ["GSE97356", "GSE81761", "GSE67663"]

d = json.load(open(SRC))

doc = Document()
for s in doc.sections:
    s.top_margin = s.bottom_margin = Inches(0.8)
    s.left_margin = s.right_margin = Inches(0.7)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(10)

p = doc.add_paragraph()
r = p.add_run("Supplementary Table S1. Sign-flip counts and the within-condition null by "
              "magnitude stratum.")
r.bold = True
r.font.size = Pt(11)

p = doc.add_paragraph()
p.add_run(
    "For each cohort and minimum absolute correlation threshold: the number of gene pairs "
    "in the stratum, the number whose correlation sign differs between groups, the observed "
    "flip rate, the within-condition permutation null (mean and standard deviation, "
    "diagnostic labels permuted with group sizes preserved, 1,000 permutations), the excess "
    "of the observed rate over the null mean in percentage points, and the one-sided "
    "p-value that the observed rate is at or above the null. The excess is descriptive. "
    "Neither the rate nor the excess is comparable across cohorts or adjustments; the "
    "interpretable quantity in each row is its p-value against its own null. A pair whose "
    "correlation is exactly zero in one group is not counted as a reversal, since a "
    "correlation of zero has no direction."
).font.size = Pt(9)

cols = ["Cohort", "min |r|", "N pairs", "N flipped", "Observed %", "Null mean %",
        "Null SD %", "Excess pp", "p"]
n_rows = 1 + sum(len(d[g]["sign_flip_within_condition"]) for g in ORDER if g in d)
tbl = doc.add_table(rows=n_rows, cols=len(cols))
tbl.style = "Light Grid Accent 1"
for j, c in enumerate(cols):
    cell = tbl.rows[0].cells[j]
    cell.text = ""
    rr = cell.paragraphs[0].add_run(c)
    rr.bold = True
    rr.font.size = Pt(9)

withheld = []
ri = 1
for g in ORDER:
    if g not in d:
        continue
    S = d[g]["sign_flip_within_condition"]
    for k, s in enumerate(S):
        n_flip = s.get("n_flip", 0)
        obs = s.get("obs_pvc_pct")
        nullm = s.get("label_null_mean_pct")
        nulls = s.get("label_null_sd_pct")
        pv = s.get("p_obs_ge_null")
        underpowered = n_flip < MIN_FLIP_EVENTS
        if underpowered:
            withheld.append((g, s["min_abs_r"], n_flip, pv))
        excess = ("" if (obs is None or nullm is None) else f"{obs - nullm:+.4f}")
        vals = [
            NAMES[g] if k == 0 else "",
            f"{s['min_abs_r']:.2f}",
            f"{s['n_pairs']:,}",
            f"{n_flip:,}",
            "" if obs is None else f"{obs:.4f}",
            "" if nullm is None else f"{nullm:.4f}",
            "" if nulls is None else f"{nulls:.4f}",
            excess,
            "n/a" if underpowered else ("" if pv is None else f"{pv:.4f}"),
        ]
        for j, v in enumerate(vals):
            cell = tbl.rows[ri].cells[j]
            cell.text = ""
            cell.paragraphs[0].add_run(str(v)).font.size = Pt(9)
        ri += 1

p = doc.add_paragraph()
p.add_run(
    f"n/a denotes a stratum containing fewer than {MIN_FLIP_EVENTS} flipped pairs, where no "
    f"p-value is reported because a rate computed on so few events cannot support inference "
    f"even though the stratum contains many pairs. Interpretation in the main text is "
    f"restricted to strata at or below minimum absolute r of 0.3."
).font.size = Pt(9)

out = os.path.join(OUTDIR, "Supplementary_Table_S1.docx")
doc.save(out)
print("WROTE Supplementary_Table_S1.docx")
print(f"\np-values withheld in {len(withheld)} strata (cohort, min|r|, n_flip, R3 p-value):")
for w in withheld:
    print(f"   {w[0]}  min|r|={w[1]:.2f}  n_flip={w[2]:,}  R3 reported p={w[3]}")
