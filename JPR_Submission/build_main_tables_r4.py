# -*- coding: utf-8 -*-
"""
Pipeline: Table 1, Table 2 and Supplementary Table S3 for JPR R4
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    Builds the two main tables and Supplementary Table S3 from the pipeline result files.

    Until 2026-12-02 these three tables were carried over from the R3 build script, where
    Table 1 held typed numbers. When the military cohort (GSE81761) was corrected from 109
    arrays treated as independent subjects to one baseline sample per subject (27 controls,
    39 PTSD), the typed military row became wrong in every column. All cells are now read
    from the result files through r4_numbers.py, so the tables cannot drift from the
    analysis. This script replaces build_table1_r4.py, which only rewrote the legend.

    Table 1  Per cohort: sample sizes, genes, unsigned weighted Jaccard index with its
             label-permutation p-value, the index after cell-type adjustment with the
             study-assembled panel, and the sign-flip rate at minimum |r| >= 0.2 with its
             within-condition null and p-value.
    Table 2  SIGMAR1-methylation pairs per cohort with per-pair permutation p-values.
    S3       Cross-cohort Spearman correlation of per-gene reorganization profiles.

Dependencies: python-docx
Input:  result files listed in r4_numbers.py
Output: Main_Tables/Table1.docx, Main_Tables/Table2.docx,
        Supplementary_Tables/Supplementary_Table_S3.docx
"""
import os
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r4_numbers as N

os.makedirs(os.path.join(HERE, "Main_Tables"), exist_ok=True)
os.makedirs(os.path.join(HERE, "Supplementary_Tables"), exist_ok=True)

NAMES = {N.WTC: "World Trade Center responders",
         N.MIL: "Military service members (baseline samples)",
         N.COM: "PTSD with depression"}
SHORT = {N.WTC: "WTC", N.MIL: "Military", N.COM: "PTSD with depression"}


def table_doc(path, title, caption, headers, rows, note=None):
    d = Document()
    for s in d.sections:
        s.top_margin = s.bottom_margin = Inches(1.0)
        s.left_margin = s.right_margin = Inches(1.0)
    st = d.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(10)
    p = d.add_paragraph()
    r = p.add_run(title)
    r.bold = True
    r.font.size = Pt(11)
    p = d.add_paragraph()
    p.add_run(caption).font.size = Pt(9)
    t = d.add_table(rows=1 + len(rows), cols=len(headers))
    t.style = "Light Grid Accent 1"
    for j, h in enumerate(headers):
        c = t.rows[0].cells[j]
        c.text = ""
        rr = c.paragraphs[0].add_run(h)
        rr.bold = True
        rr.font.size = Pt(9)
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = t.rows[i + 1].cells[j]
            c.text = ""
            c.paragraphs[0].add_run(str(v)).font.size = Pt(9)
    if note:
        p = d.add_paragraph()
        r = p.add_run(note)
        r.font.size = Pt(8)
        r.italic = True
    d.save(path)
    print("WROTE", os.path.relpath(path, HERE))


def rate(x):
    return f"{x:.4f}" if x < 0.01 else f"{x:.2f}"


# ------------------------------- Table 1 -------------------------------
rows = []
for g in N.ORDER:
    s = N.sf(g, "0.2")
    rows.append([
        NAMES[g], N.N_CTRL[g], N.N_PTSD[g], f"{N.N_GENES[g]:,}",
        f"{N.WJ[g]['wj_unsigned']:.3f}",
        N.p3(N.WJ[g]["perm_p"]),
        f"{N.REV[g]['wj_unsigned_celltype_adj']:.3f}",
        rate(s["obs_pvc_pct"]), rate(s["label_null_mean_pct"]),
        N.p3(s["p_obs_ge_null"]) if N.sf_testable(g, "0.2") else "n/a",
    ])
_hlo, _hhi = N.cfg_p_range("hpa_lineage")
_klo, _khi = N.cfg_p_range("marker_all")
table_doc(
    os.path.join(HERE, "Main_Tables", "Table1.docx"),
    "Table 1. Co-expression architecture and directional change by cohort.",
    "Unsigned weighted Jaccard index (1.0 = identical architectures) with its "
    "label-permutation p-value (1,000 permutations), the same index after cell-type "
    "adjustment with the study-assembled marker panel (Methods 2.5), and the correlation "
    "sign-flip rate at minimum |r| >= 0.2 with its within-condition null mean and p-value "
    "(1,000 permutations). The adjusted index was not separately permutation-tested. The "
    "military cohort is analyzed on one baseline sample per subject.",
    ["Cohort", "n control", "n PTSD", "Genes", "WJ", "WJ perm. p",
     "WJ (cell-type adj.)", "Sign-flip % (|r|>=0.2)", "Null %", "p (obs>=null)"],
    rows,
    f"The index does not differ from its null in two cohorts and is nominally lower in the "
    f"military cohort; that p-value is uncorrected for three cohorts. The sign-flip rate "
    f"exceeds the within-condition null only in the military cohort. That excess is not "
    f"significant under either of two marker-based cell-type adjustments (p = "
    f"{_hlo:.3f} to {_hhi:.3f} and {_klo:.3f} to {_khi:.3f} across strata) and remains "
    f"significant under three of four marker-free adjustments (Sections 3.3 and 3.4; "
    f"Supplementary Tables S2 and S5).")

# ------------------------------- Table 2 -------------------------------
rows = []
for g in N.ORDER:
    for pr in N.FULL[g]["sigmar1_pair_perm"]:
        rows.append([SHORT[g], pr["pair"].replace("SIGMAR1-", "SIGMAR1 / "),
                     f"{pr['r_ctrl']:+.3f}", f"{pr['r_ptsd']:+.3f}",
                     f"{pr['preservation_pct']:.1f}", N.p3(pr["perm_p"])])
table_doc(
    os.path.join(HERE, "Main_Tables", "Table2.docx"),
    "Table 2. SIGMAR1-methylation co-expression by cohort.",
    "For each SIGMAR1-methylation enzyme pair: Spearman correlation in controls and in "
    "PTSD, preservation (ratio of absolute PTSD to absolute control correlation, in "
    "percent), and the per-pair label-permutation p-value for differential co-expression "
    "(1,000 permutations). No pair reaches significance in any cohort.",
    ["Cohort", "Pair", "r control", "r PTSD", "Preservation %", "Perm. p"], rows,
    "The SIGMAR1 / MAT2A correlation is near zero in both groups of the PTSD with "
    "depression cohort, so its preservation ratio there is uninformative. The military "
    "cohort is analyzed on one baseline sample per subject.")

# ------------------------------- Supplementary Table S3 -------------------------------
PAIRNAME = {"WTC_vs_Military": "World Trade Center vs military",
            "WTC_vs_Comorbid": "World Trade Center vs PTSD with depression",
            "Military_vs_Comorbid": "Military vs PTSD with depression"}
rows = []
for grp, lab in [("raw_concordance", "unadjusted"),
                 ("celltype_adjusted_concordance", "cell-type adjusted")]:
    for k, v in N.CC[grp].items():
        rows.append([PAIRNAME.get(k, k.replace("_", " ")), f"{v['spearman']:+.3f}",
                     f"{v['perm_p']:.4f}", lab])
table_doc(
    os.path.join(HERE, "Supplementary_Tables", "Supplementary_Table_S3.docx"),
    "Supplementary Table S3. Cross-cohort reproducibility of per-gene magnitude "
    "reorganization.",
    f"Spearman correlation of per-gene reorganization profiles (mean absolute change in "
    f"correlation magnitude) between cohorts on the common gene set (n = "
    f"{N.CC['n_common']:,}), with a gene-label permutation null, before and after cell-type "
    f"adjustment with the study-assembled marker panel. The largest correlation is "
    f"{max(N.CC_RAW_MAX, N.CC_ADJ_MAX):.3f}. {N.words(N.CC_N_SIG).capitalize()} of the "
    f"{N.words(N.CC_N)} comparisons differ from the gene-label null, which with "
    f"{N.CC['n_common']:,} genes detects very small correlations; none is large enough to "
    f"constitute a shared gene-level signature. The military cohort is analyzed on one "
    f"baseline sample per subject.",
    ["Cohort pair", "Spearman rho", "Perm. p", "Expression"], rows)
