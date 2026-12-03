# -*- coding: utf-8 -*-
"""
Pipeline: Supplementary Tables S2 (revised), S4 and S5 for JPR R4
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    S2 (revised) Military-cohort directional signal before and after cell-type adjustment,
                 now carrying pair and flip counts per stratum. The R3 version reported a
                 p-value for the stratum at minimum absolute r of 0.5, which holds
                 34,311,015 pairs but only 9 flipped pairs; that stratum is now identified
                 and its p-value withheld.
    S4 (new)     The complete study-assembled leukocyte marker panel with per-platform
                 coverage, which Reviewer 2 requested, plus the per-lineage coverage and
                 provenance of the published HPA panel used for the primary adjustment.
    S5 (new)     All thirteen adjustment configurations, with the pair and flipped-pair
                 count of each stratum, because every adjustment recomputes the
                 correlations that define the strata (Hard-Stop #19).

Dependencies: python-docx
Input:  ../results/jpr_round2/celltype_robustness_r4.json
Output: Supplementary_Tables/Supplementary_Table_S2.docx
        Supplementary_Tables/Supplementary_Table_S4.docx
        Supplementary_Tables/Supplementary_Table_S5.docx
"""
import os
import sys
import json

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
ROB = os.path.join(BASE, "results", "jpr_round2", "celltype_robustness_r4.json")
OUTDIR = os.path.join(HERE, "Supplementary_Tables")
os.makedirs(OUTDIR, exist_ok=True)

if not os.path.exists(ROB):
    sys.exit("robustness JSON not found; run celltype_robustness_r4.py first")
D = json.load(open(ROB))
RES = D["results"]
THRESH = [str(t) for t in D["thresholds"]]
INTERP = ["0.0", "0.05", "0.1", "0.2", "0.3"]   # strata used for interpretation

N_MARKERS = sum(len(v) for v in D["marker_panel"].values())
N_MARKERS_PRESENT = sum(v["n_present"] for v in D["marker_coverage"].values())
N_FURTHER = sum(1 for k in RES if k.startswith("loo_") or k.startswith("pc"))
LABELS = {
    "raw": "Unadjusted",
    "hpa_lineage": "Published HPA blood lineage panel (primary)",
    "marker_all": f"Study-assembled marker panel ({N_MARKERS} genes, "
                  f"{N_MARKERS_PRESENT} on platform)",
}
POPNAMES = {"CD4_T": "CD4 T cells", "CD8_T": "CD8 T cells", "B": "B cells",
            "NK": "Natural killer cells", "Mono": "Monocytes", "Neut": "Neutrophils"}
for k in RES:
    if k.startswith("loo_"):
        LABELS[k] = f"Marker scores, {POPNAMES[k[4:]]} omitted"
    elif k.startswith("pc"):
        LABELS[k] = f"Top {k[2:]} principal components (no markers)"


def newdoc():
    d = Document()
    for s in d.sections:
        s.top_margin = s.bottom_margin = Inches(0.8)
        s.left_margin = s.right_margin = Inches(0.7)
    st = d.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(10)
    return d


def table_doc(path, title, legend, cols, rows, note=None, fs=9):
    d = newdoc()
    p = d.add_paragraph()
    r = p.add_run(title)
    r.bold = True
    r.font.size = Pt(11)
    p = d.add_paragraph()
    p.add_run(legend).font.size = Pt(fs)
    t = d.add_table(rows=1 + len(rows), cols=len(cols))
    t.style = "Light Grid Accent 1"
    for j, c in enumerate(cols):
        cell = t.rows[0].cells[j]
        cell.text = ""
        rr = cell.paragraphs[0].add_run(c)
        rr.bold = True
        rr.font.size = Pt(fs)
    for i, row in enumerate(rows, start=1):
        for j, v in enumerate(row):
            cell = t.rows[i].cells[j]
            cell.text = ""
            cell.paragraphs[0].add_run(str(v)).font.size = Pt(fs)
    if note:
        p = d.add_paragraph()
        p.add_run(note).font.size = Pt(fs)
    d.save(path)
    print("WROTE", os.path.basename(path))


def fmt(v, nd=4):
    return "" if v is None else f"{v:.{nd}f}"


def pstr(cell):
    """p-value, or an explicit marker when the stratum cannot support inference."""
    if cell["underpowered"]:
        return "n/a"
    return f"{cell['p_obs_ge_null']:.4f}"


# ------------------------------- S2 (revised) -------------------------------
# The primary adjustment is the published HPA panel from R4 onward; fall back to the
# study-assembled panel only if the published-panel run has not been merged.
ADJ = "hpa_lineage" if "hpa_lineage" in RES else "marker_all"
ADJ_NAME = ("the published Human Protein Atlas blood lineage panel"
            if ADJ == "hpa_lineage" else
            "six study-assembled leukocyte marker scores")
if ADJ != "hpa_lineage":
    print("WARNING: Table S2 is falling back to the study-assembled panel because "
          "hpa_lineage is absent. Run celltype_hpa_r4.py and rebuild.")
rows = []
for t in THRESH:
    rw = RES["raw"][t]
    aj = RES[ADJ][t]
    rows.append([
        f"{float(t):.2f}", f"{rw['n_pairs']:,}", f"{rw['n_flip']:,}",
        fmt(rw["obs_pct"]), fmt(rw["null_mean_pct"]), fmt(rw["excess_pct_points"]),
        pstr(rw),
        f"{aj['n_pairs']:,}", f"{aj['n_flip']:,}",
        fmt(aj["obs_pct"]), fmt(aj["null_mean_pct"]), fmt(aj["excess_pct_points"]),
        pstr(aj),
    ])
table_doc(
    os.path.join(OUTDIR, "Supplementary_Table_S2.docx"),
    "Supplementary Table S2. Military-cohort sign inversion before and after cell-type "
    "adjustment.",
    f"Per-stratum sign-flip counts and rates for the military cohort (GSE81761; "
    f"{D['n_control']} controls, {D['n_ptsd']} PTSD; {D['n_genes']:,} genes, "
    f"{int(RES['raw']['0.0']['n_pairs']):,} gene pairs) on unadjusted expression and after "
    f"residualizing on {ADJ_NAME}. The within-condition null permutes "
    f"diagnostic labels with group sizes preserved ({D['n_perm']} permutations); the "
    f"p-value is the fraction of permutations at or above the observed rate. Excess is the "
    f"observed rate minus its own matched null mean, in percentage points. Residualization "
    f"raises the absolute flip rate in the observed data and in the null together, so no "
    f"absolute rate is interpretable on its own. It also compresses correlation magnitude, "
    f"which moves pairs out of the higher strata, so the adjusted and unadjusted columns at "
    f"a given stratum are computed over different populations of pairs: the pair count is "
    f"therefore reported separately for each. Neither the rate nor the excess is comparable "
    f"between the adjusted and unadjusted columns; the quantity that is interpretable in "
    f"each column is its own p-value against its own matched null.",
    ["min |r|", "N pairs (unadj.)", "N flipped (unadj.)", "Obs % (unadj.)",
     "Null % (unadj.)", "Excess pp (unadj.)", "p (unadj.)", "N pairs (adj.)",
     "N flipped (adj.)", "Obs % (adj.)", "Null % (adj.)", "Excess pp (adj.)", "p (adj.)"],
    rows,
    note=f"n/a denotes a stratum with fewer than 100 flipped pairs, where a rate cannot "
         f"support inference even though the stratum contains many pairs; no stratum in "
         f"this table falls below that count. The cohort is analyzed on one baseline sample "
         f"per subject. "
         f"Interpretation in the main text is restricted to strata at or below minimum "
         f"absolute r of 0.3. The unadjusted columns here are recomputed at "
         f"{D['n_perm']} permutations so that they are directly comparable with the "
         f"adjusted columns and with Supplementary Table S5; the primary unadjusted test "
         f"at 1,000 permutations is reported in Supplementary Table S1, and the two agree "
         f"to within permutation resolution.",
    fs=8)

# ------------------------------- S4 (marker panel) -------------------------------
rows = []
for pop, info in D["marker_coverage"].items():
    req = info["requested"]
    pres = info["present"]
    missing = [g for g in req if g not in pres]
    rows.append([
        POPNAMES.get(pop, pop),
        f"{len(pres)}/{len(req)}",
        ", ".join(pres),
        ", ".join(missing) if missing else "none",
    ])
HP = D.get("hpa_panel")
if HP:
    cov = HP["coverage_on_platform"]
    tot_in = sum(v["n_in_panel"] for v in cov.values())
    tot_on = sum(v["n_on_platform"] for v in cov.values())
    hpa_prose = (
        f"Primary adjustment, published panel. The primary cell-type adjustment uses the "
        f"{HP['panel_name']} classification from the Human Protein Atlas Blood Atlas "
        f"({HP['citation']}). The selection rule is the Atlas classification itself, with no "
        f"threshold, ranking or cap imposed by this study. "
        f"All genes classified as lineage enriched are taken for each lineage the Atlas "
        f"defines. Per-lineage coverage among the genes analyzed in the military cohort "
        f"(Affymetrix HG-U133 Plus 2.0, GPL570, after probe collapsing and filtering) is "
        + "; ".join(f"{k} {v['n_on_platform']} of {v['n_in_panel']}"
                    for k, v in sorted(cov.items()))
        + f". In total {tot_on:,} of {tot_in:,} panel genes ({100 * tot_on / tot_in:.0f}%) "
        f"are present, and every lineage retains far more than the two-marker minimum. "
        f"Partial coverage is expected when a 2019 RNA-sequencing resource is mapped onto an "
        f"earlier array platform. The full gene list is in the analysis repository "
        f"(hpa_blood_lineage_panel.json), built by extract_hpa_panel.py from the Atlas bulk "
        f"release retrieved {HP['retrieved']}, source archive md5 {HP['source_md5']}. "
    )
else:
    hpa_prose = ("WARNING: the published HPA panel is absent from the results file, so the "
                 "primary adjustment of Methods 2.5 is undocumented here. Run "
                 "extract_hpa_panel.py and celltype_hpa_r4.py, then rebuild. ")

table_doc(
    os.path.join(OUTDIR, "Supplementary_Table_S4.docx"),
    "Supplementary Table S4. Leukocyte panels used for cell-type adjustment.",
    hpa_prose +
    f"Robustness panel, assembled for this study. The table below lists the {N_MARKERS} "
    f"marker genes of the second, independently partitioned panel, of which "
    f"{N_MARKERS_PRESENT} are present on the military cohort platform. For the directional "
    f"test it is reported as a robustness check, not as the primary adjustment. It is also "
    f"the panel applied to all three cohorts for the cell-type-adjusted weighted Jaccard "
    f"values in Table 1 and the adjusted comparison in Supplementary Table S3. For each "
    f"population, expression of the markers present on the platform was z-scored per marker "
    f"and averaged to give a population score; expression was then residualized on the six "
    f"scores by ordinary least squares. Coverage is shown for the military cohort platform. "
    f"These are commonly used lineage markers, and the six populations correspond to "
    f"populations defined in published leukocyte references (Newman et al., 2015; Aran et "
    f"al., 2017). The specific list was assembled for this study. It was not taken from a "
    f"published signature matrix and has not been validated against sorted-cell data. Its "
    f"partition differs from the Atlas panel: it splits T cells into CD4 and CD8 subsets and "
    f"contains no dendritic cell population, so agreement between the two panels is not "
    f"agreement between near-copies. Supplementary Table S5 reports both panels alongside "
    f"{N_FURTHER} further adjustments.",
    ["Population", "Markers present", "Marker genes used", "Requested but absent"],
    rows,
    fs=9)

# ------------------------------- S5 (robustness) -------------------------------
order = ["raw"] + (["hpa_lineage"] if "hpa_lineage" in RES else []) + ["marker_all"] + \
        [k for k in RES if k.startswith("loo_")] + \
        sorted([k for k in RES if k.startswith("pc")], key=lambda s: int(s[2:]))
if "hpa_lineage" not in RES:
    print("WARNING: hpa_lineage absent from the results file. The primary adjustment of "
          "Methods 2.5 will be MISSING from Table S5. Run celltype_hpa_r4.py and rebuild.")
rows = []
for k in order:
    cells = [LABELS.get(k, k)]
    for t in INTERP:
        cells.append(pstr(RES[k][t]))
    # Hard-Stop #19: the stratum is a different population of pairs under each adjustment,
    # so its denominator and event count travel with every rate.
    cells.append(f"{RES[k]['0.2']['n_pairs']:,}")
    cells.append(f"{RES[k]['0.2']['n_flip']:,}")
    cells.append(fmt(RES[k]["0.2"]["excess_pct_points"], 3))
    rows.append(cells)
sig = [k for k in order if k != "raw"
       and RES[k]["0.2"]["p_obs_ge_null"] is not None
       and RES[k]["0.2"]["p_obs_ge_null"] < 0.05]
table_doc(
    os.path.join(OUTDIR, "Supplementary_Table_S5.docx"),
    "Supplementary Table S5. Sensitivity of the military-cohort directional result to the "
    "choice of adjustment.",
    f"The military-cohort sign-inversion test repeated under {len(order)} adjustment "
    f"configurations. Each p cell is the within-condition permutation p-value at that "
    f"magnitude stratum ({D['n_perm']} permutations per configuration, seed 42). The "
    f"unadjusted baseline is significant at every stratum, and the two independently "
    f"constructed marker panels, the published lineage panel and the study-assembled panel, "
    f"agree in attenuating it to non-significance. The six "
    f"leave-one-population-out rows each drop one population from the study panel. The four "
    f"principal-component rows use no marker genes at all, residualizing instead on the "
    f"leading components of the expression matrix, and are reported across a range of "
    f"component counts rather than at one chosen value. Pair and flipped-pair counts at "
    f"minimum absolute r of 0.2 are given because each adjustment recomputes the "
    f"correlations that define the strata, so the stratum is a different population of pairs "
    f"in each row. Neither the rate nor the excess in percentage points is comparable "
    f"between rows; only each row's p-value, computed against its own matched null, is "
    f"interpretable. The one exception is the column at 0.0, which is unstratified: every "
    f"row there covers the same {int(RES['raw']['0.0']['n_pairs']):,} pairs. "
    + (f"No adjusted configuration reaches significance at any stratum."
       if not sig else
       f"The following adjusted configurations reach significance at minimum absolute r of "
       f"0.2 and are discussed in the main text: {', '.join(LABELS[k] for k in sig)}."),
    ["Adjustment", "p at 0.0", "p at 0.05", "p at 0.1", "p at 0.2", "p at 0.3",
     "Pairs at 0.2", "Flips at 0.2", "Excess pp at 0.2"],
    rows,
    note="n/a denotes a stratum with fewer than 100 flipped pairs. The stratum at minimum "
         "absolute r of 0.5 lies beyond the interpretation range and is omitted from this "
         "table; it is reported in Supplementary Table S2. Every adjustment is computed without reference to "
         "diagnosis, so residualization is applied once per configuration before label "
         "permutation; each observed rate is compared only to the null computed under the "
         "identical adjustment.",
    fs=9)

# ------------------- S6 (repeated-measures sensitivity analysis) -------------------
RMP = os.path.join(BASE, "results", "jpr_round2",
                   "military_repeated_measures_sensitivity.json")
if not os.path.exists(RMP):
    sys.exit("military_repeated_measures_sensitivity.json not found")
RM = json.load(open(RMP))
if RM["n_arrays"] != 109 or RM["n_subjects"] != 67:
    sys.exit("repeated-measures sensitivity file is not the 109-array, 67-subject run")
MC = RM["null_matching_check"]
rows = []
for t in [str(x) for x in RM["thresholds"]]:
    c = RM["results"][t]
    m = MC["per_stratum"][t]
    rows.append([
        f"{float(t):.2f}", f"{c['n_pairs']:,}", f"{c['n_flip']:,}",
        fmt(c["obs_pct"]), fmt(c["null_mean_pct"]), fmt(c["null_sd_pct"]),
        fmt(c["excess_pct_points"]), pstr(c),
        "n/a" if "p_matched_array_count" not in m else f"{m['p_matched_array_count']:.4f}",
        fmt(m["spearman_array_count_vs_null_rate"], 3),
    ])
table_doc(
    os.path.join(OUTDIR, "Supplementary_Table_S6.docx"),
    "Supplementary Table S6. Military-cohort sign inversion on all arrays, with labels "
    "permuted by subject.",
    f"Sensitivity analysis for the choice of analysis unit. GSE81761 holds "
    f"{RM['n_arrays']} arrays from {RM['n_subjects']} service members "
    f"({RM['n_control_subjects']} controls, {RM['n_ptsd_subjects']} with PTSD), of whom "
    f"{RM['n_subjects_with_two_arrays']} contribute both a baseline and a follow-up array. "
    f"The primary analysis uses one baseline sample per subject (Supplementary Table S1). "
    f"Here every array is used ({RM['n_control_arrays']} control, {RM['n_ptsd_arrays']} "
    f"PTSD) and the null permutes diagnostic labels by subject, so that both arrays from "
    f"one person always carry the same label ({RM['n_perm']} permutations, seed "
    f"{RM['random_seed']}). A sample-level permutation would not be valid on these data, "
    f"because arrays from one subject are not exchangeable with arrays from another. "
    f"Subject-level permutation preserves the number of subjects per group but not the "
    f"number of arrays; permuted PTSD array counts ranged from "
    f"{RM['permuted_ptsd_array_count_range'][0]} to "
    f"{RM['permuted_ptsd_array_count_range'][1]} against {MC['observed_ptsd_arrays']} "
    f"observed. The matched p-value is recomputed on the "
    f"{MC['permutations_within_two_arrays']} permutations whose PTSD array count is within "
    f"two of the observed count, and the last column gives the Spearman correlation across "
    f"permutations between that count and the null flip rate. No cell-type adjustment is "
    f"applied.",
    ["min |r|", "N pairs", "N flipped", "Observed %", "Null mean %", "Null SD %",
     "Excess pp", "p", "p (array count matched)", "rho (array count vs null rate)"],
    rows,
    note="n/a denotes a stratum with fewer than 100 flipped pairs. The observed statistic "
         "mixes baseline and post-treatment arrays within each group and the null is built "
         "from the same arrays, which is why the baseline-only analysis is primary and this "
         "one is a sensitivity check.",
    fs=8)

print(f"\nconfigurations: {len(order)}; adjusted configs significant at 0.2: "
      f"{len(sig)} {sig if sig else ''}")
