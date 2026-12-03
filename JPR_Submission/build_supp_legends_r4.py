# -*- coding: utf-8 -*-
"""
Pipeline: Supplementary Table Legends (R4) and retirement of the superseded CSV set
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Rebuilds the supplementary legends to describe the tables that actually exist, and
    moves the obsolete CSV set out of the upload folder.

    The R3 legends file still described the ORIGINAL (pre-reframe) submission's tables:
    common-genes WJ, Pearson versus Spearman, full pairwise results with Fisher z-test
    statistics and FDR-corrected p-values, gene-level FDR-significant pair counts, and
    bootstrap WJ distributions. Two numbering schemes were coexisting in one folder, so
    the legends did not describe the .docx tables they sat beside, and the new S4 and S5
    would have collided with TableS4_Military_pair_results.csv and
    TableS5_PTSD_Dep_pair_results.csv.

    Those CSVs also support claims the manuscript no longer makes. Methods 2.7 states that
    Fisher's z was not used and that all inference is permutation-based, and Results 3.1
    states that the bootstrap is downward-biased for this index and is not relied upon.
    Uploading tables of Fisher z-tests, FDR-corrected pair p-values and bootstrap intervals
    alongside that text would contradict it. They are moved to a clearly named archive
    folder rather than deleted, and belong in the code repository as intermediate data.

Dependencies: python-docx
Output: Supplementary_Table_Legends.docx
        Supplementary_Tables/_superseded_original_submission/ (moved CSVs)
"""
import os
import sys
import shutil

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches

HERE = os.path.dirname(os.path.abspath(__file__))
TBL = os.path.join(HERE, "Supplementary_Tables")
ARCHIVE = os.path.join(TBL, "_superseded_original_submission")

SUPERSEDED = [
    "TableS1_common_genes_wj.csv",
    "TableS2_pearson_vs_spearman.csv",
    "TableS3_WTC_pair_results.csv",
    "TableS4_Military_pair_results.csv",
    "TableS5_PTSD_Dep_pair_results.csv",
    "TableS6a_WTC_gene_disruption.csv",
    "TableS6b_Military_gene_disruption.csv",
    "TableS6c_PTSD_Dep_gene_disruption.csv",
    "TableS7a_WTC_bootstrap.csv",
    "TableS7b_Military_bootstrap.csv",
    "TableS7c_PTSD_Dep_bootstrap.csv",
]

LEGENDS = [
    ("Table S1.",
     "Sign-flip counts and the within-condition null by magnitude stratum. For each cohort "
     "and minimum absolute correlation threshold: the number of gene pairs in the stratum, "
     "the number whose correlation sign differs between groups, the observed flip rate, the "
     "within-condition permutation null (mean and standard deviation, labels permuted with "
     "group sizes preserved, 1,000 permutations), the excess of the observed rate over the "
     "null mean in percentage points, and the one-sided p-value. Strata containing fewer "
     "than 100 flipped pairs carry no p-value."),
    ("Table S2.",
     "Military-cohort sign inversion before and after cell-type adjustment. Per-stratum "
     "counts and rates on unadjusted expression and after residualizing on the published "
     "Human Protein Atlas blood lineage panel, each against a null computed under the "
     "identical adjustment. Residualization raises the observed and permuted rates "
     "together, so no absolute rate is interpretable alone, and it compresses correlation "
     "magnitude, so the adjusted and unadjusted columns at a given stratum cover different "
     "populations of pairs. Pair counts are therefore given separately for each, and the "
     "interpretable quantity in each column is its own p-value against its own null."),
    ("Table S3.",
     "Cross-cohort reproducibility of per-gene magnitude reorganization. Spearman "
     "correlation of per-gene reorganization profiles between cohorts on the common gene "
     "set, with a gene-label permutation null, before and after cell-type adjustment "
     "with the study-assembled marker panel. "
     "Correlations are at most 0.052, so the magnitude reorganization is "
     "cohort-specific and what replicates across cohorts is the mode of "
     "reorganization, not the identity of the genes involved."),
    ("Table S4.",
     "Leukocyte panels used for cell-type adjustment. The primary adjustment uses the "
     "lineage-enriched classification of the Human Protein Atlas Blood Atlas, whose "
     "per-lineage coverage in the military cohort, selection rule, retrieval date "
     "and source archive checksum are stated; its full gene list is in the analysis "
     "repository. The table lists the 38 marker genes of a second, independently "
     "partitioned panel assembled for this study, with the number of each population's "
     "markers present on that platform (37 in total). That panel is a robustness check for "
     "the directional test and is the panel behind the three-cohort adjusted values in "
     "Table 1 and Supplementary Table S3. It is not validated against sorted-cell data."),
    ("Table S5.",
     "Sensitivity of the military-cohort directional result to the choice of adjustment. "
     "The sign-inversion test repeated under thirteen configurations: the unadjusted "
     "baseline, the published lineage panel, the study-assembled marker panel, six "
     "leave-one-population-out variants of that panel, and four marker-free adjustments "
     "residualizing on the top 1, 2, 5 and 10 principal components of the expression "
     "matrix. Each p cell is the within-condition permutation p-value at that stratum. "
     "Pair and flipped-pair counts are given at minimum absolute r of 0.2 because every "
     "adjustment recomputes the correlations that define the strata, so each row covers a "
     "different population of pairs and only each row's own p-value is interpretable. The "
     "unstratified column is the exception, since every row there covers the same pairs."),
    ("Table S6.",
     "Military-cohort sign inversion on all arrays, with labels permuted by subject. A "
     "sensitivity analysis for the choice of one baseline sample per subject. All 109 "
     "arrays from the 67 service members are used, and the null permutes diagnostic labels "
     "by subject so that both arrays from one person always carry the same label. A second "
     "p-value restricts the null to permutations whose group array counts are within two "
     "of the observed counts."),
]

moved = []
if any(os.path.exists(os.path.join(TBL, f)) for f in SUPERSEDED):
    os.makedirs(ARCHIVE, exist_ok=True)
    for f in SUPERSEDED:
        src = os.path.join(TBL, f)
        if os.path.exists(src):
            shutil.move(src, os.path.join(ARCHIVE, f))
            moved.append(f)
    with open(os.path.join(ARCHIVE, "README.md"), "w", encoding="utf-8") as fh:
        fh.write(
            "# Superseded supplementary tables (original submission, March 2026)\n\n"
            "Moved out of the upload folder on 2026-11-06. These files belong to the "
            "pre-reframe analysis and support claims the manuscript no longer makes:\n\n"
            "- Full pairwise results with Fisher z-test statistics and FDR-corrected "
            "p-values. Methods 2.7 states that Fisher's z was not used, because it is "
            "exact for Pearson but not Spearman, and that all inference is "
            "permutation-based.\n"
            "- Gene-level counts of FDR-significant pairs, from the same superseded "
            "inference.\n"
            "- Bootstrap WJ distributions. Results 3.1 states that a subject-resampling "
            "bootstrap is downward-biased for this index at these sample sizes and is not "
            "relied upon.\n"
            "- Common-genes WJ and Pearson-versus-Spearman comparisons, which the current "
            "manuscript does not cite.\n\n"
            "They also collided with the current numbering: the live supplementary tables "
            "are S1 through S5 as .docx files. These are retained for provenance and "
            "belong in the code repository as intermediate data, not in the submission.\n")

doc = Document()
for s in doc.sections:
    s.top_margin = s.bottom_margin = Inches(1.0)
    s.left_margin = s.right_margin = Inches(1.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(12)

p = doc.add_paragraph()
r = p.add_run("Supplementary Table Legends")
r.bold = True
r.font.size = Pt(13)
p.paragraph_format.space_after = Pt(8)

for label, text in LEGENDS:
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(8)
    p.paragraph_format.line_spacing = 1.5
    rr = p.add_run(label + " ")
    rr.bold = True
    rr.font.name = "Times New Roman"
    rr.font.size = Pt(12)
    rr = p.add_run(text)
    rr.font.name = "Times New Roman"
    rr.font.size = Pt(12)

out = os.path.join(HERE, "Supplementary_Table_Legends.docx")
doc.save(out)
print(f"WROTE Supplementary_Table_Legends.docx ({len(LEGENDS)} legends, S1 to S6)")
if moved:
    print(f"MOVED {len(moved)} superseded CSVs to "
          f"Supplementary_Tables/_superseded_original_submission/")
    for f in moved:
        print(f"   {f}")
else:
    print("No superseded CSVs found to move (already archived).")
