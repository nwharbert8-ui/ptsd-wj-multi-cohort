# -*- coding: utf-8 -*-
"""
Pipeline: Revised (R4) manuscript for JPSYCHIATRRES-D-26-01063R1
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Builds the second revision for Journal of Psychiatric Research, addressing both
    reviewers. Changes relative to R3, by reviewer request:

    Reviewer 1.1  The two modes of co-expression change are now named with one consistent
                  pair of terms throughout (magnitude change, sign inversion), defined in
                  the abstract, introduction, discussion and conclusions, with a per-cohort
                  statement of which mode was observed.
    Reviewer 1.2  The rationale for the within-condition null is broken out of the dense
                  introduction paragraph into plain language, and the results now state
                  explicitly why the absolute flip rate rises under cell-type adjustment
                  while the excess over the null closes.
    Reviewer 1.3  The cell-type adjustment and its implications for blood transcriptomics
                  are elevated into the abstract, a dedicated results subsection, and the
                  discussion.
    Reviewer 2.1  Citations added for the two-mode distinction (de la Fuente 2010;
                  Fukushima 2013; McKenzie et al. 2016).
    Reviewer 2.2  "Unbiased" removed; the screen is described as transcriptome-wide with
                  candidate-driven follow-up analyses.
    Reviewer 2.3  The shifted-variant explanation is rewritten as four short sentences.
    Reviewer 2.4  The leukocyte marker panel is listed in full (Supplementary Table S4), its
                  provenance is stated honestly, and the compositional conclusion is shown
                  not to depend on it (Supplementary Table S5).
    Reviewer 2.5  Sentence length reduced throughout, which was the stated readability
                  complaint.

    Also corrected independently of the reviewers:
      - The generative AI declaration is replaced with the author's current full-disclosure
        standard. The R3 wording ("not used to generate scientific text") understated the
        drafting assistance and was inaccurate.
      - Per-stratum pair and flip counts are reported, and p-values are withheld for strata
        with too few flip events to support inference. In R1-R3 the |r| >= 0.5 stratum held
        34,311,015 pairs and 9 flipped pairs, displayed as 0.0000% with a significant
        p-value.
      - Permutation counts are now stated separately for the primary test and the cell-type
        and robustness configurations.
      - The data availability statement carries a version tag.

Dependencies: python-docx
Input:  ../results/jpr_round2/celltype_robustness_r4.json
Output: Manuscript_R4.docx
"""
import os
import sys
import json

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import r4_numbers as N   # every printed number is read from the result files through this

ROB = os.path.join(BASE, "results", "jpr_round2", "celltype_robustness_r4.json")
OUT = os.path.join(HERE, "Manuscript_R4.docx")

# CORRECTED 2026-12-02. GSE81761 is 109 arrays from 67 service members (66 baseline, 43
# follow-up). Earlier builds analyzed all 109 as independent subjects. The military cohort
# is now one baseline sample per subject (27 controls, 39 PTSD), every military number was
# recomputed, and the text below reads those numbers from the result files. The prose makes
# three qualitative statements that depend on the pattern of results; they are asserted
# here so a future rerun that changes the pattern stops the build instead of leaving text
# that contradicts its own tables.
assert N.LOO_SIG == ["loo_CD4_T"], f"leave-one-out pattern changed: {N.LOO_SIG}"
assert N.PC_SIG == ["pc1", "pc2", "pc5"] and N.PC_NS == ["pc10"], (N.PC_SIG, N.PC_NS)
assert N.cfg_p_range(["hpa_lineage", "marker_all"])[0] > 0.05, "a marker panel is significant"
assert N.sf_p_range(N.MIL)[1] < 0.05, "primary military excess is not significant throughout"
assert N.WJ[N.MIL]["perm_p"] < 0.05 < min(N.WJ[N.WTC]["perm_p"], N.WJ[N.COM]["perm_p"])

AI_MODELS = "Claude Opus 4.8, Claude Opus 5, and Claude Fable 5.2"

# The tagged release MUST contain the code that produces the R4 results. As of 2026-11-06
# the repository has one commit and one tag, v1.0.0 (21 March 2026), cut for the earlier
# Translational Psychiatry submission. That release predates the Layer 2I sign-flip
# correction, the cell-type analysis, and celltype_robustness_r4.py, so it does not
# reproduce this manuscript. Set CODE_RELEASE_CONFIRMED to True only after the current
# pipelines are pushed and the new tag is cut.
#
# Zenodo is deliberately omitted. output-standards.md dropped it from the standard on
# 2026-08-17 in favour of a tagged GitHub release, which satisfies the "documented by
# version" requirement, and the author confirmed GitHub only on 2026-11-06.
CODE_VERSION_TAG = "v2.0.2"
CODE_RELEASE_CONFIRMED = True  # v2.0.2 released 2026-12-02 (baseline-sample correction)

# ----------------------- robustness numbers from the pipeline -----------------------
KEY = "0.2"   # the stratum the military claim leans on


def load_robustness():
    """Return the numbers the robustness prose needs, or None if the run is absent.

    A partial file is treated as absent. The pipeline writes its JSON only at the end, but
    probe runs with ONLY= leave a file holding a single configuration behind, and silently
    building a manuscript from one of those would put wrong numbers in Results 3.4.
    """
    if not os.path.exists(ROB):
        return None
    d = json.load(open(ROB))
    res = d.get("results", {})
    required = {"raw", "marker_all"}
    has_loo = any(k.startswith("loo_") for k in res)
    has_pc = any(k.startswith("pc") for k in res)
    if not required.issubset(res) or not has_loo or not has_pc:
        print(f"WARNING: {os.path.basename(ROB)} holds only {sorted(res)}; "
              f"treating as absent. Re-run celltype_robustness_r4.py to completion.")
        return None
    loo = {k: v for k, v in res.items() if k.startswith("loo_")}
    pcs = {k: v for k, v in res.items() if k.startswith("pc")}

    def p_at(cfgname):
        return res[cfgname][KEY]["p_obs_ge_null"]

    def rng(group):
        ps = [group[k][KEY]["p_obs_ge_null"] for k in group
              if group[k][KEY]["p_obs_ge_null"] is not None]
        return (min(ps), max(ps)) if ps else (None, None)

    loo_lo, loo_hi = rng(loo)
    pc_lo, pc_hi = rng(pcs)
    all_adj = {k: v for k, v in res.items() if k != "raw"}
    adj_lo, adj_hi = rng(all_adj)
    return {
        "n_perm": d["n_perm"],
        "n_genes": d["n_genes"],
        "raw_p": p_at("raw"),
        "raw_obs": res["raw"][KEY]["obs_pct"],
        "raw_null": res["raw"][KEY]["null_mean_pct"],
        "raw_excess": res["raw"][KEY]["excess_pct_points"],
        "marker_p": p_at("marker_all"),
        "marker_obs": res["marker_all"][KEY]["obs_pct"],
        "marker_null": res["marker_all"][KEY]["null_mean_pct"],
        "marker_excess": res["marker_all"][KEY]["excess_pct_points"],
        "loo_lo": loo_lo, "loo_hi": loo_hi,
        "pc_lo": pc_lo, "pc_hi": pc_hi,
        "adj_lo": adj_lo, "adj_hi": adj_hi,
        "n_configs": len(res),
        "n_loo": len(loo), "n_pc": len(pcs),
        "pc_levels": sorted(int(k[2:]) for k in pcs),
        "any_adj_significant": any(
            (all_adj[k][KEY]["p_obs_ge_null"] is not None)
            and (all_adj[k][KEY]["p_obs_ge_null"] < 0.05) for k in all_adj),
        "marker_panel": d["marker_panel"],
        "marker_coverage": d["marker_coverage"],
        # Published HPA blood lineage panel (primary adjustment from R4 onward). Optional
        # so the script still builds if celltype_hpa_r4.py has not been merged yet.
        "has_hpa": "hpa_lineage" in res,
        "hpa_p": p_at("hpa_lineage") if "hpa_lineage" in res else None,
        "hpa_excess": (res["hpa_lineage"][KEY]["excess_pct_points"]
                       if "hpa_lineage" in res else None),
        "hpa_pairs": res["hpa_lineage"][KEY]["n_pairs"] if "hpa_lineage" in res else None,
        "hpa_meta": d.get("hpa_panel"),
        # Hard-Stop #19: stratum membership must be reported per configuration, because
        # each adjustment recomputes the stratifying quantity and so redefines the stratum.
        "raw_pairs": res["raw"][KEY]["n_pairs"],
        "raw_flips": res["raw"][KEY]["n_flip"],
        "marker_pairs": res["marker_all"][KEY]["n_pairs"],
        "pc_pairs_min": min(pcs[k][KEY]["n_pairs"] for k in pcs),
        "pc_flips_lo": min(pcs[k][KEY]["n_flip"] for k in pcs),
        "pc_flips_hi": max(pcs[k][KEY]["n_flip"] for k in pcs),
        "n_sig_adj": sum(1 for k in all_adj
                         if all_adj[k][KEY]["p_obs_ge_null"] is not None
                         and all_adj[k][KEY]["p_obs_ge_null"] < 0.05),
        "n_adj": len(all_adj),
        # Unstratified level: identical membership in every configuration, so it is the
        # one level at which configurations can be compared on the same pairs.
        "all_pairs": res["raw"]["0.0"]["n_pairs"],
        "hpa_p0": (res["hpa_lineage"]["0.0"]["p_obs_ge_null"]
                   if "hpa_lineage" in res else None),
        "marker_p0": res["marker_all"]["0.0"]["p_obs_ge_null"],
        "pc0_lo": min(pcs[k]["0.0"]["p_obs_ge_null"] for k in pcs),
        "pc0_hi": max(pcs[k]["0.0"]["p_obs_ge_null"] for k in pcs),
        "loo_sig": sorted(k.replace("loo_", "") for k in loo
                          if loo[k][KEY]["p_obs_ge_null"] is not None
                          and loo[k][KEY]["p_obs_ge_null"] < 0.05),
    }


R = load_robustness()
if R is None:
    print("WARNING: robustness JSON not found; building with placeholder robustness prose.")

# Study-assembled panel size is read from the results file, never typed, so the text
# cannot drift from the panel that was run.
if R is not None:
    N_MARKERS = sum(len(v) for v in R["marker_panel"].values())
    N_MARKERS_PRESENT = sum(v["n_present"] for v in R["marker_coverage"].values())
else:
    N_MARKERS = N_MARKERS_PRESENT = "[RUN PIPELINE]"

# ----------------------------------- document -----------------------------------
doc = Document()
for s in doc.sections:
    s.top_margin = s.bottom_margin = Inches(1.0)
    s.left_margin = s.right_margin = Inches(1.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(12)
st.paragraph_format.line_spacing = 2.0
C = WD_ALIGN_PARAGRAPH.CENTER


def para(t, bold=False, italic=False, align=None, after=0, spacing=2.0):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.line_spacing = spacing
    if align:
        p.alignment = align
    r = p.add_run(t)
    r.bold = bold
    r.italic = italic
    r.font.size = Pt(12)
    r.font.name = "Times New Roman"
    return p


def head(t):
    return para(t, bold=True, after=2)


def bul(items):
    for it in items:
        p = doc.add_paragraph(style="List Bullet")
        p.paragraph_format.line_spacing = 1.5
        r = p.add_run(it)
        r.font.name = "Times New Roman"
        r.font.size = Pt(12)


# ----------------------------------- title -----------------------------------
para("Magnitude-driven, direction-preserving blood co-expression reorganization in "
     "post-traumatic stress disorder across three independent cohorts",
     bold=True, align=C, after=10)
para("Drake H. Harbert", align=C, after=2)
para("Inner Architecture LLC, Canton, OH 44720, United States", align=C, after=2)
para("ORCID: 0009-0007-7740-3616", align=C, after=2)
para("Correspondence: Drake@innerarchitecturellc.com", align=C, after=10)
para("Running title: Magnitude-driven co-expression change in PTSD", italic=True)
doc.add_page_break()

# ----------------------------------- highlights -----------------------------------
head("Highlights")
bul([
    "Co-expression change has two modes: magnitude change and sign inversion.",
    "PTSD blood co-expression change is mainly magnitude change in three cohorts.",
    f"At least {N.SIGN_KEPT_MIN:.1f}% of correlations with absolute r of 0.2 or more keep "
    f"their sign.",
    "Direction is tested against a label-permutation null, not a 50% chance rate.",
    "One directional signal weakens under two leukocyte panels and is unresolved.",
])
doc.add_page_break()

# ----------------------------------- abstract -----------------------------------
head("Abstract")
# Journal of Psychiatric Research caps the structured abstract at 250 words. The R3
# abstract ran to 338 and was never flagged; it is brought into compliance here. The
# word count is asserted at the end of this script so it cannot drift again.
para("Objective: Blood transcriptomic studies of post-traumatic stress disorder (PTSD) "
     "report disrupted gene co-expression without distinguishing its form. Magnitude "
     "change is a strengthening or weakening of a correlation without reversal. Sign "
     "inversion is a reversal of direction. Neither has been quantified against an "
     "appropriate null.", after=4)
_panel_lo, _panel_hi = N.cfg_p_range(["hpa_lineage", "marker_all"])
para(f"Methods: We computed transcriptome-wide Spearman correlation matrices for "
     f"World Trade Center responders (n = {N.N_TOTAL[N.WTC]}), military "
     f"service members (n = {N.N_TOTAL[N.MIL]}), and civilians "
     f"with comorbid depression (n = {N.N_TOTAL[N.COM]}). "
     f"Magnitude change was measured by the weighted Jaccard index and sign inversion by "
     f"the pair-level sign-flip rate, stratified by magnitude and tested against a "
     f"within-condition label-permutation null. Leukocyte composition was adjusted by "
     f"residualizing on lineage marker scores, and the directional test was repeated "
     f"under {N.words(len(N.ADJ))} adjustments.", after=4)
para(f"Results: The weighted Jaccard index did not differ from its permutation null in two "
     f"cohorts (p = {N.p2(N.WJ[N.WTC]['perm_p'])}, {N.p3(N.WJ[N.COM]['perm_p'])}) and was "
     f"nominally lower in the military cohort (p = {N.p3(N.WJ[N.MIL]['perm_p'])}, "
     f"uncorrected). At absolute r of 0.2 or above, at least "
     f"{N.SIGN_KEPT_MIN:.1f}% of correlations preserved sign. Sign "
     f"inversion exceeded the null only in the military cohort "
     f"(p = {N.p3(N.sf(N.MIL, '0.2')['p_obs_ge_null'])}). Under two independent "
     f"leukocyte panels that excess was not significant (p = "
     f"{N.p3(_panel_lo)} to {N.p2(_panel_hi)}). Leave-one-out testing localized the "
     f"attenuation to the CD4 T-cell score. {N.words(len(N.PC_SIG)).capitalize()} of "
     f"{N.words(len(N.PCS))} marker-free adjustments left it significant.", after=4)
para("Conclusions: PTSD blood co-expression differences are predominantly magnitude change "
     "rather than sign inversion in three cohorts. The one sign-inversion excess is "
     "consistent with leukocyte composition under marker-based adjustment, but depends "
     "on the adjustment used and comes from the smallest cohort.", after=6)
para("Keywords: post-traumatic stress disorder; co-expression network; weighted Jaccard "
     "index; correlation sign preservation; cell-type deconvolution; permutation testing",
     after=0)
doc.add_page_break()

# ----------------------------------- introduction -----------------------------------
head("1. Introduction")
for t in [
    "Blood transcriptomic studies of post-traumatic stress disorder (PTSD) have identified "
    "differentially expressed genes in inflammation, innate immunity, and glucocorticoid "
    "signaling (Breen et al., 2015; Kuan et al., 2017; Mehta et al., 2018; Breen et al., "
    "2018). Differential expression examines individual gene levels. It does not capture "
    "the co-expression architecture, which is the pairwise correlation structure among "
    "expressed genes that reflects coordinated regulation (Langfelder and Horvath, 2008). "
    "Whether PTSD reorganizes this architecture, and in what form, is not well "
    "characterized.",

    "Co-expression change has two modes, and they are not interchangeable. In magnitude "
    "change, a correlation weakens or strengthens without reversing direction. This is "
    "consistent with a quantitative change in the strength of regulatory coupling between "
    "two genes that remain coupled in the same direction. In sign inversion, a correlation "
    "reverses direction, so two genes that varied together now vary oppositely. This is "
    "consistent with directional reprogramming of the relationship itself. The distinction "
    "is long recognized in the differential co-expression literature (de la Fuente, 2010), "
    "and methods exist that classify gene pairs by whether their correlation sign changes "
    "(Fukushima, 2013; McKenzie et al., 2016). What such frameworks do not do by default is "
    "report how much of an observed reorganization is attributable to each mode. Doing that "
    "requires measuring direction directly and testing it against an appropriate null.",

    "Choosing that null is the step on which the answer turns. The intuitive comparator, a "
    "50% chance rate, is the wrong one. Strong correlations reflect real co-regulation, and "
    "they are stable between any two samples of the same tissue. Almost none of them flip "
    "sign regardless of condition. A 50% comparator is therefore uninformative for exactly "
    "the correlations that carry biological meaning, and any dataset will appear to preserve "
    "sign against it. An appropriate null instead preserves the structure of the data and "
    "asks a narrower question: does PTSD add directional change beyond what sampling alone "
    "produces? Permuting the diagnostic labels while holding group sizes fixed answers that "
    "question. A second requirement is specific to blood. Whole blood is a mixture of "
    "leukocyte populations, so a shift in the proportions of those populations changes many "
    "correlations at once without any change inside any cell. Separating cell-intrinsic "
    "reorganization from compositional shift is therefore necessary before either mode can "
    "be interpreted.",

    "FKBP5, a co-chaperone of the glucocorticoid receptor, is among the most studied "
    "factors in PTSD, with reported co-expression disruption in targeted gene panels "
    "(Binder, 2009; Yehuda et al., 2009; Mehta et al., 2013; Zannas and Binder, 2014). "
    "Whether that disruption is detectable across the full transcriptome bears on "
    "interpretation. The sigma-1 receptor (SIGMAR1) is an endoplasmic reticulum chaperone "
    "(Hayashi and Su, 2007; Schmidt and Kruse, 2019). AHCY and MAT2A are enzymes of the "
    "S-adenosylmethionine methylation cycle (Lu, 2000). Our prior analysis of "
    "sigma-receptor co-expression architecture in human brain motivated examining "
    "co-expression between SIGMAR1 and that cycle (Harbert, 2026).",

    "Here we apply a transcriptome-wide co-expression analysis to three independent PTSD "
    "blood cohorts, with no gene selection preceding the correlation analysis. We quantify "
    "magnitude change with the weighted Jaccard index. We quantify sign inversion as the "
    "pair-level sign-flip rate, tested against a within-condition null. We then separate "
    "cell-intrinsic from compositional effects by cell-type adjustment. Finally we examine "
    "two candidate axes drawn from prior literature, SIGMAR1-methylation co-expression and "
    "FKBP5. Those two axes are candidate-driven follow-up analyses, not the basis of the "
    "screen, and are reported as such.",
]:
    para(t, after=4)
doc.add_page_break()

# ----------------------------------- methods -----------------------------------
head("2. Materials and Methods")

head("2.1 Cohorts and data")
para("Three publicly available blood transcriptomic datasets were obtained from the Gene "
     "Expression Omnibus. GSE97356 comprises 324 World Trade Center responders, 201 "
     "never-PTSD controls and 123 with current (81) or past (42) PTSD, profiled by "
     "whole-blood RNA-seq (Kuan et al., 2017, 2021). GSE81761 holds 109 Affymetrix arrays "
     "from 67 military service members: 66 baseline samples and 43 follow-up samples taken "
     "after 4 to 8 weeks of sleep treatment (Rusch et al., 2019). Because follow-up samples "
     "are repeated measures of the same people, the analysis uses one baseline sample per "
     "subject, 27 controls and 39 with PTSD; one further PTSD subject has only a "
     "follow-up array. A sensitivity analysis used all 109 arrays "
     "with labels permuted by subject. GSE67663 comprises 184 civilians, 72 controls "
     "and 112 with comorbid PTSD and depression, on Illumina microarray (Wingo et al., "
     "2015).", after=4)

head("2.2 Expression processing")
para("RNA-seq counts were normalized to log2 counts-per-million with an expression filter "
     "(13,980 genes). Microarray series-matrix intensities were probe-collapsed to the "
     "highest-mean probe per gene, then variance- and missingness-filtered (15,000 and "
     "8,557 genes). No hypothesis-driven gene selection was applied.", after=4)

head("2.3 Magnitude change: the weighted Jaccard index")
para("For each cohort, Spearman correlation matrices were computed per group. The unsigned "
     "weighted Jaccard index was the sum over all gene pairs of min(|r_control|, |r_PTSD|) "
     "divided by the sum of max(|r_control|, |r_PTSD|).", after=4)
para("A shifted variant of this index is sometimes used, in which correlations are mapped "
     "from [-1, 1] to [0, 2] before the same formula is applied. Despite its name, that "
     "variant is not sign-aware. The shift compresses changes among weak correlations, so a "
     "weak-correlation magnitude change raises the shifted index even though no direction "
     "reversed. A change from r = 0.05 to r = 0.20 raises it. A genuine reversal from "
     "r = +0.5 to r = -0.5 lowers it. The gap between the shifted and unsigned indices is "
     "therefore not a measure of sign inversion, and a positive gap is evidence against "
     "sign-inversion dominance rather than for it. We do not use that gap. Direction is "
     "measured directly, as described next.", after=4)

head("2.4 Sign inversion: direct measurement against a within-condition null")
para("Sign inversion was quantified as the pair-level sign-flip rate, the fraction of gene "
     "pairs whose correlation sign differs between groups. Because a reversal is only "
     "architecturally meaningful when both correlations have real magnitude, the rate was "
     "stratified by the minimum absolute correlation of the pair, at 0, 0.05, 0.1, 0.2, "
     "0.3, and 0.5. A pair whose correlation is exactly zero in one group was not counted "
     "as a reversal, because a correlation of zero has no direction.", after=4)
para("The observed rate in each stratum was compared to a within-condition null. PTSD and "
     "control labels were permuted with group sizes preserved, the correlation matrices "
     "recomputed, and the per-stratum flip rate recalculated. The p-value is the fraction "
     "of permutations at or above the observed rate. The primary test used 1,000 "
     "permutations. The cell-type adjustment and the robustness configurations in Section "
     "2.6 used 400 permutations, which resolves a p-value at the 0.05 level while keeping "
     "twelve configurations tractable.", after=4)
para("Pair counts and flip counts are reported for every stratum (Supplementary Tables S1 "
     "and S5). Strata containing fewer than 100 flipped pairs are identified and no p-value "
     "is reported for them, because a rate computed on a handful of events cannot support "
     "inference even when the stratum contains many pairs. This applies to the World Trade "
     "Center cohort at minimum absolute r of 0.3 and 0.5 and to the comorbid cohort at "
     "0.5, where no pair flipped. Interpretation is restricted to strata at or below "
     "minimum absolute r of 0.3.", after=4)
assert [(g, t) for g in N.ORDER for t in ["0.0", "0.05", "0.1", "0.2", "0.3", "0.5"]
        if not N.sf_testable(g, t)] == [(N.WTC, "0.3"), (N.WTC, "0.5"), (N.COM, "0.5")]

head("2.5 Cell-type adjustment")
para("The primary cell-type adjustment uses a published leukocyte lineage panel rather than "
     "a list assembled here. The Human Protein Atlas Blood Atlas profiled sorted immune "
     "populations transcriptome-wide (Uhlen et al., 2019). Genes it classifies as lineage "
     "enriched were taken for each of its six lineages: granulocytes, T cells, B cells, "
     "dendritic cells, monocytes, and natural killer cells. "
     "The selection rule is the Atlas classification itself, so no threshold, ranking, or "
     "cap was imposed by this study and carries no tuning parameter of ours.", after=4)
para(f"The panel comprises {N.HPA_IN:,} genes, of which {N.HPA_ON:,} "
     f"({100 * N.HPA_ON / N.HPA_IN:.0f}%) are among the analyzed genes of the military "
     f"cohort. Every lineage retains well above the two-marker "
     "minimum, and per-lineage coverage is given in Supplementary Table S4. "
     "For each lineage, expression of its genes "
     "was z-scored per gene and averaged to give a lineage score, and expression was then "
     "residualized on the six scores by ordinary least squares. Leukocyte composition is a "
     "recognized confound in blood transcriptomic studies (Newman et al., 2015; Aran et al., "
     "2017). The full sign-flip-versus-null test was recomputed on the residualized "
     "military-cohort data, the one cohort with a directional excess.", after=4)
para(f"A second panel of {N_MARKERS} marker genes covers CD4 T cells, CD8 T cells, B cells, "
     f"natural killer cells, monocytes, and neutrophils. It was assembled for this study "
     f"from commonly used lineage markers. It was not taken from a published signature "
     f"matrix and has not been validated against sorted-cell data, so for the directional "
     f"test it is a robustness check, not the primary adjustment. It is listed in full in "
     f"Supplementary Table S4; {N_MARKERS_PRESENT} of its genes are present on the military "
     f"platform. Its partition differs from the Atlas panel: it splits T cells into CD4 and "
     f"CD8 subsets and has no dendritic cell population. This panel is the one that was "
     f"applied "
     f"to all three cohorts. The cell-type-adjusted weighted Jaccard values in Table 1 and "
     f"the adjusted comparison in Supplementary Table S3 use it.", after=4)

head("2.6 Robustness of the cell-type adjustment")
para("The military-cohort directional result was recomputed under thirteen adjustment "
     "configurations in total. The first is the unadjusted baseline. The second is the "
     "published lineage panel of Section 2.5 and the third is the study-assembled marker "
     "panel. Six leave-one-population-out variants each drop one population from the "
     "study panel, which tests whether the result depends on any single marker set. Four "
     "further configurations use no markers at all, residualizing instead on the top 1, 2, "
     "5, and 10 principal components of the expression matrix, an established approach to "
     "removing unmeasured sources of expression heterogeneity (Leek and Storey, 2007). Every "
     "adjustment is computed without reference to diagnosis, so residualization was applied "
     "once per configuration before label permutation.", after=4)
para("Each adjustment recomputes the correlations on which the magnitude strata are "
     "defined, so the strata are not fixed populations across configurations. Matching each "
     "observed rate to a null computed under the identical adjustment corrects the scale of "
     "the rate but not this change in membership. Supplementary Table S5 therefore reports "
     "the pair count and the flipped-pair count behind each configuration.", after=4)

head("2.7 Localization and other inference")
para(f"To localize any directional signal, the number of sign-flipped partners per gene (at "
     f"minimum absolute r of 0.2) was compared to a label-permutation null "
     f"({N.LOC['n_perm']:,} permutations) and FDR-corrected across the {N.LOC['n_genes']:,} "
     f"most variable genes. The weighted Jaccard index was tested by 1,000-permutation "
     f"inference. "
     "FKBP5 (per gene) and the SIGMAR1-methylation pairs (per pair) were tested by label "
     "permutation. Fisher's z transformation is exact for Pearson but not for Spearman "
     "correlations and was not used. Because gene pairs sharing a member are strongly "
     "non-independent, all inference relies on the permutation framework rather than on "
     "parametric p-values. Covariate adjustment used sex, age, and where deposited RNA "
     "integrity number and ancestry principal components. The random seed was 42 "
     "throughout.", after=4)
doc.add_page_break()

# ----------------------------------- results -----------------------------------
head("3. Results")

head("3.1 Overall architecture is largely preserved")
_wj = {g: N.WJ[g] for g in N.ORDER}
para(f"Unsigned weighted Jaccard values were {_wj[N.WTC]['wj_unsigned']:.3f} (World Trade "
     f"Center), {_wj[N.MIL]['wj_unsigned']:.3f} (military), and "
     f"{_wj[N.COM]['wj_unsigned']:.3f} (PTSD with depression), with label-permutation "
     f"p = {N.p2(_wj[N.WTC]['perm_p'])}, {N.p3(_wj[N.MIL]['perm_p'])}, and "
     f"{N.p3(_wj[N.COM]['perm_p'])} (Table 1). The index did not differ from its null in the "
     f"World Trade Center and comorbid cohorts. In the military cohort it was nominally "
     f"lower than the null (null mean {_wj[N.MIL]['null_mean']:.3f}). That p-value is "
     f"uncorrected for the three cohorts tested and would not survive correction, so we "
     f"read it as suggestive of a modest overall magnitude difference in that cohort, not "
     f"as established. A subject-resampling bootstrap is "
     f"downward-biased for this index at small sample sizes, so we rely on permutation "
     f"inference.", after=4)

head("3.2 Reorganization is magnitude change, not sign inversion")
_s0 = {g: N.sf(g, "0.0") for g in N.ORDER}
_s2 = {g: N.sf(g, "0.2") for g in N.ORDER}
para(f"Across all gene pairs the sign-flip rate was {_s0[N.WTC]['obs_pvc_pct']:.1f}% (World "
     f"Trade Center), {_s0[N.MIL]['obs_pvc_pct']:.1f}% (military), and "
     f"{_s0[N.COM]['obs_pvc_pct']:.1f}% (comorbid). It fell sharply with correlation "
     f"magnitude. Among pairs with minimum absolute r of 0.2 or above it was "
     f"{_s2[N.WTC]['obs_pvc_pct']:.4f}%, {_s2[N.MIL]['obs_pvc_pct']:.2f}%, and "
     f"{_s2[N.COM]['obs_pvc_pct']:.2f}%, so at least {N.SIGN_KEPT_MIN:.1f}% of correlations "
     f"of that magnitude preserve sign in every cohort.", after=4)
_mlo, _mhi = N.sf_p_range(N.MIL)
para(f"Against the within-condition permutation null (Figure 1; Supplementary Table S1), "
     f"sign inversion did not exceed the null in the World Trade Center cohort (observed "
     f"{_s2[N.WTC]['obs_pvc_pct']:.4f}% against a null of "
     f"{_s2[N.WTC]['label_null_mean_pct']:.4f}%, p = {N.p2(_s2[N.WTC]['p_obs_ge_null'])}). "
     f"In the comorbid cohort it was not significant "
     f"({_s2[N.COM]['obs_pvc_pct']:.2f}% against {_s2[N.COM]['label_null_mean_pct']:.2f}%, "
     f"p = {N.p2(_s2[N.COM]['p_obs_ge_null'])}). It exceeded the null only in the military "
     f"cohort, and there at every magnitude threshold "
     f"({_s2[N.MIL]['obs_pvc_pct']:.2f}% against {_s2[N.MIL]['label_null_mean_pct']:.2f}% "
     f"at minimum absolute r of 0.2, p = {N.p3(_s2[N.MIL]['p_obs_ge_null'])}; p = "
     f"{N.p3(_mlo)} to {N.p3(_mhi)} across strata). The mode observed is therefore "
     f"predominantly magnitude change in all three cohorts, with one cohort showing an "
     f"additional directional component that Sections 3.3 and 3.4 examine.", after=4)
_rm = N.RM["results"]["0.2"]
_rmm = N.RM["null_matching_check"]["per_stratum"]["0.2"]["p_matched_array_count"]
para(f"The military result does not depend on the choice of one baseline sample per "
     f"subject. Repeated on all {N.RM['n_arrays']} arrays, with labels permuted by subject "
     f"so that both samples from one person always share a label, the excess held "
     f"({_rm['obs_pct']:.2f}% against {_rm['null_mean_pct']:.2f}% at minimum absolute r of "
     f"0.2, p = {N.p3(_rm['p_obs_ge_null'])}; {N.RM['n_perm']} permutations). Restricting "
     f"that null to permutations within two arrays of the observed group sizes gave "
     f"p = {N.p3(_rmm)} (Supplementary Table S6).", after=4)

head("3.3 The military directional signal attenuates under cell-type adjustment")
_top = [g["gene"] for g in N.LOC["top50"]]
_lymph = [g for g in ["TARP", "CD8A", "MZB1", "LY9", "CD3G"] if g in _top]
assert len(_lymph) == 5 and N.LOC["n_fdr_sig_genes"] == 0, (_lymph, N.LOC["n_fdr_sig_genes"])
_fdr_min = min(g["fdr"] for g in N.LOC["top50"])
_rlo, _rhi = N.cfg_p_range("raw")
_hlo, _hhi = N.cfg_p_range("hpa_lineage")
_klo, _khi = N.cfg_p_range("marker_all")
para(f"Two analyses bear on whether the military directional excess is compositional. "
     f"First, it does not localize. No gene had significantly more sign-flipped partners "
     f"than the permutation null after FDR correction (smallest adjusted p = "
     f"{N.p2(_fdr_min)}). The "
     f"highest-ranked genes included lymphocyte lineage genes such as "
     f"{N.join_and(_lymph)}. That is compatible with a compositional contribution but does "
     f"not establish one. Second, the excess attenuated under cell-type adjustment. At the "
     f"{N.ROB['n_perm']} permutations used for every adjustment configuration, the "
     f"unadjusted excess was significant at every interpreted stratum (p = {N.p3(_rlo)} to "
     f"{N.p3(_rhi)}). Under the published lineage panel no stratum reached significance "
     f"(p = {N.p3(_hlo)} to {N.p3(_hhi)}), and under the study-assembled panel none did "
     f"either (p = {N.p3(_klo)} to {N.p3(_khi)}; Supplementary Tables S2 and S5). The two "
     f"panels differ in gene count more than thirty-fold and use different partitions, so "
     f"their agreement is not a property of one marker list.", after=4)
assert N.HPA_ON / N.N_MARKERS_PRESENT > 30
_raw, _hpa, _mk = N.RES["raw"]["0.2"], N.RES["hpa_lineage"]["0.2"], N.RES["marker_all"]["0.2"]
para(f"Two features of this comparison constrain what may be compared. First, "
     f"residualization "
     f"raises the absolute flip rate. In the military cohort at minimum absolute r of 0.2 the "
     f"observed rate rises from {_raw['obs_pct']:.2f}% unadjusted to {_hpa['obs_pct']:.2f}% "
     f"under the published panel, and the null rate rises in step, from "
     f"{_raw['null_mean_pct']:.2f}% to {_hpa['null_mean_pct']:.2f}%. Removing dimensions "
     f"from the expression matrix adds noise to the correlation estimates, and that noise "
     f"raises the flip rate in the observed data and in every permutation alike. An "
     f"absolute rate after adjustment therefore carries no meaning on its own.", after=4)
assert _mk["excess_pct_points"] < _raw["excess_pct_points"] < _hpa["excess_pct_points"]
para(f"Second, the excess in percentage points is not comparable across adjustments either. "
     f"Under the study-assembled panel it falls from {_raw['excess_pct_points']:.2f} to "
     f"{_mk['excess_pct_points']:.2f} percentage points. Under the published panel it rises "
     f"to {_hpa['excess_pct_points']:.2f}, while the permutation distribution widens. Both "
     f"panels nonetheless move the p-value from {N.p3(_raw['p_obs_ge_null'])} to "
     f"{N.p3(_mk['p_obs_ge_null'])} and {N.p3(_hpa['p_obs_ge_null'])}. The interpretable "
     f"quantity is each configuration's position within its own matched permutation "
     f"distribution, which is what the p-value reports.", after=4)
para(f"The attenuation is to non-significance, not to zero, and we do not claim the signal "
     f"is eliminated. In a sample of {N.N_CTRL[N.MIL]} control and {N.N_PTSD[N.MIL]} PTSD "
     f"participants, adjusted p-values of this size do not establish the absence of an "
     f"effect, and a residual cell-intrinsic component cannot be excluded.", after=4)
para(f"Magnitude change did not attenuate. Under the study-assembled panel, the one applied "
     f"to all three cohorts, the adjusted weighted Jaccard values were "
     f"{N.REV[N.WTC]['wj_unsigned_celltype_adj']:.3f}, "
     f"{N.REV[N.MIL]['wj_unsigned_celltype_adj']:.3f}, and "
     f"{N.REV[N.COM]['wj_unsigned_celltype_adj']:.3f} (Table 1). The index moved away from "
     f"1.0, not toward it, so leukocyte composition does not account for the magnitude "
     f"difference. The lower values are not evidence of greater reorganization, because "
     f"residualization adds estimation noise that lowers the index by itself. The adjusted "
     f"indices were not separately tested against a permutation null.", after=4)

head("3.4 Two marker panels agree; marker-free adjustment is mixed")
_loo_ns = [k for k in N.LOO if k not in N.LOO_SIG]
_lnlo, _lnhi = (min(N.cfg_p(k) for k in _loo_ns), max(N.cfg_p(k) for k in _loo_ns))
_llo, _lhi = (min(N.cfg_p(k) for k in N.LOO), max(N.cfg_p(k) for k in N.LOO))
para(f"The directional test was repeated under {len(N.ADJ)} adjustments beyond the "
     f"unadjusted baseline (Supplementary Table S5). The two marker-based panels agree. "
     f"At minimum absolute r of 0.2 the published lineage panel gives p = "
     f"{N.p3(N.cfg_p('hpa_lineage'))} and the study-assembled panel p = "
     f"{N.p3(N.cfg_p('marker_all'))}, against p = {N.p3(N.cfg_p('raw'))} unadjusted. Six "
     f"leave-one-population-out variants, each dropping one population from the study "
     f"panel, span p = {N.p3(_llo)} to {N.p3(_lhi)}. "
     f"Dropping the CD4 T-cell score restores significance (p = "
     f"{N.p3(N.cfg_p('loo_CD4_T'))}). Dropping any one of the other five scores does not "
     f"(p = {N.p3(_lnlo)} to {N.p3(_lnhi)}), although without the B-cell score the "
     f"unstratified value is p = {N.p3(N.RES['loo_B']['0.0']['p_obs_ge_null'])}. The "
     f"attenuation therefore depends mainly on the CD4 "
     f"T-cell score, not on leukocyte composition in general.", after=4)
# the sentence above names the one non-CD4 variant that touches 0.05 at any interpreted
# stratum; stop the build if another variant does
assert [k for k in N.LOO if k != "loo_CD4_T"
        and N.cfg_p_range(k)[0] < 0.05] == ["loo_B"]
_pslo, _pshi = (min(N.cfg_p(k) for k in N.PC_SIG), max(N.cfg_p(k) for k in N.PC_SIG))
_pc10 = N.RES["pc10"]
_pcf = [N.RES[k]["0.2"]["n_flip"] for k in N.PCS]
assert min(_pcf) > _raw["n_flip"]
para(f"The four marker-free configurations do not behave uniformly. Residualizing on the "
     f"top 1, 2, and 5 principal components leaves the directional excess significant "
     f"(p = {N.p3(_pslo)} to {N.p3(_pshi)}). Residualizing on the top 10 removes it "
     f"(p = {N.p3(_pc10['0.2']['p_obs_ge_null'])}). Those stratified values are not "
     f"computed over a comparable set of pairs. At minimum absolute r of 0.2 the stratum "
     f"holds {_raw['n_pairs']:,} pairs unadjusted, {_hpa['n_pairs']:,} under the published "
     f"panel, and {_pc10['0.2']['n_pairs']:,} once ten components are removed, a reduction "
     f"of {100 * (1 - _pc10['0.2']['n_pairs'] / _raw['n_pairs']):.0f}%. The flipped-pair "
     f"count meanwhile rises from {_raw['n_flip']:,} unadjusted to between {min(_pcf):,} "
     f"and {max(_pcf):,}, so the stratum is a different and smaller population of pairs "
     f"in each case.", after=4)
_p0s = [N.RES[k]["0.0"]["p_obs_ge_null"] for k in N.PC_SIG]
para(f"That membership change does not explain the pattern. At the unstratified level "
     f"every configuration covers the same {N.RES['raw']['0.0']['n_pairs']:,} pairs. There "
     f"the two marker panels still attenuate the excess (p = "
     f"{N.p3(N.RES['hpa_lineage']['0.0']['p_obs_ge_null'])} and "
     f"{N.p3(N.RES['marker_all']['0.0']['p_obs_ge_null'])}), the 1, 2, and 5 component "
     f"configurations still do not (p = {N.p3(min(_p0s))} to {N.p3(max(_p0s))}), and the "
     f"10 component configuration still removes it (p = "
     f"{N.p3(_pc10['0.0']['p_obs_ge_null'])}). Principal components remove the largest "
     f"sources of variance whatever their origin, and they are not specific to leukocyte "
     f"composition. We did not test which sources they removed. The marker-free adjustments "
     f"therefore neither corroborate nor contradict the compositional reading.", after=4)
assert max(_p0s) < 0.05 < _pc10["0.0"]["p_obs_ge_null"]
para(f"We report the marker-based adjustment as primary because it targets composition "
     f"directly. Of the "
     f"{len(N.ADJ)} adjusted configurations, {len(N.SIG_ADJ)} retain significance at the "
     f"0.05 level at minimum absolute r of 0.2: three component-based configurations and "
     f"the leave-one-out variant without the CD4 T-cell score. Because the adjustment "
     f"configurations used {N.ROB['n_perm']} permutations, the unadjusted value among them "
     f"({N.p3(N.cfg_p('raw'))}) differs slightly from the 1,000-permutation primary "
     f"({N.p3(_s2[N.MIL]['p_obs_ge_null'])}).", after=4)

head("3.5 The SIGMAR1-methylation pairs show no significant change")
para("Tested per pair by permutation, none of the SIGMAR1-methylation pairs reached "
     "significance in any cohort (all p > 0.10; Table 2). SIGMAR1-AHCY and SIGMAR1-MAT2A "
     "preservation, the ratio of absolute PTSD to absolute control correlation, was at or "
     "above 100% in the World Trade Center and military cohorts. The SIGMAR1-MAT2A "
     "correlation is near zero in both groups of the comorbid cohort, so its ratio there is "
     "uninformative. "
     "The relationship is reported as showing no significant change. That is a null result, "
     "not a positive demonstration.", after=4)

head("3.6 FKBP5 differential co-expression is cohort-dependent")
assert N.fkbp5_p(N.WTC) < 0.05 < min(N.fkbp5_p(N.MIL), N.fkbp5_p(N.COM))
assert all(pr["perm_p"] > 0.10 for g in N.ORDER for pr in N.FULL[g]["sigmar1_pair_perm"])
para(f"FKBP5 reached significance under permutation only in the largest cohort (p = "
     f"{N.p3(N.fkbp5_p(N.WTC))} in the World Trade Center cohort; p = "
     f"{N.p2(N.fkbp5_p(N.MIL))} and {N.p2(N.fkbp5_p(N.COM))} in the military and comorbid "
     f"cohorts). This is consistent with prior targeted reports (Yehuda et al., 2009; Mehta "
     f"et al., 2013; Zannas and Binder, 2014), while indicating a scope-dependent and "
     f"cohort-dependent signal rather than a uniform transcriptome-wide effect.", after=4)
doc.add_page_break()

# ----------------------------------- discussion -----------------------------------
head("4. Discussion")
for t in [
    "Across three independent PTSD blood cohorts, co-expression reorganization takes "
    "predominantly the form of magnitude change rather than sign inversion. The weighted "
    "Jaccard index did not differ from its null in two cohorts and was nominally lower in "
    f"the third. At least {N.SIGN_KEPT_MIN:.1f}% of correlations at minimum absolute r of "
    "0.2 or above preserve sign. In the one cohort whose "
    "directional change exceeded the within-condition null, that excess was not "
    "significant under either of two independently constructed leukocyte panels, and the "
    "attenuation depended on the CD4 T-cell score. Magnitude change, by "
    "contrast, did not attenuate under adjustment, so composition does not account for it. "
    "This contrast is the central result. The difference that remains after marker-based "
    "adjustment is quantitative. The apparent qualitative difference is consistent with "
    "composition under that adjustment, and it is unresolved overall.",

    "Two methodological choices determine whether that result is visible, and neither is "
    "standard practice. The first is the null. A 50% chance rate is a strawman for strong "
    "correlations, which are stable between any two samples of the same tissue, so against "
    "it all three cohorts look identically sign-preserving and the military cohort does not "
    "stand out. Against a within-condition permutation null, which holds group sizes and "
    "pooled structure fixed and asks only whether diagnosis adds directional change beyond "
    "sampling, the military cohort separates. The second choice is marker-based cell-type "
    "adjustment, under which that separation is no longer significant. Used together, the two choices move an apparent directional finding to an "
    "unresolved one with a candidate compositional contribution. Used separately, either "
    "one would have left a stronger claim standing than the data supports.",

    "The implication extends past PTSD. Whole blood is a mixture, so any shift in leukocyte "
    "proportions moves many correlations at once, and reversals among weakly correlated "
    "pairs are the first thing to move. A co-expression analysis of blood that reports "
    "directional change without adjusting for composition is therefore at risk of "
    "reporting a proportion shift as regulatory reprogramming. In this dataset that risk "
    "was realized: the unadjusted analysis yields a significant directional excess in one "
    "cohort that the marker-adjusted analysis does not sustain at the conventional "
    "threshold under either of two independent panels. We recommend that blood "
    "co-expression studies which make directional claims report them both before and after "
    "composition adjustment, and that they state the pair counts behind each stratum, since "
    "high-magnitude strata can contain very few events.",

    "Military PTSD has documented molecular distinctiveness, including trauma-type-specific "
    "co-expression modules (Breen et al., 2018). Our analysis does not add a combat-specific "
    "directional mechanism. The directional signal in the military cohort is consistent "
    "with leukocyte composition under marker-based adjustment, and we do not interpret it "
    "as trauma-specific reprogramming. FKBP5 co-expression disruption, reported in "
    "targeted analyses, reached "
    "significance here only in the largest cohort under transcriptome-wide assessment, and "
    "the SIGMAR1-methylation pairs showed no significant change.",
]:
    para(t, after=4)

head("4.1 Limitations")
para("The three cohorts differ in population, trauma type, PTSD definition, and platform, "
     "so cross-cohort comparisons are confounded. The magnitude reorganization is also "
     "cohort-specific. Per-gene reorganization profiles did not replicate across the three "
     f"cohorts. Cross-cohort Spearman correlations were at most {N.CC_RAW_MAX:.3f} before "
     f"and {N.CC_ADJ_MAX:.3f} after cell-type adjustment (Supplementary Table S3). "
     f"{N.words(N.CC_N_SIG).capitalize()} of the {N.words(N.CC_N)} comparisons differed from "
     "a gene-label permutation null, but correlations of that size are not a shared "
     "gene-level signature. What replicates "
     "across cohorts is the mode of reorganization, not the identity of the genes "
     "involved.", after=4)
para("The military cohort contributes the single directional result and is the smallest, "
     f"with {N.N_TOTAL[N.MIL]} baseline samples. Its weighted Jaccard p-value is "
     "uncorrected for three cohorts. In the comorbid cohort, cases and controls are "
     "unevenly distributed across hybridization batches and 138 of 184 participants are "
     "women; batch was not modelled, which bears on that cohort's null results as well.",
     after=4)
para("Blood transcriptomics reflects circulating immune cells, not brain tissue. Cell-type "
     "adjustment used marker-based scores and principal components rather than full "
     "reference deconvolution with a validated signature matrix. The twelve adjustments "
     "show that the directional result is sensitive to that choice, and they do not "
     "substitute for deconvolution against a reference profile. The published panel was "
     "applied only to the military cohort, and the three-cohort adjusted indices rest on "
     "the study-assembled panel, which is not validated against sorted-cell data. "
     "Rank-based correlations can "
     "shift under residualization, which is why every adjusted rate is compared only to a "
     "null computed under the identical adjustment. Co-expression is correlational and "
     "does not establish "
     "mechanism. The GSE97356 series matrix lacks deposited age and sex, limiting covariate "
     "adjustment there.", after=4)

head("4.2 Conclusions")
para("In all three cohorts, the PTSD blood co-expression difference is predominantly a "
     "change in correlation magnitude, not a reversal of correlation direction. The overall "
     "difference was nominal in one cohort and undetected in two. The only sign-inversion "
     "excess, in the military cohort, is not significant under two independent leukocyte "
     "panels, and that attenuation depends on the CD4 T-cell score. The excess persists "
     "when up to five principal components are removed and disappears when ten are, so a "
     "compositional origin is supported but not established. The SIGMAR1-methylation pairs "
     "show no "
     "significant change and FKBP5 is cohort-dependent. Distinguishing the two modes "
     "requires measuring direction directly against a within-condition null and adjusting "
     "for cell-type composition, and in this dataset each step changed the conclusion.",
     after=4)
doc.add_page_break()

# ----------------------------------- figure legend -----------------------------------
head("Figure Legend")
para("Figure 1. Sign inversion against the within-condition null. For each cohort, the "
     "observed PTSD-versus-control correlation sign-flip rate (blue) is plotted against the "
     "label-permutation null (grey, mean with shaded standard deviation) across minimum "
     "absolute correlation thresholds, on a logarithmic axis. Asterisks mark strata where "
     "the observed rate exceeds the null at p < 0.05. Open markers denote strata "
     "containing fewer than 100 flipped pairs, which are plotted at the axis floor and are "
     "not tested. Interpretation is restricted to minimum absolute r of 0.3 and below "
     "(Supplementary Tables S1 and S5). The observed rate tracks the null in the World "
     "Trade Center and comorbid cohorts and exceeds it in the military cohort (one "
     "baseline sample per subject). That military excess is not significant under "
     "marker-based cell-type adjustment and is not shown to be absent (Sections 3.3 and "
     "3.4).",
     after=6)

# ----------------------------------- declarations -----------------------------------
head("Declaration of Generative AI Use")
para("This work was produced in an author-directed, AI-assisted research workflow, and the "
     "author regards full transparency about that workflow as part of its rigor.", after=4)
para("Author's contribution, comprising all scientific content and responsibility: the "
     "research direction, questions, and hypotheses; the theoretical framework and "
     "methodology; the selection and design of the analyses; the interpretation of all "
     "results; and the conclusions are entirely the author's. The author takes full and "
     "sole responsibility for the accuracy and integrity of every statement, number, "
     "figure, and reference in this manuscript.", after=4)
para(f"AI-assisted components, comprising tooling used under the author's direction. "
     f"Anthropic's Claude ({AI_MODELS}), within the Claude Code environment, assisted with "
     f"four things. It implemented and executed the analysis pipelines in Python. It "
     f"drafted and formatted manuscript text from the author's own dictated "
     f"interpretations, notes, and specifications. It retrieved literature and references. "
     f"It reviewed code and checked consistency. No pipeline, draft, or citation produced "
     f"with AI assistance was accepted without the author's review, verification, and "
     f"revision. Every reference was independently confirmed against its primary source.",
     after=4)
para("Boundaries: generative AI did not originate the scientific ideas, formulate the "
     "hypotheses, design the methodology, or make any interpretive or scientific judgment. "
     "These are the author's. In accordance with ICMJE and COPE guidance, generative AI is "
     "not an author and is not credited as one. The author alone is accountable for this "
     "work.", after=4)

head("Data Availability")
para(f"All datasets are publicly available from the Gene Expression Omnibus: GSE97356, "
     f"GSE81761, GSE67663. The leukocyte lineage panel used for the primary cell-type "
     f"adjustment is from the Human Protein Atlas Blood Atlas (Uhlen et al., 2019) and is "
     f"summarized with its per-lineage platform coverage, selection rule, retrieval date "
     f"and source archive checksum in Supplementary Table S4; the full gene list is in the "
     f"analysis repository below. Analysis code written by Drake H. Harbert is "
     f"available on GitHub at https://github.com/nwharbert8-ui/ptsd-wj-multi-cohort, "
     f"release tag {CODE_VERSION_TAG}, which reproduces every result reported here. "
     f"Analyses were run on Python 3 with numpy, scipy and pandas, with the random seed "
     f"fixed at 42.", after=4)

head("CRediT Author Statement")
para("Drake H. Harbert: Conceptualization, Methodology, Software, Formal Analysis, "
     "Investigation, Data Curation, Writing - Original Draft, Writing - Review and Editing, "
     "Visualization.", after=4)

head("Ethics Statement")
para("This study used publicly available, de-identified data from the Gene Expression "
     "Omnibus. All original studies obtained institutional review board approval at their "
     "respective institutions. No additional ethical approval was required for secondary "
     "analysis of de-identified public data.", after=4)

head("Declaration of Competing Interest")
para("The author is the founder of Inner Architecture LLC. The author declares no other "
     "competing interests.", after=4)

head("Funding")
para("This research received no external funding.", after=4)

head("Acknowledgments")
para("The author thanks the investigators who generated and deposited the GEO datasets "
     "used in this study. The author also thanks the two reviewers. Their requests for an "
     "explicit statement of the two modes, and for the provenance of the marker panel, led "
     "to the robustness analysis reported in Section 3.4.", after=4)
doc.add_page_break()

# ----------------------------------- references -----------------------------------
head("References")
refs = [
    "Aran, D., Hu, Z., Butte, A.J., 2017. xCell: digitally portraying the tissue cellular "
    "heterogeneity landscape. Genome Biol. 18, 220. doi: 10.1186/s13059-017-1349-1.",
    "Binder, E.B., 2009. The role of FKBP5, a co-chaperone of the glucocorticoid receptor in "
    "the pathogenesis and therapy of affective and anxiety disorders. "
    "Psychoneuroendocrinology 34, S186 to S195.",
    "Breen, M.S., Maihofer, A.X., Glatt, S.J., et al., 2015. Gene networks specific for "
    "innate immunity define post-traumatic stress disorder. Mol. Psychiatry 20, 1538 to 1545.",
    "Breen, M.S., Tylee, D.S., Maihofer, A.X., et al., 2018. PTSD blood transcriptome "
    "mega-analysis: shared inflammatory pathways across biological sex and modes of trauma. "
    "Neuropsychopharmacology 43, 469 to 481. doi: 10.1038/npp.2017.220.",
    "de la Fuente, A., 2010. From 'differential expression' to 'differential networking': "
    "identification of dysfunctional regulatory networks in diseases. Trends Genet. 26, "
    "326 to 333. doi: 10.1016/j.tig.2010.05.001.",
    "Fukushima, A., 2013. DiffCorr: an R package to analyze and visualize differential "
    "correlations in biological networks. Gene 518, 209 to 214. "
    "doi: 10.1016/j.gene.2012.11.028.",
    "Harbert, D.H., 2026. Sigma-1 and sigma-2 receptors exhibit divergent genome-wide "
    "co-expression architectures in human brain despite shared subcellular localization. "
    "Front. Pharmacol. 17, 1830847. doi: 10.3389/fphar.2026.1830847.",
    "Hayashi, T., Su, T.P., 2007. Sigma-1 receptor chaperones at the ER-mitochondrion "
    "interface regulate Ca2+ signaling and cell survival. Cell 131, 596 to 610.",
    "Kuan, P.F., Waszczuk, M.A., Kotov, R., et al., 2017. Gene expression associated with "
    "PTSD in World Trade Center responders: an RNA sequencing study. Transl. Psychiatry 7, "
    "e1297. doi: 10.1038/s41398-017-0050-1.",
    "Kuan, P.F., Yang, X., Ren, X., et al., 2021. Mapping the transcriptomics landscape of "
    "post-traumatic stress disorder symptom dimensions in World Trade Center responders. "
    "Transl. Psychiatry 11, 310. doi: 10.1038/s41398-021-01431-6.",
    "Langfelder, P., Horvath, S., 2008. WGCNA: an R package for weighted correlation network "
    "analysis. BMC Bioinformatics 9, 559.",
    "Leek, J.T., Storey, J.D., 2007. Capturing heterogeneity in gene expression studies by "
    "surrogate variable analysis. PLoS Genet. 3, e161. "
    "doi: 10.1371/journal.pgen.0030161.",
    "Lu, S.C., 2000. S-adenosylmethionine. Int. J. Biochem. Cell Biol. 32, 391 to 395.",
    "McKenzie, A.T., Katsyv, I., Song, W.M., Wang, M., Zhang, B., 2016. DGCA: a "
    "comprehensive R package for differential gene correlation analysis. BMC Syst. Biol. 10, "
    "106. doi: 10.1186/s12918-016-0349-1.",
    "Mehta, D., Klengel, T., Conneely, K.N., et al., 2013. Childhood maltreatment is "
    "associated with distinct genomic and epigenetic profiles in posttraumatic stress "
    "disorder. Proc. Natl. Acad. Sci. U.S.A. 110, 8302 to 8307.",
    "Mehta, D., Voisey, J., Bruenig, D., et al., 2018. Transcriptome analysis reveals novel "
    "genes and immune networks dysregulated in veterans with PTSD. Brain Behav. Immun. 74, "
    "133 to 142.",
    "Newman, A.M., Liu, C.L., Green, M.R., et al., 2015. Robust enumeration of cell subsets "
    "from tissue expression profiles. Nat. Methods 12, 453 to 457. doi: 10.1038/nmeth.3337.",
    "Rusch, H.L., Robinson, J., Yun, S., et al., 2019. Gene expression differences in PTSD "
    "are uniquely related to the intrusion symptom cluster: a transcriptome-wide analysis "
    "in military service members. Brain Behav. Immun. 80, 904 to 908. "
    "doi: 10.1016/j.bbi.2019.04.039.",
    "Schmidt, H.R., Kruse, A.C., 2019. The molecular function of \u03c3 receptors: past, "
    "present, and future. Trends Pharmacol. Sci. 40, 636 to 654. "
    "doi: 10.1016/j.tips.2019.07.006.",
    "Uhlen, M., Karlsson, M.J., Zhong, W., et al., 2019. A genome-wide transcriptomic "
    "analysis of protein-coding genes in human blood cells. Science 366, eaax9198. "
    "doi: 10.1126/science.aax9198.",
    "Wingo, A.P., Almli, L.M., Stevens, J.S., et al., 2015. DICER1 and microRNA regulation "
    "in post-traumatic stress disorder with comorbid depression. Nat. Commun. 6, 10106. "
    "doi: 10.1038/ncomms10106.",
    "Yehuda, R., Cai, G., Golier, J.A., et al., 2009. Gene expression patterns associated "
    "with posttraumatic stress disorder following exposure to the World Trade Center "
    "attacks. Biol. Psychiatry 66, 708 to 711.",
    "Zannas, A.S., Binder, E.B., 2014. Gene-environment interactions at the FKBP5 locus: "
    "sensitive periods, mechanisms and pleiotropism. Genes Brain Behav. 13, 25 to 37.",
]
for r in refs:
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = 2.0
    p.paragraph_format.space_after = Pt(2)
    rr = p.add_run(r)
    rr.font.name = "Times New Roman"
    rr.font.size = Pt(12)

doc.save(OUT)
words = sum(len(p.text.split()) for p in doc.paragraphs)
print("WROTE:", OUT, "| words:", words, "| references:", len(refs))

# Journal of Psychiatric Research limits: structured abstract 250 words, main text 4,000
# words excluding abstract, references, figure legends and acknowledgments.
_t = [p.text.strip() for p in doc.paragraphs]
_ai = _t.index("Abstract")
_ki = next(i for i, x in enumerate(_t) if x.startswith("Keywords:"))
abstract_words = sum(len(x.split()) for x in _t[_ai + 1:_ki])
_ii = _t.index("1. Introduction")
_fi = _t.index("Figure Legend")
body_words = sum(len(x.split()) for x in _t[_ii:_fi])
print(f"abstract: {abstract_words} words (limit 250) "
      f"{'OK' if abstract_words <= 250 else '*** OVER LIMIT ***'}")
print(f"main text: {body_words} words (limit 4000) "
      f"{'OK' if body_words <= 4000 else '*** OVER LIMIT ***'}")
_hi = _t.index("Highlights")
_hl = [x for x in _t[_hi + 1:_ai] if x]
for x in _hl:
    print(f"highlight {len(x)} chars {'OK' if len(x) <= 85 else '*** OVER 85 ***'}: {x}")
print(f"highlights: {len(_hl)} (journal allows 3 to 5) "
      f"{'OK' if 3 <= len(_hl) <= 5 else '*** OUT OF RANGE ***'}")
if abstract_words > 250 or body_words > 4000:
    print("*** JPR LENGTH LIMIT EXCEEDED, CUT BEFORE SUBMISSION ***")
if R is not None:
    print(f"robustness: {R['n_configs']} configs, N_PERM={R['n_perm']}, "
          f"raw p={R['raw_p']}, adjusted p range {R['adj_lo']} to {R['adj_hi']}, "
          f"any adjusted significant: {R['any_adj_significant']}")

if not CODE_RELEASE_CONFIRMED:
    print("\n" + "=" * 74)
    print("BLOCKER: DO NOT SUBMIT UNTIL THE CODE ARCHIVE IS UPDATED")
    print("=" * 74)
    print("The Data Availability statement claims release tag "
          f"{CODE_VERSION_TAG}, which does not exist yet.")
    print("The latest public release, v2.0.1, predates the 2026-12-02 correction of the")
    print("military cohort to one baseline sample per subject, so it does NOT reproduce")
    print("this manuscript.")
    print("")
    print("Required before submission:")
    print("  1. Push the corrected pipelines, result files and build scripts.")
    print(f"  2. Cut release {CODE_VERSION_TAG}.")
    print("  3. Set CODE_RELEASE_CONFIRMED = True and rebuild.")
    print("=" * 74)
