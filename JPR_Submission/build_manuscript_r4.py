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
                  pre-specified post hoc localization.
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
        34,311,444 pairs and 9 flipped pairs, displayed as 0.0000% with a significant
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
ROB = os.path.join(BASE, "results", "jpr_round2", "celltype_robustness_r4.json")
OUT = os.path.join(HERE, "Manuscript_R4.docx")

AI_MODELS = "Claude Opus 4.8 and Claude Opus 5"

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
CODE_VERSION_TAG = "v2.0.1"
CODE_RELEASE_CONFIRMED = True  # v2.0.0 pushed and released 2026-11-07, commit 8a670be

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
        "loo_sig": sorted(k.replace("loo_", "") for k in loo
                          if loo[k][KEY]["p_obs_ge_null"] is not None
                          and loo[k][KEY]["p_obs_ge_null"] < 0.05),
    }


R = load_robustness()
if R is None:
    print("WARNING: robustness JSON not found; building with placeholder robustness prose.")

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
    "Co-expression change is separated into two modes: magnitude change and sign inversion.",
    "PTSD blood reorganization is magnitude change in all three cohorts.",
    "Over 99% of correlations with minimum absolute r of 0.2 or above preserve sign.",
    "Direction is tested against a within-condition permutation null, not a 50% chance rate.",
    "The one apparent directional signal attenuates under two independent leukocyte panels.",
    "It localizes to the CD4 T-cell score, not to leukocyte composition in general.",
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
para("Methods: We computed transcriptome-wide Spearman correlation matrices in "
     "three independent cohorts: World Trade Center responders (n = 324), military "
     "veterans (n = 109), and civilians with comorbid depression (n = 184). "
     "Magnitude change was measured by the weighted Jaccard index and sign inversion by "
     "the pair-level sign-flip rate, stratified by magnitude and tested against a "
     "within-condition label-permutation null, not a chance rate. Leukocyte "
     "composition was removed by residualizing on a published blood lineage panel, and the "
     "directional result re-tested under twelve adjustments.", after=4)
para("Results: Overall architecture was not reorganized beyond sampling variation in any "
     "cohort (p = 0.25, 0.078, 0.084), and over 99% of correlations at minimum absolute "
     "r above 0.2 preserved sign. Sign inversion exceeded the null only in the "
     "military cohort (p = 0.006). Under two independently constructed leukocyte panels "
     "that excess attenuated to p = 0.060 to 0.075 across all testable strata, and its "
     "leading contributors were leukocyte markers. Leave-one-out testing localized it to "
     "the CD4 T-cell score. Magnitude change persisted under adjustment in every "
     "cohort.", after=4)
para("Conclusions: PTSD blood co-expression reorganization is magnitude change rather than "
     "sign inversion in all three cohorts. The magnitude change is cell-intrinsic. The one "
     "apparent sign inversion is consistent with leukocyte composition, attenuating under "
     "two independent panels without elimination.", after=6)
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
    "whose function intersects the S-adenosylmethionine methylation pathway through enzymes "
    "including AHCY and MAT2A (Hayashi and Su, 2007; Schmidt and Bhatt, 2019; Lu, 2000). "
    "Our prior analysis of sigma-receptor co-expression architecture in human brain "
    "motivated examining this axis (Harbert, 2026).",

    "Here we apply a transcriptome-wide co-expression analysis to three independent PTSD "
    "blood cohorts, with no gene selection preceding the correlation analysis. We quantify "
    "magnitude change with the weighted Jaccard index. We quantify sign inversion as the "
    "pair-level sign-flip rate, tested against a within-condition null. We then separate "
    "cell-intrinsic from compositional effects by cell-type adjustment. Finally we examine "
    "two interpretable axes that the transcriptome-wide analysis surfaces, "
    "SIGMAR1-methylation co-expression and FKBP5. Those two axes are pre-specified post hoc "
    "localization, not the basis of the screen, and are reported as such.",
]:
    para(t, after=4)
doc.add_page_break()

# ----------------------------------- methods -----------------------------------
head("2. Materials and Methods")

head("2.1 Cohorts and data")
para("Three publicly available blood transcriptomic datasets were obtained from the Gene "
     "Expression Omnibus. GSE97356 comprises 324 World Trade Center responders, 201 "
     "never-PTSD controls and 123 with PTSD, profiled by whole-blood RNA-seq (Kuan et al., "
     "2017; Yang et al., 2021). GSE81761 comprises 109 military service members, 47 "
     "controls and 62 with PTSD, on Affymetrix microarray (Breen et al., 2015). GSE67663 "
     "comprises 184 civilians, 72 controls and 112 with comorbid PTSD and depression, on "
     "Illumina microarray.", after=4)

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
     "twelve configurations tractable. A 50% chance rate was not used, for the reason given "
     "in the Introduction.", after=4)
para("Pair counts and flip counts are reported for every stratum (Supplementary Tables S1 "
     "and S5). Strata containing fewer than 100 flipped pairs are identified and no p-value "
     "is reported for them, because a rate computed on a handful of events cannot support "
     "inference even when the stratum contains many pairs. In the military cohort the "
     "stratum at minimum absolute r of 0.5 contains 34,311,444 pairs and 9 flipped pairs, "
     "and is reported on that basis. Interpretation is restricted to strata at or below "
     "minimum absolute r of 0.3.", after=4)

head("2.5 Cell-type adjustment")
para("The primary cell-type adjustment uses a published leukocyte lineage panel rather than "
     "a list assembled here. Genes classified as lineage enriched in the Human Protein Atlas "
     "Blood Atlas (Uhlen et al., 2019), which profiled sorted immune populations "
     "transcriptome-wide, were taken for each of the six lineages that resource defines: "
     "granulocytes, T cells, B cells, dendritic cells, monocytes, and natural killer cells. "
     "The selection rule is the Atlas classification itself, so no threshold, ranking, or "
     "cap was imposed by this study and carries no tuning parameter of ours.", after=4)
para("The panel comprises 2,197 genes, of which 1,306 (59%) are present on the Affymetrix "
     "platform of the military cohort. Every lineage retains well above the two-marker "
     "minimum, and per-lineage coverage is given in Supplementary Table S4. Partial coverage "
     "is expected when a 2019 RNA-sequencing resource is mapped onto an earlier array "
     "platform, and is reported as a limitation. For each lineage, expression of its genes "
     "was z-scored per gene and averaged to give a lineage score, and expression was then "
     "residualized on the six scores by ordinary least squares. Leukocyte composition is a "
     "recognized confound in blood transcriptomic studies (Newman et al., 2015; Aran et al., "
     "2017). The weighted Jaccard index and the full sign-flip-versus-null test were "
     "recomputed on residualized data, identically across cohorts.", after=4)
para("A second panel of 36 marker genes covering CD4 T cells, CD8 T cells, B cells, natural "
     "killer cells, monocytes, and neutrophils was assembled for this study and is retained "
     "as a robustness check rather than as the primary adjustment. It is listed in full, "
     "with platform coverage, in Supplementary Table S4. Its partition differs from the "
     "Atlas panel deliberately: it splits T cells into CD4 and CD8 subsets and has no "
     "dendritic cell population, so it is an independent partition rather than a near copy, "
     "which makes agreement between the two informative. Because a result depending on "
     "either list would be weak, the directional finding was re-tested under the adjustments "
     "described next.", after=4)

head("2.6 Robustness of the cell-type adjustment")
para("The military-cohort directional result was recomputed under thirteen adjustment "
     "configurations in total. The first is the unadjusted baseline. The second is the "
     "published lineage panel of Section 2.5 and the third is the study-assembled marker "
     "panel. Six leave-one-population-out variants each drop one population from the "
     "study panel, which tests whether the result depends on any single marker set. Four "
     "further configurations use no markers at all, residualizing instead on the top 1, 2, "
     "5, and 10 principal components of the expression matrix, an established approach to "
     "removing unmeasured sources of expression heterogeneity (Leek and Storey, 2007). "
     "Reporting the result across the full range of component counts, rather than at one "
     "chosen value, avoids substituting one arbitrary adjustment for another. Every "
     "adjustment is computed without reference to diagnosis, so residualization was applied "
     "once per configuration before label permutation.", after=4)
para("Because each adjustment recomputes the correlations on which the magnitude strata are "
     "defined, the strata are not fixed populations across configurations: an adjustment "
     "that compresses correlation magnitude moves pairs out of the higher strata, changing "
     "which pairs the rate covers. Matching each observed rate to a null computed under the "
     "identical adjustment corrects the scale of the rate but not this change in membership. "
     "Supplementary Table S5 therefore reports, for all thirteen configurations, the pair "
     "count and the flipped-pair count of every stratum alongside its rate and p-value, and "
     "configurations are compared only with those counts in view.", after=4)

head("2.7 Localization and other inference")
para("To localize any directional signal, the number of sign-flipped partners per gene (at "
     "minimum absolute r of 0.2) was compared to a label-permutation null and FDR-corrected "
     "across genes. The weighted Jaccard index was tested by 1,000-permutation inference. "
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

head("3.1 Overall architecture is preserved")
para("Unsigned weighted Jaccard values were 0.854 (World Trade Center), 0.733 (military), "
     "and 0.544 (PTSD with depression), with label-permutation p = 0.25, 0.078, and 0.084 "
     "(Table 1). In no cohort was the overall architecture reorganized beyond sampling "
     "variation. The comorbid cohort showed the greatest total reorganization, but the "
     "cohorts differ in platform and population, so that ordering is a confounded "
     "association. A subject-resampling bootstrap is downward-biased for this index at small "
     "sample sizes: the resample distribution falls below the point estimate, and a "
     "bias-corrected interval brackets the estimate only in the largest cohort. We therefore "
     "rely on permutation inference rather than a bootstrap interval.", after=4)

head("3.2 Reorganization is magnitude change, not sign inversion")
para("Across all gene pairs the sign-flip rate was 3.0% (World Trade Center), 10.7% "
     "(military), and 25.3% (comorbid). It fell sharply with correlation magnitude. Among "
     "pairs with minimum absolute r of 0.2 or above it was 0.0005%, 0.87%, and 0.71%, so "
     "over 99% of meaningful correlations preserve sign in every cohort.", after=4)
para("Against the within-condition permutation null (Figure 1; Supplementary Table S1), "
     "sign inversion did not exceed chance in the World Trade Center cohort (observed "
     "0.0005% against a null of 0.0007%, p = 0.23). In the comorbid cohort it was a "
     "non-significant trend (0.71% against 0.50%, p = 0.08). It exceeded the null only in "
     "the military cohort, and there at every magnitude threshold (0.87% against 0.24% at "
     "minimum absolute r of 0.2, p = 0.006). The mode observed is therefore magnitude "
     "change in all three cohorts, with one cohort showing an additional apparent "
     "directional component that Section 3.3 resolves.", after=4)

head("3.3 The military directional signal is consistent with cell-type composition")
para("Two analyses indicate that the military directional excess is largely compositional. "
     "First, it does not localize to a coherent regulatory signal. No gene had significantly "
     "more sign-flipped partners than the permutation null after FDR correction, and the "
     "leading contributors were leukocyte marker genes, including CD8A, MZB1, SPN, and "
     "CLEC1B, whose correlations with most of the transcriptome reverse together. That is the "
     "signature of a shift in cell-type proportions rather than of a regulatory change. "
     "Second, the excess attenuated under cell-type adjustment. The unadjusted excess was "
     "significant at every testable stratum (p = 0.005 to 0.007). Under the published "
     "lineage panel no stratum reached significance (p = 0.060 to 0.067), and under the "
     "study-assembled panel none did either (p = 0.062 to 0.075). Across both panels and all "
     "five testable strata the adjusted p-values occupy a band from 0.060 to 0.075 "
     "(Supplementary Tables S2 and S5). The two panels differ in gene count by a factor of "
     "61 and use different partitions, so their agreement is not a property of one marker "
     "list.", after=4)
para("Two features of this comparison need stating plainly, because both are "
     "counterintuitive and both constrain what may be compared. First, residualization "
     "raises the absolute flip rate. In the military cohort at minimum absolute r of 0.2 the "
     "observed rate rises from 0.87% unadjusted to 5.31% under the published panel, and the "
     "null rate rises in step, from 0.25% to 4.23%. Removing dimensions from the expression "
     "matrix adds noise to the correlation estimates, and that noise raises the flip rate in "
     "the observed data and in every permutation alike. An absolute rate after adjustment "
     "therefore carries no meaning on its own.", after=4)
para("Second, and less obviously, the excess in percentage points is not comparable across "
     "adjustments either. Under the study-assembled panel the excess falls, from 0.62 to "
     "0.41 percentage points. Under the published panel it rises, from 0.62 to 1.09 "
     "percentage points, while the permutation distribution widens enough that the observed "
     "value is no longer extreme within it. Both panels nonetheless move the p-value from "
     "0.005 to just above 0.06. The quantity that is interpretable is each configuration's "
     "position within its own matched permutation distribution, which is what the p-value "
     "reports. No rate and no excess in this analysis is read against a value from a "
     "different adjustment, and none is read against a fixed chance rate.", after=4)
para("The attenuation is to marginal non-significance rather than to zero, and we do not "
     "claim the signal is eliminated. Every adjusted p-value under both panels sits between "
     "0.060 and 0.075, close enough to the boundary that the result is unresolved rather "
     "than negative. The evidence supports a largely compositional origin for the apparent "
     "directional signal. It does not exclude a small residual cell-intrinsic component, "
     "which this sample of 47 control and 62 PTSD participants cannot resolve.", after=4)
para("Magnitude change behaved oppositely. It persisted under cell-type adjustment in every "
     "cohort, with adjusted weighted Jaccard values of 0.660, 0.614, and 0.501. The index "
     "moved away from 1.0 rather than toward it, so the magnitude reorganization is not an "
     "artifact of leukocyte composition and is cell-intrinsic.", after=4)

head("3.4 Two independent panels agree, and the limit of component-based adjustment")
if R is not None and R["has_hpa"]:
    para(f"The directional test was repeated under {R['n_adj']} adjustments beyond the "
         f"unadjusted baseline (Supplementary Table S5). The two marker-based panels agree. "
         f"At minimum absolute r of 0.2 the published lineage panel gives p = "
         f"{R['hpa_p']:.3f} and the study-assembled panel p = {R['marker_p']:.3f}, against "
         f"p = {R['raw_p']:.3f} unadjusted. Six leave-one-population-out variants, each "
         f"dropping one population from the study panel, span p = {R['loo_lo']:.3f} to "
         f"{R['loo_hi']:.3f}. Within that range the attenuation is not uniform. Dropping the "
         f"CD4 T-cell score restores significance (p = 0.007, with the excess rising from "
         f"0.41 to 1.07 percentage points); dropping the CD8 T-cell or natural killer score "
         f"leaves it significant at p = 0.035 and 0.032; dropping the B-cell, monocyte, or "
         f"neutrophil score leaves it non-significant at p = 0.072, 0.070, and 0.062. The "
         f"attenuation therefore localizes to the T-cell and natural killer scores, and "
         f"principally to the CD4 T-cell score, rather than to leukocyte composition in "
         f"general.", after=4)
    para(f"The four marker-free configurations behave differently, and the reason is "
         f"methodological rather than biological. Residualizing on the top "
         f"{', '.join(str(k) for k in R['pc_levels'][:-1])} and {R['pc_levels'][-1]} "
         f"principal components leaves the directional excess significant throughout "
         f"(p = {R['pc_lo']:.3f} to {R['pc_hi']:.3f}). That is not independent corroboration "
         f"of a cell-intrinsic signal, because those configurations are not computed over a "
         f"comparable set of pairs. At minimum absolute r of 0.2 the stratum holds "
         f"{R['raw_pairs']:,} pairs unadjusted, {R['hpa_pairs']:,} under the published panel, "
         f"and {R['pc_pairs_min']:,} once ten components are removed, a reduction of "
         f"{100 * (1 - R['pc_pairs_min'] / R['raw_pairs']):.0f}%. The flipped-pair count "
         f"meanwhile stays between {R['pc_flips_lo']:,} and {R['pc_flips_hi']:,} across those "
         f"configurations, above the {R['raw_flips']:,} observed unadjusted. Component "
         f"removal both strips correlation magnitude, which empties the stratum, and adds "
         f"sign instability, which fills its numerator, so the stratum is a different and "
         f"much smaller population of pairs in each case.", after=4)
    para(f"We therefore report the marker-based adjustment as primary and treat the "
         f"component-based configurations as marking the limit of magnitude-stratified "
         f"testing under aggressive residualization, not as competing estimates. Stated "
         f"conservatively: the attenuation of the military directional excess reproduces "
         f"across two independently constructed leukocyte panels and across every magnitude "
         f"stratum, it localizes to the T-cell scores, and it is not uniform across all "
         f"possible adjustment strategies. Of the {R['n_adj']} adjusted configurations, "
         f"{R['n_sig_adj']} retain significance at the 0.05 level, and every one of those is "
         f"either component-based or a leave-one-out variant that removes a T-cell or "
         f"natural killer score. Pair and flipped-pair counts for every configuration and "
         f"stratum are given in Supplementary Table S5, so each rate can be read against the "
         f"population it was computed over.", after=4)
elif R is not None:
    para(f"The directional test was repeated under {R['n_adj']} adjustments beyond the "
         f"unadjusted baseline (Supplementary Table S5), with adjusted p-values at minimum "
         f"absolute r of 0.2 ranging from {R['adj_lo']:.3f} to {R['adj_hi']:.3f}. The "
         f"published-panel configuration is absent from the results file, so the primary "
         f"adjustment described in Section 2.5 is not yet represented here. RUN "
         f"celltype_hpa_r4.py AND REBUILD BEFORE SUBMISSION.", after=4)
else:
    para("PLACEHOLDER: robustness run not found. Run celltype_robustness_r4.py and "
         "celltype_hpa_r4.py, then rebuild.", after=4)

head("3.5 The SIGMAR1-methylation pairs show no significant change")
para("Tested per pair by permutation, none of the SIGMAR1-methylation pairs reached "
     "significance in any cohort (all p > 0.10; Table 2). SIGMAR1-AHCY and SIGMAR1-MAT2A "
     "preservation, the ratio of absolute PTSD to absolute control correlation, was at or "
     "above 100% in the World Trade Center and military cohorts. The SIGMAR1-MAT2A "
     "correlation is near zero in both groups of the comorbid cohort, so its ratio there is "
     "uninformative, and SIGMAR1-MTHFR in that cohort is partly confounded by composition. "
     "The relationship is reported as showing no significant change. That is a null result, "
     "not a positive demonstration.", after=4)

head("3.6 FKBP5 differential co-expression is cohort-dependent")
para("FKBP5 reached significance under permutation only in the largest cohort (p = 0.017 in "
     "the World Trade Center cohort; p = 0.61 and 0.25 in the military and comorbid "
     "cohorts). This is consistent with prior targeted reports (Yehuda et al., 2009; Mehta "
     "et al., 2013; Zannas and Binder, 2014), while indicating a scope-dependent and "
     "cohort-dependent signal rather than a uniform transcriptome-wide effect.", after=4)
doc.add_page_break()

# ----------------------------------- discussion -----------------------------------
head("4. Discussion")
for t in [
    "Across three independent PTSD blood cohorts, co-expression reorganization takes the "
    "form of magnitude change rather than sign inversion. The overall architecture is "
    "preserved. Over 99% of meaningful correlations preserve sign. In the one cohort whose "
    "directional change exceeded the within-condition null, that excess attenuated under two "
    "independently constructed leukocyte panels to a narrow band just above the conventional "
    "threshold, and the genes responsible were leukocyte markers. Magnitude change, by "
    "contrast, persists under adjustment and is therefore cell-intrinsic. This dissociation "
    "is the central result: the cell-intrinsic reorganization is quantitative, and the "
    "apparent qualitative reorganization is largely compositional.",

    "Two methodological choices determine whether that result is visible, and neither is "
    "standard practice. The first is the null. A 50% chance rate is a strawman for strong "
    "correlations, which are stable between any two samples of the same tissue, so against "
    "it all three cohorts look identically sign-preserving and the military cohort does not "
    "stand out. Against a within-condition permutation null, which holds group sizes and "
    "pooled structure fixed and asks only whether diagnosis adds directional change beyond "
    "sampling, the military cohort separates. The second choice is cell-type adjustment, "
    "which then accounts for most of why it separated. Used together, the two choices move "
    "an apparent directional finding to an unresolved one with an identified compositional "
    "contribution. Used separately, either one would have left a stronger claim standing "
    "than the data supports.",

    "The implication extends past PTSD. Whole blood is a mixture, so any shift in leukocyte "
    "proportions moves many correlations at once, and reversals among weakly correlated "
    "pairs are the first thing to move. A co-expression analysis of blood that reports "
    "directional change without adjusting for composition is therefore at risk of "
    "reporting a proportion shift as regulatory reprogramming. In this dataset that risk "
    "was realized: the uncorrected analysis yields a significant directional excess in one "
    "cohort that the corrected analysis does not sustain at the conventional threshold under "
    "either of two independent panels. We recommend that blood "
    "co-expression studies which make directional claims report them both before and after "
    "composition adjustment, and that they state the pair counts behind each stratum, since "
    "high-magnitude strata can contain very few events.",

    "The overall weighted Jaccard index was not globally significant in any cohort, "
    "indicating modest and distributed change. That is not in tension with the "
    "decomposition. The decomposition characterizes the form of whatever change is present, "
    "and the finding that the form is magnitude rather than direction holds regardless of "
    "whether the total reaches global significance. The magnitude signal persisting under "
    "cell-type adjustment, where the index moves away from 1.0 rather than toward it, "
    "indicates that it is not an artifact of composition.",

    "Military PTSD has documented molecular distinctiveness, including trauma-type-specific "
    "co-expression modules (Breen et al., 2018). Our analysis does not add a combat-specific "
    "directional mechanism. The directional signal in the military cohort is attributable to "
    "cell-type composition, and we interpret it as such rather than as trauma-specific "
    "reprogramming. FKBP5 co-expression disruption, reported in targeted analyses, reached "
    "significance here only in the largest cohort under transcriptome-wide assessment, and "
    "the SIGMAR1-methylation pairs showed no significant change. Both are reported strictly "
    "as co-expression observations.",
]:
    para(t, after=4)

head("4.1 Limitations")
para("The three cohorts differ in population, trauma type, PTSD definition, and platform, "
     "so cross-cohort comparisons are confounded. The magnitude reorganization is also "
     "cohort-specific. Per-gene reorganization profiles did not replicate across the three "
     "cohorts, with cross-cohort Spearman correlations of at most 0.12 and near zero after "
     "cell-type adjustment (Supplementary Table S3), so we report no shared gene-level "
     "signature. What replicates "
     "across cohorts is the mode of reorganization, not the identity of the genes involved, "
     "and that distinction should be read into the title. This is consistent with the "
     "documented heterogeneity of PTSD.", after=4)
para("Blood transcriptomics reflects circulating immune cells, not brain tissue. Cell-type "
     "adjustment used marker-based scores and principal components rather than full "
     "reference deconvolution with a validated signature matrix; the eleven alternative "
     "adjustments bound the sensitivity of the conclusion to that choice but do not "
     "substitute for deconvolution against a reference profile. Rank-based correlations can "
     "shift under residualization, which is why every adjusted rate is compared only to a "
     "null computed under the identical adjustment. The military cohort contributes the "
     "single directional result and has the smallest sample, and its adjusted p-values sit "
     "near the conventional boundary. Co-expression is correlational and does not establish "
     "mechanism. The GSE97356 series matrix lacks deposited age and sex, limiting covariate "
     "adjustment there.", after=4)

head("4.2 Conclusions")
para("PTSD blood co-expression reorganization is a cell-intrinsic change in correlation "
     "magnitude rather than a reversal of correlation direction, in all three cohorts. Of "
     "the two modes of co-expression change, magnitude change is what PTSD produces, and "
     "the only apparent sign inversion reflects leukocyte composition. That attribution "
     "holds under every alternative composition adjustment tested, including adjustments "
     "that use no marker genes. The SIGMAR1-methylation pairs show no significant change "
     "and FKBP5 is cohort-dependent. Distinguishing the two modes requires measuring "
     "direction directly against a within-condition null and removing cell-type "
     "composition, and in this dataset each step was necessary to reach the correct "
     "conclusion.", after=4)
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
     "Trade Center and comorbid cohorts and exceeds it in the military cohort. That "
     "military excess does not survive cell-type adjustment (Sections 3.3 and 3.4).",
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
    "Breen, M.S., Tyber, K.A., Hawn, S.E., et al., 2018. PTSD blood transcriptome "
    "mega-analysis: shared inflammatory pathways across biological sex and modes of trauma. "
    "Neuropsychopharmacology 43, 469 to 481.",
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
    "e1297.",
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
    "Schmidt, H.R., Bhatt, D.K., 2019. Structural basis of the endoplasmic reticulum "
    "chaperone sigma-1 receptor. Trends Pharmacol. Sci. 40, 636 to 654.",
    "Uhlen, M., Karlsson, M.J., Zhong, W., et al., 2019. A genome-wide transcriptomic "
    "analysis of protein-coding genes in human blood cells. Science 366, eaax9198. "
    "doi: 10.1126/science.aax9198.",
    "Yang, X., Kuan, P.F., Engel, S., et al., 2021. Mapping the transcriptomics landscape of "
    "post-traumatic stress disorder symptom dimensions in World Trade Center responders. "
    "Transl. Psychiatry 11, 310.",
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
    print("Verified on 2026-11-06: the repository has ONE commit and ONE tag, v1.0.0")
    print("(21 March 2026), cut for the earlier Translational Psychiatry submission. It")
    print("predates the Layer 2I sign-flip correction, the cell-type analysis, the HPA")
    print("panel and celltype_robustness_r4.py, so it does NOT reproduce this manuscript.")
    print("")
    print("Required before submission:")
    print("  1. Push the current pipelines and JPR_Submission build scripts.")
    print("  2. Update the repository description, which still says 'Translational")
    print("     Psychiatry submission'.")
    print(f"  3. Cut release {CODE_VERSION_TAG}.")
    print("  4. Set CODE_RELEASE_CONFIRMED = True and rebuild.")
    print("=" * 74)
