# -*- coding: utf-8 -*-
"""
Pipeline: Response to Reviewers (R4) for JPSYCHIATRRES-D-26-01063R1
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Response letter for the second revision. Addresses Reviewer 1's three points and
    Reviewer 2's five, and proactively discloses two corrections the author initiated
    rather than waiting for a reviewer to find them: the generative AI declaration, whose
    R3 wording understated the drafting assistance, and four supplementary strata that
    carried p-values computed on too few flip events to support inference.

Dependencies: python-docx
Input:  ../results/jpr_round2/celltype_robustness_r4.json
Output: Response_to_Reviewers_R4.docx
"""
import os
import sys
import json

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
ROB = os.path.join(BASE, "results", "jpr_round2", "celltype_robustness_r4.json")
OUT = os.path.join(HERE, "Response_to_Reviewers_R4.docx")

R = None
if os.path.exists(ROB):
    d = json.load(open(ROB))
    res = d.get("results", {})
    if not {"raw", "marker_all"}.issubset(res) or        not any(k.startswith("loo_") for k in res) or        not any(k.startswith("pc") for k in res):
        print(f"WARNING: partial robustness JSON ({sorted(res)}); treating as absent.")
        res = {}
if res:
    K = "0.2"
    adj = {k: v for k, v in res.items() if k != "raw"}
    ps = [adj[k][K]["p_obs_ge_null"] for k in adj if adj[k][K]["p_obs_ge_null"] is not None]
    loo = [res[k][K]["p_obs_ge_null"] for k in res
           if k.startswith("loo_") and res[k][K]["p_obs_ge_null"] is not None]
    pcs = [res[k][K]["p_obs_ge_null"] for k in res
           if k.startswith("pc") and res[k][K]["p_obs_ge_null"] is not None]
    R = {
        "n_perm": d["n_perm"],
        "n_cfg": len(res),
        "raw_p": res["raw"][K]["p_obs_ge_null"],
        "adj_lo": min(ps), "adj_hi": max(ps),
        "loo_lo": min(loo), "loo_hi": max(loo),
        "pc_lo": min(pcs), "pc_hi": max(pcs),
        "any_sig": any(p < 0.05 for p in ps),
        "n_markers": sum(len(v) for v in d["marker_panel"].values()),
        "has_hpa": "hpa_lineage" in res,
        "hpa_p": res["hpa_lineage"][K]["p_obs_ge_null"] if "hpa_lineage" in res else None,
        "marker_p": res["marker_all"][K]["p_obs_ge_null"],
        "n_sig": sum(1 for p in ps if p < 0.05),
        "n_adj": len(adj),
        "raw_pairs": res["raw"][K]["n_pairs"],
        "hpa_pairs": res["hpa_lineage"][K]["n_pairs"] if "hpa_lineage" in res else None,
        "pc_pairs_min": min(res[k][K]["n_pairs"] for k in res if k.startswith("pc")),
    }
else:
    print("WARNING: robustness JSON missing; robustness paragraph will be a placeholder.")

doc = Document()
for s in doc.sections:
    s.top_margin = s.bottom_margin = Inches(0.8)
    s.left_margin = s.right_margin = Inches(0.9)
st = doc.styles["Normal"]
st.font.name = "Calibri"
st.font.size = Pt(11)


def run(p, t, size=11, bold=False, italic=False, color=None):
    r = p.add_run(t)
    r.font.size = Pt(size)
    r.bold = bold
    r.italic = italic
    if color:
        r.font.color.rgb = RGBColor(*color)
    return r


def H(t, size=13, sb=12):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(sb)
    p.paragraph_format.space_after = Pt(3)
    run(p, t, size=size, bold=True, color=(0x1F, 0x3A, 0x5F))
    pPr = p._p.get_or_add_pPr()
    b = OxmlElement("w:pBdr")
    bot = OxmlElement("w:bottom")
    bot.set(qn("w:val"), "single")
    bot.set(qn("w:sz"), "6")
    bot.set(qn("w:space"), "1")
    bot.set(qn("w:color"), "1F3A5F")
    b.append(bot)
    pPr.append(b)


def sub(t, sb=8):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(sb)
    p.paragraph_format.space_after = Pt(2)
    run(p, t, bold=True)


def body(t, sa=6):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(sa)
    p.paragraph_format.line_spacing = 1.06
    run(p, t)


def rc(t):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(2)
    run(p, "Reviewer: ", bold=True, color=(0x55, 0x55, 0x55))
    run(p, t, italic=True, color=(0x55, 0x55, 0x55))


def resp(t):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(8)
    run(p, "Response: ", bold=True, color=(0x00, 0x60, 0x00))
    run(p, t)


# ----------------------------------- header -----------------------------------
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(2)
run(p, "Response to Reviewers", size=15, bold=True)
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(2)
run(p, "JPSYCHIATRRES-D-26-01063R1  |  Journal of Psychiatric Research  |  Second revision",
    size=10, italic=True)
p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(8)
run(p, "Drake H. Harbert  |  Inner Architecture LLC  |  ORCID 0009-0007-7740-3616",
    size=9, color=(0x40, 0x40, 0x40))

body("Dear Dr. Ising and Reviewers,")
body("Thank you for a second round of careful review. Both reviewers converged on the same "
     "underlying problem, which is that the manuscript relied on a distinction it never "
     "stated plainly enough for a reader to follow, and that one methodological choice was "
     "left without provenance. Both are fair. Every point is addressed below, and in two "
     "cases the work went past what was asked, because the request exposed something worth "
     "fixing properly rather than patching.")
body("We also report two corrections that neither reviewer raised and that we initiated "
     "ourselves. One concerns the generative AI declaration, whose previous wording "
     "understated the assistance actually used. The other concerns four supplementary "
     "strata that carried p-values computed on too few events to support inference. Both "
     "are described in the final section.")

# ----------------------------------- reviewer 1 -----------------------------------
H("Reviewer 1")
body("We are grateful for the assessment that the manuscript contributes new information, "
     "and for three recommendations that were specific enough to act on directly. In two "
     "places we adopted the reviewer's own wording.")

sub("Point 1. Define the two modes of co-expression change explicitly, and say which mode "
    "was observed in each cohort")
rc("The manuscript repeatedly refers to two biologically distinct modes of co-expression "
   "change but does not clearly define or discuss them in the abstract, introduction, or "
   "conclusions.")
resp("Accepted and implemented. The underlying problem was that we used two different "
     "phrases for the same pair of concepts, 'two qualitatively different forms' in the "
     "introduction and 'two biologically distinct modes' elsewhere, so a reader had no way "
     "to connect them, and the definitions appeared in neither the abstract nor the "
     "conclusions. We now use one pair of terms throughout, magnitude change and sign "
     "inversion, each defined where it is first used. The definitions now appear in the "
     "Abstract (Objective), the Introduction (paragraph 2), the Discussion (paragraph 1) "
     "and the Conclusions, with the Highlights naming the decomposition first. Results "
     "3.2 now closes with an explicit per-cohort statement: the mode observed is magnitude "
     "change in all three cohorts, with one cohort showing an additional apparent "
     "directional component that Section 3.3 attributes largely to composition. The biological "
     "reading of each mode, quantitative alteration of regulatory coupling versus "
     "directional reprogramming of the relationship, is stated alongside each definition.")

sub("Point 2. Explain the null model and its biological rationale in accessible terms")
rc("The rationale is somewhat buried and technical. Add a brief, accessible explanation of "
   "why a 50% chance rate is not appropriate, and why the within-condition null is "
   "biologically meaningful.")
resp("Accepted. The reviewer is right that the rationale was buried inside a dense "
     "paragraph. It is now its own paragraph in the Introduction, written in plain "
     "language and close to the reviewer's suggested formulation: strong correlations "
     "reflect real co-regulation and are stable between any two samples of the same "
     "tissue, so almost none flip sign regardless of condition, which makes a 50% "
     "comparator uninformative for exactly the correlations that carry biological meaning; "
     "permuting diagnostic labels while holding group sizes fixed instead asks the narrower "
     "question of whether PTSD adds directional change beyond sampling. "
     "This request also led us to fix a related clarity problem the reviewer did not see, "
     "because the relevant numbers are in the supplement. Cell-type residualization raises "
     "the absolute flip rate, from 0.87% to 1.15% at minimum absolute r of 0.2, while the "
     "null rises in step from 0.24% to 0.71%. A reader comparing only the observed rates "
     "would conclude that adjustment made the directional signal worse, when in fact the "
     "excess over the matched null closes. Results 3.3 now contains a dedicated paragraph "
     "stating that removing dimensions from the expression matrix adds noise to observed "
     "and permuted data equally, that the absolute adjusted rate therefore carries no "
     "interpretable meaning on its own, and that only the excess over the identically "
     "adjusted null is comparable. An excess column in percentage points has been added to "
     "Supplementary Tables S1, S2 and S5 so the comparison is visible rather than inferred.")

sub("Point 3. Enhance the discussion of cell-type adjustment and its impact")
rc("This important methodological step is not highlighted enough in the main narrative. The "
   "implications for interpreting blood transcriptomic data in PTSD, and other conditions, "
   "should be emphasized.")
resp("Accepted, and this became the largest change in the revision. The cell-type result "
     "now appears in the Abstract Results and Conclusions, in the Highlights, in a "
     "dedicated Results subsection (3.4), and in a Discussion paragraph that states the "
     "general implication: whole blood is a mixture, so a shift in leukocyte proportions "
     "moves many correlations at once, and reversals among weakly correlated pairs move "
     "first; a blood co-expression analysis that reports directional change without "
     "adjusting for composition therefore risks reporting a proportion shift as regulatory "
     "reprogramming. We note that in this dataset the risk was realized, since the "
     "unadjusted analysis yields a significant directional excess that the adjusted "
     "analysis does not support, and we recommend that blood co-expression studies making "
     "directional claims report them both before and after composition adjustment.")
body("One point of disagreement, stated for the record. The reviewer's summary describes "
     "cell-type adjustment as eliminating the apparent directional signal. We have not "
     "adopted that wording, because the adjusted p-values sit between 0.052 and 0.082 "
     "across the six strata, several of them close to the conventional boundary. The "
     "manuscript now says that the excess attenuates to non-significance, that the "
     "evidence supports a largely compositional origin, and that a small residual "
     "cell-intrinsic component cannot be excluded at this sample size. We would rather "
     "understate this than claim an elimination the numbers do not show.")

# ----------------------------------- reviewer 2 -----------------------------------
H("Reviewer 2")
body("We take the assessment that the previous revision was insufficient seriously, and "
     "note that the two structural requests here, a citation for the two-mode framing and "
     "provenance for the marker panel, both identified real gaps rather than presentational "
     "ones. The marker request in particular led to a new analysis that we think "
     "strengthens the paper materially.")

sub("Point 1. The writing is partially complemented with AI, which makes it hard to read")
resp("Accepted without qualification, and acted on. We have not argued about the workflow, "
     "which is disclosed in the manuscript; the complaint is about readability and the only "
     "valid answer is better prose. The specific defect was sentence length and clause "
     "density rather than vocabulary. The previous version contained single sentences of "
     "70 to 90 words carrying four or five embedded qualifications, including the two "
     "passages the reviewer singled out. The manuscript has been rewritten with a ceiling "
     "near 35 words per sentence and one idea per sentence, and the Methods subsections "
     "have been split so that each covers a single operation; Section 2.5 of the previous "
     "version, which combined cell-type adjustment, localization, four inference procedures "
     "and covariate handling in one paragraph, is now Sections 2.5, 2.6 and 2.7. We would "
     "welcome a note if any passage still reads poorly.")

sub("Point 2. Citation needed for the two-mode framing")
rc("Co-expression reorganization can take two qualitatively different forms ... Citation "
   "needed.")
resp("Added. The distinction is long established in the differential co-expression "
     "literature and we now cite it as such: de la Fuente (2010) for the shift from "
     "differential expression to differential networking, and Fukushima (2013) and McKenzie "
     "et al. (2016) for methods that classify gene pairs by whether their correlation sign "
     "changes. The paragraph now states what those frameworks do establish and what they "
     "do not, which is that they classify pairs but do not by default report how much of "
     "an observed reorganization is attributable to each mode. We also note in Methods 2.3 "
     "that DiffCorr tests differential correlation with Fisher's z, which is exact for "
     "Pearson but not for Spearman, and is one reason our inference is permutation-based.")

sub("Point 3. Do not describe the analysis as unbiased")
rc("The Author still used the two candidate genes in post-hoc analysis, so I would not use "
   "the term 'unbiased'.")
resp("Agreed and removed. The word appeared once and was doing no work. The screen is now "
     "described as transcriptome-wide, which is the accurate and defensible claim, with no "
     "gene selection preceding the correlation analysis. The FKBP5 and SIGMAR1 analyses are "
     "now described explicitly as pre-specified post hoc localization rather than as part "
     "of the screen, both in the Introduction and where they are reported.")

sub("Point 4. The shifted-variant sentence needs clarification")
rc("A shifted variant (correlations mapped from [-1, 1] to [0, 2] before the same formula) "
   "is not sign-aware. Needs clarification.")
resp("Rewritten. The content was correct but delivered as one 90-word sentence with the "
     "worked example buried in a mid-clause parenthetical. It is now a short paragraph of "
     "six sentences in Methods 2.3: what the variant is, why the name is misleading, what "
     "the shift does to weak correlations, the two worked examples given separately, and "
     "the consequence. We have also added the inferential point that follows and was "
     "previously implicit, which is that a positive gap between the shifted and unsigned "
     "indices is evidence against sign-inversion dominance rather than for it, and we state "
     "plainly that we do not use that gap and measure direction directly instead.")

sub("Point 5. The marker list and its source are missing")
rc("Leukocyte composition was estimated for six populations ... from curated marker "
   "signatures. The description lacks the list of the markers used and the source of the "
   "cell markers.")
resp("This was the most substantive gap in the manuscript and the reviewer was right to "
     "press on it. Our answer has three parts.")
if R is not None:
    body(f"First, the panel is now listed in full. Supplementary Table S4 gives all "
         f"{R['n_markers']} marker genes by population, together with how many were present "
         f"on each platform, since one natural killer marker is absent from the military "
         f"cohort array.")
else:
    body("First, the panel is now listed in full in Supplementary Table S4, by population, "
         "with per-platform coverage.")
body("Second, we state its provenance honestly rather than implying one it does not have. "
     "The six populations correspond to populations defined in published leukocyte "
     "references, and we cite Newman et al. (2015) and Aran et al. (2017) for those "
     "definitions. The specific marker list, however, was assembled for this study from "
     "canonical lineage markers and was not taken unmodified from a single published "
     "signature matrix. The manuscript now says exactly that, in Methods 2.5 and in the "
     "Supplementary Table S4 legend. We have also done what the comment implies and "
     "replaced it as the primary adjustment. The primary cell-type adjustment in this "
     "revision uses the lineage-enriched classification of the Human Protein Atlas Blood "
     "Atlas (Uhlen et al., 2019), taken as the Atlas publishes it, with no threshold, "
     "ranking or cap of ours. Its selection rule, per-lineage platform coverage, retrieval "
     "date and source archive checksum are all stated, and the full gene list is in the "
     "analysis repository. The study-assembled panel is retained as a robustness check. "
     "Because its partition differs from the Atlas panel, splitting T cells into CD4 and "
     "CD8 subsets and carrying no dendritic cell population, agreement between the two is "
     "not agreement between near-copies.")
if R is not None and R["has_hpa"]:
    body(f"Third, we removed the conclusion's dependence on any single list. The "
         f"military-cohort directional test was recomputed under {R['n_cfg']} configurations "
         f"in total ({R['n_perm']} permutations each, seed 42; new Methods 2.6, new Results "
         f"3.4, Supplementary Table S5). The two independently constructed marker panels "
         f"agree. At minimum absolute r of 0.2 the published lineage panel gives "
         f"p = {R['hpa_p']:.3f} and the study-assembled panel p = {R['marker_p']:.3f}, "
         f"against p = {R['raw_p']:.3f} unadjusted, and across both panels and all five "
         f"testable strata the adjusted values occupy a band from 0.060 to 0.075. The two "
         f"panels differ in gene count by a factor of 61 and use different partitions, so "
         f"that agreement is not a property of one list.")
    body(f"We would rather report the rest of this analysis plainly than present it as "
         f"uniformly confirmatory, because it is not. Of the {R['n_adj']} adjusted "
         f"configurations, {R['n_sig']} retain significance at the 0.05 level: the four "
         f"marker-free adjustments on principal components (p = {R['pc_lo']:.3f} to "
         f"{R['pc_hi']:.3f}) and the three leave-one-out variants that remove a T-cell or "
         f"natural killer score. The leave-one-out pattern is informative and we now report "
         f"it as a finding rather than as a check. Dropping the CD4 T-cell score restores "
         f"significance, while dropping the B-cell, monocyte or neutrophil score does not, "
         f"so the attenuation localizes to the T-cell axis rather than to leukocyte "
         f"composition in general. That is a more specific statement than the one we made "
         f"in the previous version.")
    body(f"The component-based divergence is a stratification artifact, and we say so rather "
         f"than claim it as support. Because each adjustment recomputes the correlations "
         f"that define the magnitude strata, the strata are not fixed populations across "
         f"configurations. At minimum absolute r of 0.2 the stratum holds "
         f"{R['raw_pairs']:,} pairs unadjusted, {R['hpa_pairs']:,} under the published panel "
         f"and {R['pc_pairs_min']:,} once ten components are removed, while the flipped-pair "
         f"count does not fall. Those configurations therefore measure a smaller and "
         f"differently constituted set of pairs, and are neither corroboration nor "
         f"refutation. Supplementary Table S5 now reports the pair and flipped-pair count of "
         f"every configuration so that this is visible rather than inferred, and the main "
         f"text no longer describes the excess in percentage points as comparable across "
         f"adjustments. We are grateful for the request: it produced a more specific result "
         f"than the one it questioned, and it exposed a comparison we had been making "
         f"incorrectly.")
elif R is not None:
    body(f"Third, we tested whether the conclusion depends on the list, under "
         f"{R['n_cfg']} configurations (Supplementary Table S5). The adjusted p-values at "
         f"minimum absolute r of 0.2 range from {R['adj_lo']:.3f} to {R['adj_hi']:.3f}. The "
         f"published-panel configuration is absent from the results file, so the primary "
         f"adjustment is not represented. RUN celltype_hpa_r4.py AND REBUILD.")
else:
    body("Third, PLACEHOLDER: run celltype_robustness_r4.py and celltype_hpa_r4.py, then "
         "rebuild.")

# -------------------------- author-initiated corrections --------------------------
H("Corrections initiated by the author")
body("Neither reviewer raised the following. We report both because we would rather "
     "disclose them than have them found later.")

sub("1. The generative AI declaration understated the assistance used")
body("The previous declaration stated that the AI tool was not used to generate scientific "
     "text. That wording was inaccurate. The workflow is author-directed and AI-assisted, "
     "and the assistance includes drafting manuscript prose from the author's own dictated "
     "interpretations and specifications, alongside pipeline implementation, reference "
     "retrieval, and code review. The declaration has been replaced with a full and "
     "accurate account of that workflow, which also states what AI did not do: it did not "
     "originate the scientific ideas, formulate the hypotheses, design the methodology, or "
     "make any interpretive or scientific judgment, all of which are the author's, who is "
     "solely accountable for the work. Every reference was independently verified against "
     "its primary source. We note that Reviewer 2 correctly perceived AI involvement in the "
     "prose, and that the previous declaration would have appeared to deny it; the "
     "corrected declaration and the rewritten prose address that together.")

sub("2. Four supplementary strata carried p-values that cannot support inference")
body("The stratified sign-flip analysis reports a rate at six magnitude thresholds. In the "
     "previous version, the highest thresholds in each cohort carried a p-value even where "
     "the stratum contained almost no flip events. The clearest case is the military cohort "
     "at minimum absolute r of 0.5, which contains 34,311,015 gene pairs but only 9 flipped "
     "pairs; the previous Supplementary Table S1 displayed that stratum as 0.0000% with "
     "p = 0.003. Three strata in the other two cohorts contained zero flipped pairs and "
     "carried p = 1.000. A rate computed on a handful of events, or none, cannot support "
     "inference regardless of how many pairs the stratum holds. All tables now report pair "
     "counts and flip counts for every stratum, and withhold the p-value where fewer than "
     "100 pairs flipped, marking those strata explicitly. Figure 1 no longer marks "
     "significance in those strata. The main-text conclusions are unaffected, because "
     "interpretation was already restricted to minimum absolute r of 0.3 and below, where "
     "the military cohort has 65,035 flipped pairs out of 63,930,116.")

sub("3. Reporting changes for internal consistency")
body("Permutation counts are now stated separately for the primary test (1,000) and for the "
     "cell-type and robustness configurations (400), rather than being given once as 1,000. "
     "The unadjusted columns of Supplementary Table S2 are recomputed at 400 permutations "
     "so that they are directly comparable with the adjusted columns, with the primary "
     "1,000-permutation values retained in Supplementary Table S1. We also now state that a "
     "pair whose correlation is exactly zero in one group is not counted as a reversal, "
     "since a correlation of zero has no direction. The data availability statement carries "
     "a release tag so the code version that reproduces these results is identifiable.")

H("Closing")
body("The two requests that required new work, the explicit statement of the two modes and "
     "the provenance of the marker panel, both improved the paper rather than merely "
     "documenting it. The first forced us to say what we had measured in terms a reader can "
     "follow, and in doing so exposed the adjusted-rate ambiguity we have now resolved "
     "explicitly. The second forced us to replace the list with a published panel, and then "
     "to find two things we would otherwise have missed: that the attenuation localizes to "
     "the T-cell axis rather than to leukocyte composition generally, and that one class of "
     "adjustment we had been treating as corroborating was not computed over a comparable "
     "set of pairs at all. Both are now reported as such. We thank both reviewers for their "
     "time.")
body("Sincerely,")
body("Drake H. Harbert")
body("Inner Architecture LLC, Canton, OH")

doc.save(OUT)
print("WROTE:", OUT)
if R is not None:
    print(f"robustness inserted: raw p={R['raw_p']}, adjusted {R['adj_lo']} to {R['adj_hi']}, "
          f"any significant: {R['any_sig']}")
