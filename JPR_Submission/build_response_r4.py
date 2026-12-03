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
sys.path.insert(0, HERE)
import r4_numbers as N   # all current numbers are read from the result files

# Values printed in the previously submitted version (Manuscript_R3.docx, the R1 revision
# the reviewers saw), computed on all 109 military arrays. They are quoted in the
# correction section so the reader can see exactly what changed. Source: Manuscript_R3.docx
# Results 3.1 to 3.5 and Limitations.
PREV = {"wj": "0.733", "wj_p": "0.078", "flip": "0.87", "null": "0.24", "flip_p": "0.006",
        "adj_p": "0.057", "wj_adj": "0.614", "fkbp5_p": "0.61", "cc_max": "0.12",
        "n_ctrl": 47, "n_ptsd": 62}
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
        "n_markers_present": sum(v["n_present"] for v in d["marker_coverage"].values()),
        "all_pairs": res["raw"]["0.0"]["n_pairs"],
        "hpa_p0": (res["hpa_lineage"]["0.0"]["p_obs_ge_null"]
                   if "hpa_lineage" in res else None),
        "marker_p0": res["marker_all"]["0.0"]["p_obs_ge_null"],
        "pc0_lo": min(res[k]["0.0"]["p_obs_ge_null"] for k in res if k.startswith("pc")),
        "pc0_hi": max(res[k]["0.0"]["p_obs_ge_null"] for k in res if k.startswith("pc")),
        "hpa_obs": (res["hpa_lineage"][K]["obs_pct"] if "hpa_lineage" in res else None),
        "hpa_null": (res["hpa_lineage"][K]["null_mean_pct"]
                     if "hpa_lineage" in res else None),
        "raw_obs": res["raw"][K]["obs_pct"],
        "raw_null": res["raw"][K]["null_mean_pct"],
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
body("We also report corrections that neither reviewer raised and that we initiated "
     "ourselves. The most consequential must be stated at the outset. While re-verifying "
     "every input for this revision we found that the military dataset is 109 arrays from "
     "67 people, not 109 people, and that all earlier versions had treated the arrays as "
     "independent participants. We corrected the unit of analysis to one baseline sample "
     "per subject and recomputed every military-cohort result. The numbers for that cohort "
     "have changed throughout the manuscript, and two statements have been weakened as a "
     "result. The full account, with old and new values side by side, is in the final "
     "section. The responses below quote the corrected numbers.")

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
     "3.2 now closes with an explicit per-cohort statement: the mode observed is "
     "predominantly magnitude change in all three cohorts, with one cohort showing an "
     "additional directional component that Sections 3.3 and 3.4 examine. The biological "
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
     "the absolute flip rate. Under the published panel, at minimum absolute r of 0.2, the "
     f"observed rate rises from {R['raw_obs']:.2f}% to {R['hpa_obs']:.2f}%, while the null "
     f"rises in step from {R['raw_null']:.2f}% to {R['hpa_null']:.2f}%. A reader comparing "
     "only the observed rates would conclude that adjustment made the directional signal "
     "worse. Results 3.3 now contains two short paragraphs on this. The first states that "
     "removing dimensions from the expression matrix adds noise to observed and permuted "
     "data alike, so an absolute adjusted rate carries no meaning on its own. The second "
     "states that the excess in percentage points is not comparable across adjustments "
     "either, and that the interpretable quantity is each configuration's p-value against "
     "its own identically adjusted null. Pair counts, flipped-pair counts and the excess "
     "are reported in Supplementary Tables S1, S2 and S5, so the basis of each p-value is "
     "visible, not inferred.")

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
     "unadjusted analysis yields a significant directional excess that the marker-adjusted "
     "analysis does not sustain at the conventional threshold under either of two "
     "independent panels, and we recommend that blood co-expression studies making "
     "directional claims report them both before and after composition adjustment.")
_plo, _phi = N.cfg_p_range(["hpa_lineage", "marker_all"])
body(f"One point of disagreement, stated for the record. The reviewer's summary describes "
     f"cell-type adjustment as eliminating the apparent directional signal. We have not "
     f"adopted that wording. Under the two marker panels the adjusted p-values range from "
     f"{_plo:.3f} to {_phi:.3f} across the five interpreted strata, in a cohort of "
     f"{N.N_TOTAL[N.MIL]}, which does not establish that the effect is absent. The excess "
     f"also remains significant when up to five principal components are removed (Results "
     f"3.4). The manuscript now says that the excess is not significant under marker-based "
     f"adjustment, that this is consistent with a compositional contribution, and that the "
     f"result is unresolved, with a residual cell-intrinsic component not excluded at this "
     f"sample size. We would rather understate this than claim an elimination the numbers "
     f"do not show.")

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
     "passages the reviewer singled out. The manuscript has been rewritten with one idea "
     "per sentence and nearly all sentences under 35 words, and the Methods subsections "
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
     "an observed reorganization is attributable to each mode. We also note in Methods 2.7 "
     "that Fisher's z transformation is exact for Pearson but not for Spearman "
     "correlations, which is one reason our inference is permutation-based.")

sub("Point 3. Do not describe the analysis as unbiased")
rc("The Author still used the two candidate genes in post-hoc analysis, so I would not use "
   "the term 'unbiased'.")
resp("Agreed and removed. The word appeared once and was doing no work. The screen is now "
     "described as transcriptome-wide, which is the accurate and defensible claim, with no "
     "gene selection preceding the correlation analysis. The FKBP5 and SIGMAR1 analyses are "
     "now described explicitly as candidate-driven follow-up analyses drawn from prior "
     "literature, not as part of the screen. The previous wording also said the screen "
     "surfaced those two axes, which it did not, and that has been corrected.")

sub("Point 4. The shifted-variant sentence needs clarification")
rc("A shifted variant (correlations mapped from [-1, 1] to [0, 2] before the same formula) "
   "is not sign-aware. Needs clarification.")
resp("Rewritten. The content was correct but delivered as one 90-word sentence with the "
     "worked example buried in a mid-clause parenthetical. It is now a short paragraph of "
     "short sentences in Methods 2.3: what the variant is, why the name is misleading, what "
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
         f"on the military cohort platform ({R['n_markers_present']}, since one natural killer "
         f"marker is absent from that array).")
else:
    body("First, the panel is now listed in full in Supplementary Table S4, by population, "
         "with per-platform coverage.")
body("Second, we state its provenance honestly rather than implying one it does not have. "
     "The six populations correspond to populations defined in published leukocyte "
     "references, and we cite Newman et al. (2015) and Aran et al. (2017) for those "
     "definitions. The specific marker list, however, was assembled for this study from "
     "commonly used lineage markers. It was not taken from a published signature matrix "
     "and it has not been validated against sorted-cell data. The manuscript now says "
     "exactly that, in Methods 2.5, in the Limitations and in the Supplementary Table S4 "
     "legend. We have also done what the comment implies and "
     "replaced it as the primary adjustment. The primary cell-type adjustment in this "
     "revision uses the lineage-enriched classification of the Human Protein Atlas Blood "
     "Atlas (Uhlen et al., 2019), taken as the Atlas publishes it, with no threshold, "
     "ranking or cap of ours. Its selection rule, per-lineage platform coverage, retrieval "
     "date and source archive checksum are all stated, and the full gene list is in the "
     "analysis repository. The study-assembled panel is retained as a robustness check "
     "for the directional test. Because its partition differs from the Atlas panel, "
     "splitting T cells into CD4 and CD8 subsets and carrying no dendritic cell "
     "population, agreement between the two is not agreement between near-copies. One "
     "scope limit is stated in the manuscript and repeated here. The published panel was "
     "applied to the military cohort, where the directional excess occurs. The "
     "cell-type-adjusted weighted Jaccard values for all three cohorts (Table 1) and the "
     "adjusted comparison in Supplementary Table S3 still rest on the study-assembled "
     "panel, and Methods 2.5 and the Limitations now say so.")
_hlo, _hhi = N.cfg_p_range("hpa_lineage")
_klo, _khi = N.cfg_p_range("marker_all")
_loo_ns = [k for k in N.LOO if k not in N.LOO_SIG]
_pc10 = N.RES["pc10"]
_p0s = [N.RES[k]["0.0"]["p_obs_ge_null"] for k in N.PC_SIG]
assert N.LOO_SIG == ["loo_CD4_T"] and N.PC_SIG == ["pc1", "pc2", "pc5"]
body(f"Third, we removed the conclusion's dependence on any single list. The "
     f"military-cohort directional test was recomputed under {len(N.RES)} configurations "
     f"in total ({N.ROB['n_perm']} permutations each, seed 42; new Methods 2.6, new Results "
     f"3.4, Supplementary Table S5). The two independently constructed marker panels "
     f"agree. At minimum absolute r of 0.2 the published lineage panel gives "
     f"p = {N.cfg_p('hpa_lineage'):.3f} and the study-assembled panel p = "
     f"{N.cfg_p('marker_all'):.3f}, against p = {N.cfg_p('raw'):.3f} unadjusted. Across the "
     f"five interpreted strata the published panel gives p = {_hlo:.3f} to {_hhi:.3f} and "
     f"the study-assembled panel p = {_klo:.3f} to {_khi:.3f}. The two panels differ in "
     f"gene count more than thirty-fold and use different partitions, so that agreement is "
     f"not a property of one list.")
body(f"We would rather report the rest of this analysis plainly than present it as "
     f"uniformly confirmatory, because it is not. Of the {len(N.ADJ)} adjusted "
     f"configurations, {len(N.SIG_ADJ)} retain significance at the 0.05 level at minimum "
     f"absolute r of 0.2: three of the four marker-free adjustments on principal "
     f"components (p = {min(N.cfg_p(k) for k in N.PC_SIG):.3f} to "
     f"{max(N.cfg_p(k) for k in N.PC_SIG):.3f} with 1, 2 and 5 components removed) and one "
     f"leave-one-out variant. The leave-one-out pattern is informative and we now report "
     f"it as a finding, not as a check. Dropping the CD4 T-cell score restores "
     f"significance (p = {N.cfg_p('loo_CD4_T'):.3f}). Dropping any one of the other five "
     f"scores does not (p = {min(N.cfg_p(k) for k in _loo_ns):.3f} to "
     f"{max(N.cfg_p(k) for k in _loo_ns):.3f}). The attenuation therefore depends on the "
     f"CD4 T-cell score, not on leukocyte composition in general. That is a more specific "
     f"statement than the one we made in the previous version.")
body(f"The marker-free result is mixed, and we report it as a limit on the conclusion, not "
     f"as support. Removing 1, 2 or 5 principal components leaves the excess significant, "
     f"and removing 10 removes it (p = {_pc10['0.2']['p_obs_ge_null']:.3f}). Because each "
     f"adjustment recomputes the correlations that define the magnitude strata, the strata "
     f"are not fixed populations across configurations. At minimum absolute r of 0.2 the "
     f"stratum holds {N.RES['raw']['0.2']['n_pairs']:,} pairs unadjusted, "
     f"{N.RES['hpa_lineage']['0.2']['n_pairs']:,} under the published panel and "
     f"{_pc10['0.2']['n_pairs']:,} once ten components are removed, while the flipped-pair "
     f"count rises. The stratified values are therefore not comparable between adjustments. "
     f"That does not explain the pattern, because it persists at the unstratified level, "
     f"where every configuration covers the same {N.RES['raw']['0.0']['n_pairs']:,} pairs. "
     f"There the two marker panels still attenuate the excess "
     f"(p = {N.RES['hpa_lineage']['0.0']['p_obs_ge_null']:.3f} and "
     f"{N.RES['marker_all']['0.0']['p_obs_ge_null']:.3f}), the 1, 2 and 5 component "
     f"configurations still do not (p = {min(_p0s):.3f} to {max(_p0s):.3f}), and the 10 "
     f"component configuration still removes it (p = "
     f"{_pc10['0.0']['p_obs_ge_null']:.3f}). Principal components are not specific to "
     f"composition, and we did not test which sources of variance they removed. Results "
     f"3.4 therefore states that the marker-free adjustments neither corroborate nor "
     f"contradict the compositional reading, and the Abstract and Conclusions describe the "
     f"directional result as consistent with composition under marker-based adjustment and "
     f"dependent on the adjustment used. Supplementary Table S5 reports the pair and "
     f"flipped-pair count of every configuration, and the main text no longer describes "
     f"the excess in percentage points as comparable across adjustments. We are grateful "
     f"for the request: it produced a more specific and more cautious result than the one "
     f"it questioned.")

# -------------------------- author-initiated corrections --------------------------
H("Corrections initiated by the author")
body("Neither reviewer raised the following. We report all of them because we would rather "
     "disclose them than have them found later. The first changes numbers throughout the "
     "manuscript and is described in full.")

sub("1. The military cohort was analyzed with the wrong unit of analysis")
_s2 = N.sf(N.MIL, "0.2")
_mlo, _mhi = N.sf_p_range(N.MIL)
_rm = N.RM["results"]["0.2"]
body(f"While re-verifying every input for this revision against the public record, we "
     f"found that GSE81761 is not {N.RM['n_arrays']} participants. It is "
     f"{N.RM['n_arrays']} arrays from {N.RM['n_subjects']} service members: 66 baseline "
     f"samples and 43 follow-up samples taken from the same people after 4 to 8 weeks of "
     f"sleep treatment (Rusch et al., 2019). Every earlier version of this manuscript, "
     f"including the one the reviewers read, treated the arrays as independent "
     f"participants ({PREV['n_ctrl']} controls, {PREV['n_ptsd']} PTSD) and permuted "
     f"diagnostic labels array by array. That was an error. Two samples from one person "
     f"are not independent, and permuting them separately does not give a valid null.")
body(f"We corrected it at the source and not by caveat. The cohort is now analyzed on one "
     f"baseline sample per subject ({N.N_CTRL[N.MIL]} controls, {N.N_PTSD[N.MIL]} PTSD), "
     f"which is also the comparison the depositors define. Every analysis that touches "
     f"this cohort was recomputed: the weighted Jaccard index and its permutation test, the "
     f"stratified sign-flip test, all {len(N.RES)} adjustment configurations, the "
     f"localization analysis, the cross-cohort comparison, and the candidate-gene tests. "
     f"The World Trade Center and comorbid cohorts hold one sample per participant, are "
     f"unaffected, and were not recomputed.")
body("What changed, against the version the reviewers read:")
for t in [
    f"Weighted Jaccard index: {PREV['wj']} (p = {PREV['wj_p']}) became "
    f"{N.WJ[N.MIL]['wj_unsigned']:.3f} (p = {N.WJ[N.MIL]['perm_p']:.3f}). The manuscript "
    f"previously said that no cohort differed from its null. It now says the military "
    f"index is nominally lower, notes that the p-value is uncorrected for three cohorts "
    f"and would not survive correction, and reads it as suggestive only.",
    f"Sign-flip rate at minimum absolute r of 0.2: {PREV['flip']}% against a null of "
    f"{PREV['null']}% (p = {PREV['flip_p']}) became {_s2['obs_pvc_pct']:.2f}% against "
    f"{_s2['label_null_mean_pct']:.2f}% (p = {_s2['p_obs_ge_null']:.3f}). The finding is "
    f"unchanged in direction: the excess is significant at every stratum (p = "
    f"{_mlo:.3f} to {_mhi:.3f}).",
    f"Sign preservation: the statement that over 99% of correlations at minimum absolute "
    f"r of 0.2 or above keep their sign in every cohort is now at least "
    f"{N.SIGN_KEPT_MIN:.1f}%, because the military rate is higher in the smaller sample. "
    f"The Highlights and Abstract carry the corrected figure.",
    f"Cell-type adjustment with the study-assembled panel at minimum absolute r of 0.2: "
    f"p = {PREV['adj_p']} became p = {N.cfg_p('marker_all'):.3f}. Under the published "
    f"panel introduced in this revision it is p = {N.cfg_p('hpa_lineage'):.3f}.",
    f"Cell-type-adjusted weighted Jaccard index: {PREV['wj_adj']} became "
    f"{N.REV[N.MIL]['wj_unsigned_celltype_adj']:.3f}. FKBP5 in this cohort: p = "
    f"{PREV['fkbp5_p']} became p = {N.fkbp5_p(N.MIL):.2f}, still not significant. The "
    f"SIGMAR1-methylation pairs remain non-significant.",
    f"Localization: still no gene after FDR correction, now tested at "
    f"{N.LOC['n_perm']:,} permutations. The previous text named leading contributor genes "
    f"as the signature of a proportion shift. The ranking changed with the corrected "
    f"sample, and the manuscript now says only that lymphocyte lineage genes are among "
    f"the highest ranked and that this is compatible with, but does not establish, a "
    f"compositional contribution.",
    f"Cross-cohort gene-level correlations: at most {PREV['cc_max']} became at most "
    f"{max(N.CC_RAW_MAX, N.CC_ADJ_MAX):.3f}. The conclusion that there is no shared "
    f"gene-level signature is unchanged.",
]:
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(3)
    run(p, t)
body(f"To check that the directional result is not a product of the choice of analysis "
     f"unit, we also repeated the test on all {N.RM['n_arrays']} arrays with a null that "
     f"respects the design: labels are permuted by subject, so both samples from one "
     f"person always carry the same label. The excess holds ({_rm['obs_pct']:.2f}% against "
     f"{_rm['null_mean_pct']:.2f}% at minimum absolute r of 0.2, p = "
     f"{_rm['p_obs_ge_null']:.3f}; new Supplementary Table S6). The baseline-only analysis "
     f"is primary because the all-array statistic mixes pre-treatment and post-treatment "
     f"samples.")
body("The paper's main reading survives the correction: the differences are predominantly "
     "magnitude change, and the one directional excess is not significant under "
     "marker-based cell-type adjustment and remains unresolved. Two statements are weaker "
     "than before, the one about the overall index and the one about sign preservation, "
     "and both are now stated as the corrected data support them. The title is unchanged. "
     "The marked-up manuscript shows every altered number. We regret that this was not "
     "caught before the first submission.")

sub("2. Two datasets were attributed to the wrong publication, and three references "
    "were corrected")
body("The same verification pass checked every dataset attribution against its GEO record "
     "and every reference against PubMed. GSE81761 had been attributed to Breen et al. "
     "(2015), which describes a different cohort. Its source publication is Rusch et al. "
     "(2019), now cited. GSE67663 carried no citation and is now attributed to Wingo et "
     "al. (2015). Three reference entries were wrong and are corrected: the second and "
     "third authors of Breen et al. (2018); a World Trade Center paper listed under Yang "
     "as first author, which is Kuan et al. (2021); and a sigma receptor review listed "
     "with the wrong second author and title, which is Schmidt and Kruse (2019). Breen et "
     "al. (2015) remains in the list as a background citation in the Introduction. DOIs "
     "were added where missing. The sentence in the Introduction linking the sigma-1 "
     "receptor to the methylation cycle was also reworded so that each citation supports "
     "only the clause it is attached to.")

sub("3. The generative AI declaration understated the assistance used")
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

sub("4. Supplementary strata carried p-values that cannot support inference")
body("The stratified sign-flip analysis reports a rate at six magnitude thresholds. In the "
     "previous version, the highest thresholds in each cohort carried a p-value even where "
     "the stratum contained almost no flip events. The clearest case was the military "
     "cohort at minimum absolute r of 0.5, which in that analysis contained 34,311,015 "
     "gene pairs but only 9 flipped pairs; the previous Supplementary Table S1 displayed "
     "that stratum as 0.0000% with p = 0.003. Three strata in the other two cohorts "
     "contained zero flipped pairs and carried p = 1.000. A rate computed on a handful of "
     "events, or none, cannot support inference regardless of how many pairs the stratum "
     "holds. All tables now report pair counts and flip counts for every stratum, and "
     "withhold the p-value where fewer than 100 pairs flipped, marking those strata "
     "explicitly. Figure 1 no longer marks significance in those strata. In the corrected "
     f"military analysis the stratum at 0.5 holds {N.sf(N.MIL, '0.5')['n_flip']:,} flipped "
     "pairs and is tested, and the three zero-event strata of the other cohorts are "
     "withheld. Interpretation remains restricted to minimum absolute r of 0.3 and below.")

sub("5. Reporting changes for internal consistency")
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
     "to find two things we would otherwise have missed: that the attenuation depends on "
     "the CD4 T-cell score and not on leukocyte composition generally, and that marker-free "
     "adjustment gives a mixed answer. Both are now reported as such, and the conclusion "
     "has been narrowed to match. The re-verification that this revision prompted also "
     "surfaced the unit-of-analysis error described above, which we would much rather "
     "correct now than after publication. We thank both reviewers for their time.")
body("Sincerely,")
body("Drake H. Harbert")
body("Inner Architecture LLC, Canton, OH")

doc.save(OUT)
print("WROTE:", OUT)
if R is not None:
    print(f"robustness inserted: raw p={R['raw_p']}, adjusted {R['adj_lo']} to {R['adj_hi']}, "
          f"any significant: {R['any_sig']}")
