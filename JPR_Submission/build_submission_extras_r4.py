# -*- coding: utf-8 -*-
"""
Pipeline: Separate R4 submission files (Title Page, Abstract, Highlights, Cover Letter)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Editorial Manager takes the abstract and highlights as separate uploads. Those files
    previously held their own copies of the text, which can drift from the manuscript
    across revisions. This script EXTRACTS both from the built Manuscript_R4.docx instead,
    so they match by construction rather than by discipline. Run it after
    build_manuscript_r4.py.

    Table 1, Table 2 and Supplementary Table S3 are built by build_main_tables_r4.py.
    Supplementary Tables S1, S2, S4, S5 and S6 are built by their own R4 scripts.

Dependencies: python-docx
Input:  Manuscript_R4.docx
Output: Title_Page.docx, Abstract.docx, Highlights.docx, Cover_Letter.docx,
        Declaration_of_Interest.docx
"""
import os
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r4_numbers as N   # cover-letter numbers are read from the result files

SRC = os.path.join(HERE, "Manuscript_R4.docx")
if not os.path.exists(SRC):
    sys.exit("Manuscript_R4.docx not found; run build_manuscript_r4.py first")

src = Document(SRC)
texts = [p.text.strip() for p in src.paragraphs]
TITLE = texts[0]


def section(start_label, stop_predicate):
    """Return the paragraphs after start_label up to the first paragraph matching stop."""
    i = texts.index(start_label)
    out = []
    for t in texts[i + 1:]:
        if stop_predicate(t):
            break
        if t:
            out.append(t)
    return out


HIGHLIGHTS = section("Highlights", lambda t: t == "Abstract")
ABSTRACT = section("Abstract", lambda t: t.startswith("Keywords:"))
KEYWORDS = next(t for t in texts if t.startswith("Keywords:"))

C = WD_ALIGN_PARAGRAPH.CENTER


def newdoc(size=12, sp=2.0):
    d = Document()
    for s in d.sections:
        s.top_margin = s.bottom_margin = Inches(1.0)
        s.left_margin = s.right_margin = Inches(1.0)
    st = d.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(size)
    st.paragraph_format.line_spacing = sp
    return d


def P(d, t, bold=False, italic=False, align=None, after=0, size=12):
    p = d.add_paragraph()
    p.paragraph_format.space_after = Pt(after)
    if align:
        p.alignment = align
    r = p.add_run(t)
    r.bold = bold
    r.italic = italic
    r.font.size = Pt(size)
    r.font.name = "Times New Roman"
    return p


# ------------------------------- Title Page -------------------------------
d = newdoc()
P(d, TITLE, bold=True, align=C, after=10)
P(d, "Drake H. Harbert", align=C, after=2)
P(d, "Inner Architecture LLC, Canton, OH 44720, United States", align=C, after=2)
P(d, "ORCID: 0009-0007-7740-3616", align=C, after=2)
P(d, "Correspondence: Drake@innerarchitecturellc.com", align=C, after=10)
P(d, "Running title: Magnitude-driven co-expression change in PTSD", italic=True, after=2)
P(d, KEYWORDS, after=2)
P(d, "Declarations: The author is the founder of Inner Architecture LLC and declares no "
     "other competing interests. This research received no external funding.", after=0)
d.save(os.path.join(HERE, "Title_Page.docx"))

# ------------------------------- Abstract -------------------------------
d = newdoc()
P(d, "Abstract", bold=True, after=4)
for t in ABSTRACT:
    P(d, t, after=4)
P(d, KEYWORDS, after=0)
d.save(os.path.join(HERE, "Abstract.docx"))

# ------------------------------- Highlights -------------------------------
d = newdoc()
P(d, "Highlights", bold=True, after=4)
for t in HIGHLIGHTS:
    p = d.add_paragraph(style="List Bullet")
    r = p.add_run(t)
    r.font.name = "Times New Roman"
    r.font.size = Pt(12)
d.save(os.path.join(HERE, "Highlights.docx"))

# ------------------------------- Cover Letter -------------------------------
d = newdoc(sp=1.15)
P(d, "Drake H. Harbert", bold=True, after=2)
P(d, "Inner Architecture LLC, Canton, OH 44720", after=2)
P(d, "Drake@innerarchitecturellc.com  |  ORCID 0009-0007-7740-3616", after=10)
P(d, "Dr. Marcus Ising", after=2)
P(d, "Associate Editor, Journal of Psychiatric Research", after=10)
P(d, "Dear Dr. Ising,", after=6)
for t in [
    f"Please find enclosed the second revision of manuscript "
    f"JPSYCHIATRRES-D-26-01063R1, \"{TITLE}\".",

    "Both reviewers converged on the same underlying problem, which is that the manuscript "
    "relied on a distinction it never stated plainly enough, and that one methodological "
    "choice was left without provenance. Both are fair, and both are addressed in full. "
    "The two modes of co-expression change are now named with one consistent pair of terms "
    "and defined in the abstract, introduction, discussion and conclusions, with a "
    "per-cohort statement of which mode was observed. The rationale for the "
    "within-condition null is broken out into plain language. The cell-type result is "
    "elevated into the abstract, a dedicated results subsection, and the discussion.",

    "Reviewer 2's request for the marker panel's provenance led to the largest addition. "
    "The panel is now listed in full and its provenance is stated plainly: it was "
    "assembled for this study and was not taken from a published signature matrix. For "
    "the directional test we therefore replaced it as the primary adjustment with the "
    "published Human Protein Atlas blood lineage panel, and repeated the test under "
    "twelve adjustments in all. Under both marker panels the one directional signal is no "
    f"longer significant. {N.words(len(N.SIG_ADJ)).capitalize()} of the twelve "
    "adjustments, including three of the four that use no marker genes, leave it "
    "significant. We "
    "report that plainly, and the conclusion is narrowed accordingly: the signal is "
    "consistent with leukocyte composition under marker-based adjustment and is not "
    "resolved. That request produced a more specific and more cautious result than the "
    "one it questioned, and we are grateful for it.",

    "I must also draw your attention to a correction that neither reviewer raised and "
    "that I found while re-verifying every input for this revision. The military dataset "
    f"(GSE81761) is {N.RM['n_arrays']} arrays from {N.RM['n_subjects']} service members, "
    "with follow-up samples from the same people, and every earlier version of the "
    "manuscript treated those arrays as independent participants. I corrected the unit of "
    f"analysis to one baseline sample per subject ({N.N_CTRL[N.MIL]} controls, "
    f"{N.N_PTSD[N.MIL]} PTSD) and recomputed every result for that cohort. The numbers for "
    "that cohort have changed throughout. The main reading of the paper is unchanged, but "
    "two statements are weaker: the military cohort's overall index is now nominally "
    f"different from its null (p = {N.WJ[N.MIL]['perm_p']:.3f}, uncorrected), and sign "
    f"preservation among meaningful correlations is at least {N.SIGN_KEPT_MIN:.1f}%, not "
    "over 99%, in every cohort. A sensitivity analysis on all arrays with labels "
    "permuted by subject gives the same directional result. The response letter sets out "
    "old and new values side by side. If you judge that this correction warrants a "
    "further look by the reviewers, I would welcome it.",

    "The same pass corrected two dataset attributions and three reference entries, each "
    "verified against PubMed and listed in the response letter. Two further corrections "
    "were also author-initiated. The generative AI declaration has been replaced, because "
    "its previous wording understated the drafting assistance actually used. Separately, "
    "supplementary strata that carried p-values computed on too few events to support "
    "inference now report event counts and withhold the statistic.",

    "Reviewer 2 also noted that the writing was hard to read. We have not argued the point. "
    "The manuscript has been rewritten with shorter sentences and the Methods split so that "
    "each subsection covers a single operation.",

    "The manuscript is original, is not under consideration elsewhere, and uses only "
    "publicly available de-identified data. The author declares no competing interests "
    "beyond founding Inner Architecture LLC, and the work received no external funding.",
]:
    P(d, t, after=6)
P(d, "Thank you for the opportunity to revise.", after=10)
P(d, "Sincerely,", after=2)
P(d, "Drake H. Harbert", after=0)
d.save(os.path.join(HERE, "Cover_Letter.docx"))

# ------------------------------- Declaration of Interest -------------------------------
d = newdoc()
P(d, "Declaration of Competing Interest", bold=True, after=6)
P(d, "The author is the founder of Inner Architecture LLC, Canton, OH. The author declares "
     "no other competing interests. This research received no external funding.", after=0)
d.save(os.path.join(HERE, "Declaration_of_Interest.docx"))

print("WROTE Title_Page, Abstract, Highlights, Cover_Letter, Declaration_of_Interest")
print(f"  abstract paragraphs extracted from manuscript: {len(ABSTRACT)}")
print(f"  highlights extracted from manuscript: {len(HIGHLIGHTS)}")
