# -*- coding: utf-8 -*-
"""
Pipeline: Marked-up manuscript for JPR R4 (changes relative to the submitted R1 revision)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    Builds a marked-up copy of the manuscript showing every change between
    Manuscript_R3.docx, which is the file the journal holds as JPSYCHIATRRES-D-26-01063R1,
    and Manuscript_R4.docx, the second revision. Added text is green and underlined;
    deleted text is red with strikethrough. The comparison is word-level across the whole
    document, with paragraph boundaries treated as tokens so moved breaks are visible.

    Run after build_manuscript_r4.py. The marked copy is generated from the two built
    files, so it cannot drift from what is actually submitted.

Dependencies: python-docx
Input:  Manuscript_R3.docx, Manuscript_R4.docx
Output: Manuscript_R4_TrackChanges.docx
"""
import os
import sys
import difflib

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document
from docx.shared import Pt, Inches, RGBColor

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "Manuscript_R3.docx")
NEW = os.path.join(HERE, "Manuscript_R4.docx")
OUT = os.path.join(HERE, "Manuscript_R4_TrackChanges.docx")
BREAK = "¶"

for p in (OLD, NEW):
    if not os.path.exists(p):
        sys.exit(f"missing {os.path.basename(p)}; build it first")


def tokens(path):
    out = []
    for par in Document(path).paragraphs:
        t = par.text.strip()
        if not t:
            continue
        out.extend(t.split())
        out.append(BREAK)
    return out


a = tokens(OLD)
b = tokens(NEW)
sm = difflib.SequenceMatcher(None, a, b, autojunk=False)

doc = Document()
for s in doc.sections:
    s.top_margin = s.bottom_margin = Inches(1.0)
    s.left_margin = s.right_margin = Inches(1.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(12)

GREEN = RGBColor(0x00, 0x70, 0x30)
RED = RGBColor(0xB0, 0x00, 0x00)

head = doc.add_paragraph()
r = head.add_run("Marked-up manuscript: second revision against the submitted first revision "
                 "(JPSYCHIATRRES-D-26-01063R1). Green underlined text was added. Red "
                 "struck-through text was deleted.")
r.italic = True
r.font.size = Pt(11)

state = {"par": doc.add_paragraph()}
counts = {"equal": 0, "insert": 0, "delete": 0}


def emit(words, kind):
    for w in words:
        if w == BREAK:
            if kind == "delete":
                # a removed paragraph break is shown inline so the new flow stays readable
                run = state["par"].add_run(" [break removed] ")
                run.font.color.rgb = RED
                run.font.strike = True
                run.font.size = Pt(9)
            else:
                state["par"] = doc.add_paragraph()
            continue
        run = state["par"].add_run(w + " ")
        run.font.name = "Times New Roman"
        run.font.size = Pt(12)
        if kind == "insert":
            run.font.color.rgb = GREEN
            run.font.underline = True
        elif kind == "delete":
            run.font.color.rgb = RED
            run.font.strike = True
        counts[kind] += 1


for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if tag == "equal":
        emit(a[i1:i2], "equal")
    elif tag == "delete":
        emit(a[i1:i2], "delete")
    elif tag == "insert":
        emit(b[j1:j2], "insert")
    else:
        emit(a[i1:i2], "delete")
        emit(b[j1:j2], "insert")

doc.save(OUT)
print("WROTE Manuscript_R4_TrackChanges.docx")
print(f"  words unchanged {counts['equal']:,}, added {counts['insert']:,}, "
      f"deleted {counts['delete']:,}")
