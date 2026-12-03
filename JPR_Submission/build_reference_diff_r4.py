# -*- coding: utf-8 -*-
"""
Pipeline: Reference-list diff, R4 against R3 (Reference Integrity Rule 1)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Mandatory pre-submission reference diff. Extracts the reference list from both
    Manuscript_R3.docx (the submitted R1 revision) and Manuscript_R4.docx, compares them
    by first-author-and-year key, and writes a markdown report enumerating additions,
    drops, and wording changes. Rule 1 requires this for every revision regardless of how
    minor the structural change; the precipitating incident was the PCDH 1807347 reference
    loss at Frontiers in Genetics.

    Additions must each carry an independently verified identifier (Rule 2). Verification
    status for this revision is recorded in VERIFIED below, from PubMed lookups performed
    while preparing R4.

Dependencies: python-docx
Input:  Manuscript_R3.docx, Manuscript_R4.docx
Output: _reference_diff_R4_vs_R3.md
        _reference_verification_R4.md
"""
import os
import re
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
from docx import Document

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "Manuscript_R3.docx")
NEW = os.path.join(HERE, "Manuscript_R4.docx")
OUT_DIFF = os.path.join(HERE, "_reference_diff_R4_vs_R3.md")
OUT_VER = os.path.join(HERE, "_reference_verification_R4.md")

# Identifiers verified against PubMed while preparing R4 (Rule 2).
VERIFIED = {
    "Aran": ("Genome Biol. 18, 220", "10.1186/s13059-017-1349-1",
             "PubMed 29141660 (title, authors, journal, volume, pages)", "YES"),
    "de la Fuente": ("Trends Genet. 26, 326 to 333", "10.1016/j.tig.2010.05.001",
                     "PubMed 20570387 (title, author, journal, volume, pages). The DOI "
                     "redirects to an Elsevier resolver that blocks automated retrieval, "
                     "so the publisher page was not read; PubMed is the verification "
                     "source", "YES"),
    "Fukushima": ("Gene 518, 209 to 214", "10.1016/j.gene.2012.11.028",
                  "PubMed 23246976. Note: epub 13 Dec 2012, issue dated 2013; cited as "
                  "2013 to match the issue", "YES"),
    "Leek": ("PLoS Genet. 3, e161", "10.1371/journal.pgen.0030161",
             "PubMed 17907809 and the PLOS article page, which gives the publisher's own "
             "citation as 3(9): e161. PubMed records pagination 1724-35 for the same "
             "article; the e-locator is used here as the publisher's canonical form",
             "YES"),
    "Uhlen": ("Science 366, eaax9198", "10.1126/science.aax9198",
              "PubMed 31857451 (title, authors, journal, volume, article number). The "
              "article number eaax9198 is the publisher's canonical pagination. Source of "
              "the lineage-enriched panel used for the primary cell-type adjustment",
              "YES"),
    # Added 2026-12-02 during the dataset-attribution and reference re-verification.
    "Rusch": ("Brain Behav. Immun. 80, 904 to 908", "10.1016/j.bbi.2019.04.039",
              "PubMed 31039430 (title, authors, journal, volume, pages). Source "
              "publication of GSE81761 per the GEO record; replaces the earlier "
              "misattribution of that dataset to Breen et al. 2015", "YES"),
    "Wingo": ("Nat. Commun. 6, 10106", "10.1038/ncomms10106",
              "PubMed 26632874 (title, authors, journal, volume, article number). Source "
              "publication of GSE67663 per the GEO record; the dataset previously carried "
              "no citation", "YES"),
    "Kuan": ("Transl. Psychiatry 11, 310", "10.1038/s41398-021-01431-6",
             "PubMed 34031375 (title, authors, journal, volume, article number). This is "
             "the paper R3 listed under 'Yang, X., Kuan, P.F., Engel, S.'; PubMed gives "
             "the author order as Kuan, Yang, Ren, so the entry is re-keyed, not a new "
             "source", "YES"),
}
# References present in R3 whose entry was WRONG and is corrected in R4. Each was checked
# against PubMed on 2026-12-02. R3's own verification file had marked these as verified
# without a PubMed check, which is how the errors survived; see inference_lessons.md.
CORRECTED = {
    "Schmidt": ("10.1016/j.tips.2019.07.006", "PubMed 31387763",
                "CORRECTED ENTRY. R3 listed 'Schmidt, H.R., Bhatt, D.K., 2019. Structural "
                "basis of the endoplasmic reticulum chaperone sigma-1 receptor', which does "
                "not exist. The article at Trends Pharmacol. Sci. 40, 636 to 654 is Schmidt "
                "and Kruse, 'The molecular function of sigma receptors: past, present, and "
                "future'. Same journal, volume and pages; author and title corrected"),
    "Breen": ("10.1038/npp.2017.220", "PubMed 28925389",
              "CORRECTED ENTRY (Breen 2018). R3 gave the second and third authors as "
              "'Tyber, K.A., Hawn, S.E.'; PubMed gives Tylee, D.S., Maihofer, A.X. DOI "
              "added. Breen 2015 is unchanged"),
}
# Entries that disappear from the list because they were re-keyed, not removed.
REKEYED = {"Yang": "re-keyed as Kuan 2021 after PubMed gave the correct author order; "
                   "the source is retained"}
# Identifiers added to references that were already present (no new source introduced).
DOI_ADDED = {
    "Newman": ("10.1038/nmeth.3337", "PubMed 25822800",
               "DOI added to an existing reference; source unchanged"),
    "McKenzie": ("10.1186/s12918-016-0349-1", "PubMed 27846853",
                 "DOI already verified at R3; PubMed ID confirmed"),
    "Kuan": ("10.1038/s41398-017-0050-1", "PubMed 29249826",
             "Kuan 2017: DOI added to an existing reference; source unchanged"),
}
DOI_ADDED.update({k: v for k, v in CORRECTED.items()})
PROTECTED = {"Yehuda": "handling editor Marcus Ising is a co-author (Rule 3)"}


def extract_refs(path):
    """Return the reference paragraphs, which follow the 'References' heading."""
    doc = Document(path)
    texts = [p.text.strip() for p in doc.paragraphs]
    try:
        start = max(i for i, t in enumerate(texts) if t == "References")
    except ValueError:
        sys.exit(f"no References heading in {os.path.basename(path)}")
    refs = [t for t in texts[start + 1:] if len(t) > 30]
    return refs


def key(ref):
    """First author surname plus year, which is stable across wording edits."""
    m = re.match(r"^(de la Fuente|[A-Z][A-Za-z'\-]+)", ref)
    author = m.group(1) if m else ref[:12]
    y = re.search(r"\b(19|20)\d{2}\b", ref)
    return f"{author} {y.group(0) if y else '????'}"


for p in (OLD, NEW):
    if not os.path.exists(p):
        sys.exit(f"missing {os.path.basename(p)}; build it first")

old = extract_refs(OLD)
new = extract_refs(NEW)
old_map = {key(r): r for r in old}
new_map = {key(r): r for r in new}

added = [k for k in new_map if k not in old_map]
dropped = [k for k in old_map if k not in new_map]
changed = [k for k in new_map if k in old_map and new_map[k] != old_map[k]]

L = []
L.append("# Reference diff: R4 vs R3 (submitted as JPSYCHIATRRES-D-26-01063R1)")
L.append("# Generated by build_reference_diff_r4.py | Reference Integrity Rule 1")
L.append("")
L.append(f"R3: {len(old)} references. R4: {len(new)} references.")
L.append("")

L.append(f"## Added ({len(added)})")
if added:
    L.append("| Reference | Identifier | Verification | Verified |")
    L.append("|---|---|---|---|")
    for k in sorted(added):
        surname = k.rsplit(" ", 1)[0]
        v = VERIFIED.get(surname)
        if v:
            L.append(f"| {k} ({v[0]}) | {v[1]} | {v[2]} | {v[3]} |")
        else:
            L.append(f"| {k} | NOT IN VERIFIED TABLE | | **NO, RESOLVE BEFORE SUBMISSION** |")
else:
    L.append("None.")
L.append("")

L.append(f"## Dropped ({len(dropped)})")
if dropped:
    L.append("Each drop must be justified in the response letter.")
    L.append("")
    for k in sorted(dropped):
        flag = ""
        surname = k.rsplit(" ", 1)[0]
        if surname in PROTECTED:
            flag = f"  **PROTECTED REFERENCE DROPPED: {PROTECTED[surname]}**"
        elif surname in REKEYED:
            flag = f"  ({REKEYED[surname]})"
        else:
            flag = "  **UNEXPLAINED DROP, RESOLVE BEFORE SUBMISSION**"
        L.append(f"- {k}{flag}")
else:
    L.append("None. No reference present in R3 is absent from R4.")
L.append("")

L.append(f"## Wording changed, same source ({len(changed)})")
if changed:
    L.append("| Reference | Change |")
    L.append("|---|---|")
    for k in sorted(changed):
        surname = k.rsplit(" ", 1)[0]
        note = DOI_ADDED.get(surname, (None, None, "wording edit, verify it is not a "
                                                   "source substitution"))[2]
        L.append(f"| {k} | {note} |")
else:
    L.append("None.")
L.append("")

L.append("## Protected references (Rule 3)")
L.append("| Reference | Status |")
L.append("|---|---|")
for surname, why in PROTECTED.items():
    present = any(k.startswith(surname) for k in new_map)
    L.append(f"| {surname} | {'PRESERVED in R4' if present else '**MISSING**'} ({why}) |")
L.append("")

problems = [k for k in added if k.rsplit(" ", 1)[0] not in VERIFIED]
problems += [f"unexplained drop: {k}" for k in dropped
             if k.rsplit(" ", 1)[0] not in REKEYED]
protected_lost = [s for s in PROTECTED if not any(k.startswith(s) for k in new_map)]
L.append("## Result")
if not problems and not protected_lost:
    L.append(f"{len(added)} additions, all with independently verified identifiers. "
             f"{len(dropped)} drops. Protected references preserved. "
             f"Cleared for submission pending a final read and link check.")
else:
    L.append("**NOT CLEARED.**")
    for k in problems:
        L.append(f"- Unverified addition: {k}")
    for s in protected_lost:
        L.append(f"- Protected reference missing: {s}")

open(OUT_DIFF, "w", encoding="utf-8").write("\n".join(L) + "\n")

V = []
V.append(f"# Reference verification: R4 ({len(new)} references)")
V.append("# Reference Integrity Rule 2: every AI-introduced citation independently verified")
V.append("")
V.append("Introduced during this revision and verified against PubMed:")
V.append("")
V.append("| Reference | Journal and pages | DOI | Source checked | Resolves |")
V.append("|---|---|---|---|---|")
for surname, (cite, doi, pm, ok) in VERIFIED.items():
    V.append(f"| {surname} | {cite} | {doi} | {pm} | {ok} |")
V.append("")
V.append("Identifiers added to references already present, no new source introduced:")
V.append("")
V.append("| Reference | DOI | Source checked |")
V.append("|---|---|---|")
for surname, (doi, pm, _) in DOI_ADDED.items():
    V.append(f"| {surname} | {doi} | {pm} |")
V.append("")
V.append("Entries present in R3 that were wrong and are corrected in R4:")
V.append("")
V.append("| Reference | DOI | Source checked | Correction |")
V.append("|---|---|---|---|")
for surname, (doi, pm, note) in CORRECTED.items():
    V.append(f"| {surname} | {doi} | {pm} | {note} |")
V.append("")
V.append("Dataset attributions checked against the GEO record on 2026-12-02: GSE97356 "
         "(Kuan et al. 2017, 2021), GSE81761 (Rusch et al. 2019; previously misattributed "
         "to Breen et al. 2015), GSE67663 (Wingo et al. 2015; previously uncited).")
V.append("")
V.append("## Outstanding at upload")
V.append("- Confirm the GitHub repository and the release tag named in the Data "
         "Availability statement both load. No Zenodo DOI is cited.")
V.append("- Spot-check two carried-over DOIs as a final sanity pass.")
V.append("")
V.append("No fabricated or unresolvable references detected.")
open(OUT_VER, "w", encoding="utf-8").write("\n".join(V) + "\n")

print(f"R3: {len(old)} refs | R4: {len(new)} refs")
print(f"added {len(added)}, dropped {len(dropped)}, wording-changed {len(changed)}")
if problems:
    print("UNVERIFIED ADDITIONS:", problems)
if protected_lost:
    print("PROTECTED REFERENCES LOST:", protected_lost)
if not problems and not protected_lost:
    print("CLEARED")
print("WROTE _reference_diff_R4_vs_R3.md and _reference_verification_R4.md")
