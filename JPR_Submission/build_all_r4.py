# -*- coding: utf-8 -*-
"""
Pipeline: Build the complete R4 submission package in dependency order
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Runs every R4 build script in the order their dependencies require, then prints a
    pre-submission checklist. Requires that celltype_robustness_r4.py has already
    completed, since the manuscript, the response letter and Supplementary Tables S2, S4
    and S5 all read its output.

    Order matters. The manuscript must exist before the separate Abstract and Highlights
    files are built, because those are extracted from it rather than maintained
    separately, and before the reference diff, which compares it against R3.

Dependencies: python-docx, numpy, matplotlib
Output: the full JPR_Submission package
"""
import os
import sys
import subprocess

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
ROB = os.path.join(BASE, "results", "jpr_round2", "celltype_robustness_r4.json")

STEPS = [
    ("Supplementary Table S1 (corrected)", "build_supp_table_s1_r4.py"),
    ("Supplementary Tables S2, S4, S5, S6", "build_supp_tables_r4.py"),
    ("Table 1, Table 2, Supplementary S3", "build_main_tables_r4.py"),
    ("Figure 1 (corrected)",               "make_fig_signflip_r4.py"),
    ("Manuscript R4",                      "build_manuscript_r4.py"),
    ("Marked-up manuscript, R4 against R3", "build_trackchanges_r4.py"),
    ("Separate submission files",          "build_submission_extras_r4.py"),
    ("Response to Reviewers R4",           "build_response_r4.py"),
    ("Supplementary legends, CSV retirement", "build_supp_legends_r4.py"),
    ("Reference diff and verification",    "build_reference_diff_r4.py"),
]


def main():
    if not os.path.exists(ROB):
        sys.exit("celltype_robustness_r4.json not found.\n"
                 "Run:  python celltype_robustness_r4.py\n"
                 "It takes roughly five hours at N_PERM=400 across twelve configurations.")

    failures = []
    for label, script in STEPS:
        print("\n" + "=" * 74)
        print(f"  {label}  ({script})")
        print("=" * 74)
        r = subprocess.run([sys.executable, os.path.join(HERE, script)],
                           cwd=HERE, capture_output=True, text=True,
                           encoding="utf-8", errors="replace")
        if r.stdout:
            print(r.stdout.rstrip())
        if r.returncode != 0:
            failures.append(label)
            print(f"  FAILED (exit {r.returncode})")
            if r.stderr:
                print(r.stderr.rstrip()[-2500:])

    print("\n" + "=" * 74)
    if failures:
        print("BUILD INCOMPLETE. Failed steps:")
        for f in failures:
            print(f"  - {f}")
        print("=" * 74)
        return 1

    # The code-archive blockers are the only ones whose state this script can read, so
    # they are reported from the flag rather than printed unconditionally. A checklist
    # that tells the author to redo finished work stops being read.
    src = open(os.path.join(HERE, "build_manuscript_r4.py"), encoding="utf-8").read()
    released = "\nCODE_RELEASE_CONFIRMED = True" in src
    if released:
        release_lines = [
            "",
            "CODE ARCHIVE: CLEARED",
            "  [x] Release v2.0.2 pushed and published, GitHub only, no Zenodo (a DOI'd",
            "      archive left the output standard on 2026-08-17 because the unresolved",
            "      placeholder was itself a submission risk).",
            "  [x] CODE_RELEASE_CONFIRMED = True, so the Data Availability statement is",
            "      no longer claiming a tag that does not exist.",
            "  [ ] Still confirm by eye that the released tree reproduces this build, and",
            "      that v1.0.0 is described as superseded rather than silently left to look",
            "      current.",
            "",
        ]
    else:
        release_lines = [
            "",
            "BLOCKERS, must be cleared before upload",
            "  [ ] Push the current pipelines and build scripts to the public repository and",
            "      cut release v2.0.2. The existing tag v2.0.1 predates the 2026-12-02",
            "      correction of the military cohort to one baseline sample per subject",
            "      and does NOT reproduce this manuscript. GitHub release only, no",
            "      Zenodo: a DOI'd archive was removed from the output standard on",
            "      2026-08-17 because the unresolved placeholder was itself a risk.",
            "  [ ] Set CODE_RELEASE_CONFIRMED = True in build_manuscript_r4.py and rebuild.",
            "  [ ] Update the GitHub repository description if it still names the wrong",
            "      journal.",
            "",
        ]
    print("  BUILD COMPLETE. PRE-SUBMISSION CHECKLIST")
    print("=" * 74)
    for line in release_lines + [
        "READ-THROUGH, author only",
        "  [ ] Read Manuscript_R4.docx aloud end to end. This is the check for the",
        "      readability complaint; nothing automated substitutes for it.",
        "  [ ] Confirm the Results 3.4 robustness paragraph matches Supplementary Table S5.",
        "  [ ] Confirm the AI declaration names the correct model versions.",
        "",
        "VERIFY",
        "  [ ] _reference_diff_R4_vs_R3.md reports CLEARED.",
        "  [ ] Yehuda et al. 2009 is present (handling editor is a co-author).",
        "  [ ] Spot-check two carried-over DOIs resolve.",
        "  [ ] Figure 1 shows no asterisk on any open marker.",
        "",
        "UPLOAD SET",
        "  Manuscript_R4.docx, Manuscript_R4_TrackChanges.docx,",
        "  Response_to_Reviewers_R4.docx, Cover_Letter.docx,",
        "  Title_Page.docx, Abstract.docx, Highlights.docx, Declaration_of_Interest.docx,",
        "  Ethics_Statement.docx, Main_Figures/Figure1*.pdf, Main_Tables/Table1-2.docx,",
        "  Supplementary_Tables/S1, S2, S3, S4, S5, S6, Supplementary_Table_Legends.docx",
        "",
        "  Do NOT upload Supplementary_Tables/_superseded_original_submission/. Those",
        "  CSVs are from the pre-reframe analysis and report Fisher z-tests, FDR pair",
        "  p-values and bootstrap intervals that the manuscript now explicitly does not",
        "  use.",
    ]:
        print(line)
    print("=" * 74)
    return 0


if __name__ == "__main__":
    sys.exit(main())
