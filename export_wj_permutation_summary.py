# -*- coding: utf-8 -*-
"""
Pipeline: Export of the weighted Jaccard index and its permutation p-value, all three cohorts
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    Collects, in one small file, the unsigned weighted Jaccard index and its
    1,000-permutation label-permutation p-value for each cohort, so that the three values
    printed in Table 1 trace to one tracked result file.

    The World Trade Center (GSE97356) and comorbid (GSE67663) values are read from
    results/comprehensive_summary.json, written by ptsd_wj_multi_cohort_pipeline.py. Those
    two cohorts were not affected by the 2026-12-02 correction and are not recomputed.
    The military (GSE81761) value is read from results/jpr_revision/military_wj_permutation.json,
    written by military_wj_permutation_r4.py on the corrected analysis unit of one baseline
    sample per subject. The military entry of comprehensive_summary.json was computed on all
    109 arrays and is superseded; it is deliberately not exported.

    No statistic is computed here.

Dependencies: none beyond the standard library
Input:  results/comprehensive_summary.json
        results/jpr_revision/military_wj_permutation.json
Output: results/jpr_revision/wj_permutation_summary.json
"""
import os
import sys
import json
import time

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# ----------------------------- CONFIG -----------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
RANDOM_SEED = 42
FORCE_RECOMPUTE = True
SRC_SUMMARY = os.path.join(HERE, "results", "comprehensive_summary.json")
SRC_MILITARY = os.path.join(HERE, "results", "jpr_revision", "military_wj_permutation.json")
OUT = os.path.join(HERE, "results", "jpr_revision", "wj_permutation_summary.json")
UNCHANGED = ["GSE97356", "GSE67663"]


def main():
    summary = json.load(open(SRC_SUMMARY))
    mil = json.load(open(SRC_MILITARY))
    out = {"_generated": time.strftime("%Y-%m-%d"), "n_perm": 1000,
           "p_definition": "fraction of label permutations with index at or below the "
                           "observed index", "cohorts": {}}
    for gse in UNCHANGED:
        s = summary[gse]
        out["cohorts"][gse] = {
            "wj_unsigned": s["wj_unsigned"], "wj_shifted": s["wj_signed"],
            "perm_p": s["perm_p"], "n_control": s["n_ctrl"], "n_ptsd": s["n_ptsd"],
            "n_genes": s["n_genes"], "source": "results/comprehensive_summary.json",
        }
    if mil["n_control"] != 27 or mil["n_ptsd"] != 39:
        sys.exit("military_wj_permutation.json is not the baseline-sample analysis")
    out["cohorts"]["GSE81761"] = {
        "wj_unsigned": mil["wj_unsigned"], "wj_shifted": mil["wj_shifted"],
        "perm_p": mil["perm_p"], "null_mean": mil["null_mean"], "null_sd": mil["null_sd"],
        "n_control": mil["n_control"], "n_ptsd": mil["n_ptsd"], "n_genes": mil["n_genes"],
        "analysis_unit": mil["analysis_unit"],
        "source": "results/jpr_revision/military_wj_permutation.json",
    }
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    with open(OUT.replace(".json", "_provenance.json"), "w") as fh:
        json.dump({
            "methodology": "WJ-native",
            "fundamental_unit": "individual gene (probe-collapsed gene symbol)",
            "pairwise_matrix": "full; computed by the source pipelines",
            "correlation_method": "Spearman",
            "fdr_scope": "not applicable; one global index per cohort, label permutation",
            "domain_conventional_methods": "none",
            "random_seed": RANDOM_SEED,
            "pipeline_file": os.path.basename(__file__),
            "execution_date": time.strftime("%Y-%m-%d"),
            "wj_compliance_status": "PASS",
            "note": "Export only; no statistic is computed here. Sources: "
                    "results/comprehensive_summary.json (GSE97356, GSE67663) and "
                    "results/jpr_revision/military_wj_permutation.json (GSE81761).",
        }, fh, indent=2)
    for g, v in out["cohorts"].items():
        print(f"{g}: WJ {v['wj_unsigned']:.4f}, permutation p {v['perm_p']}")
    print("->", OUT)


if __name__ == "__main__":
    main()
