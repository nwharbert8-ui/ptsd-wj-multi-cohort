# -*- coding: utf-8 -*-
"""
Pipeline: Shared result loader for the R4 submission build scripts
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    Every number printed in the R4 manuscript, tables, response letter and cover letter is
    read from the pipeline result files through this module, so the text cannot drift from
    the analysis. Before 2026-12-02 several build scripts carried typed numbers; when the
    military cohort was corrected to one baseline sample per subject, each of those would
    have had to be found and retyped by hand. They are now derived here.

    The module also asserts that the result files describe the corrected analysis
    (27 controls, 39 PTSD in GSE81761) and refuses to build otherwise.

Dependencies: none beyond the standard library
Input:  ../results/jpr_revision/wj_permutation_summary.json
        ../results/jpr_revision/jpr_revision_results.json
        ../results/jpr_round2/round2_results_full.json
        ../results/jpr_round2/celltype_robustness_r4.json
        ../results/jpr_round2/military_localization.json
        ../results/jpr_round2/crosscohort_magnitude.json
        ../results/jpr_round2/military_repeated_measures_sensitivity.json
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
R1 = os.path.join(BASE, "results", "jpr_revision")
R2 = os.path.join(BASE, "results", "jpr_round2")

WTC, MIL, COM = "GSE97356", "GSE81761", "GSE67663"
ORDER = [WTC, MIL, COM]
INTERP = ["0.0", "0.05", "0.1", "0.2", "0.3"]      # strata used for interpretation
MIN_FLIP_EVENTS = 100
POPNAMES = {"CD4_T": "CD4 T-cell", "CD8_T": "CD8 T-cell", "B": "B-cell",
            "NK": "natural killer", "Mono": "monocyte", "Neut": "neutrophil"}


def _load(folder, name):
    p = os.path.join(folder, name)
    if not os.path.exists(p):
        sys.exit(f"missing result file {p}")
    return json.load(open(p))


WJ = _load(R1, "wj_permutation_summary.json")["cohorts"]
REV = {r["gse_id"]: r for r in _load(R1, "jpr_revision_results.json")}
FULL = _load(R2, "round2_results_full.json")
ROB = _load(R2, "celltype_robustness_r4.json")
LOC = _load(R2, "military_localization.json")
CC = _load(R2, "crosscohort_magnitude.json")
RM = _load(R2, "military_repeated_measures_sensitivity.json")
RES = ROB["results"]

# ---- the corrected military analysis must be the one on disk, everywhere ----
for label, nc, npt in [
    ("wj_permutation_summary", WJ[MIL]["n_control"], WJ[MIL]["n_ptsd"]),
    ("jpr_revision_results", REV[MIL]["n_ctrl"], REV[MIL]["n_ptsd"]),
    ("round2_results_full", FULL[MIL]["n_ctrl"], FULL[MIL]["n_ptsd"]),
    ("celltype_robustness_r4", ROB["n_control"], ROB["n_ptsd"]),
]:
    if (nc, npt) != (27, 39):
        sys.exit(f"{label} holds a military analysis with {nc} controls and {npt} PTSD, "
                 f"not the corrected 27 and 39. Re-run run_military_baseline_reanalysis.py.")
if RM["n_arrays"] != 109 or RM["n_subjects"] != 67:
    sys.exit("repeated-measures sensitivity file is not the 109-array, 67-subject run")
for need in ["raw", "marker_all", "hpa_lineage", "pc1", "pc2", "pc5", "pc10"]:
    if need not in RES:
        sys.exit(f"celltype_robustness_r4.json lacks configuration {need}")

N_CTRL = {g: FULL[g]["n_ctrl"] for g in ORDER}
N_PTSD = {g: FULL[g]["n_ptsd"] for g in ORDER}
N_TOTAL = {g: N_CTRL[g] + N_PTSD[g] for g in ORDER}
N_GENES = {g: FULL[g]["n_genes"] for g in ORDER}


def sf(gse, thr):
    """Primary (1,000-permutation) sign-flip row for a cohort at a threshold string."""
    for s in FULL[gse]["sign_flip_within_condition"]:
        if abs(s["min_abs_r"] - float(thr)) < 1e-9:
            return s
    raise KeyError((gse, thr))


def sf_testable(gse, thr):
    return sf(gse, thr)["n_flip"] >= MIN_FLIP_EVENTS


def sf_p_range(gse, strata=INTERP):
    ps = [sf(gse, t)["p_obs_ge_null"] for t in strata if sf_testable(gse, t)]
    return min(ps), max(ps)


def cfg_p(cfg, thr="0.2"):
    c = RES[cfg][thr]
    return None if c["underpowered"] else c["p_obs_ge_null"]


def cfg_p_range(cfgs, strata=INTERP):
    if isinstance(cfgs, str):
        cfgs = [cfgs]
    ps = [cfg_p(c, t) for c in cfgs for t in strata if cfg_p(c, t) is not None]
    return min(ps), max(ps)


LOO = sorted(k for k in RES if k.startswith("loo_"))
PCS = sorted((k for k in RES if k.startswith("pc")), key=lambda s: int(s[2:]))
ADJ = [k for k in RES if k != "raw"]
SIG_ADJ = [k for k in ADJ if cfg_p(k) is not None and cfg_p(k) < 0.05]
LOO_SIG = [k for k in LOO if cfg_p(k) is not None and cfg_p(k) < 0.05]
PC_SIG = [k for k in PCS if cfg_p(k) is not None and cfg_p(k) < 0.05]
PC_NS = [k for k in PCS if k not in PC_SIG]

N_MARKERS = sum(len(v) for v in ROB["marker_panel"].values())
N_MARKERS_PRESENT = sum(v["n_present"] for v in ROB["marker_coverage"].values())
HPA_COV = ROB["hpa_panel"]["coverage_on_platform"]
HPA_IN = sum(v["n_in_panel"] for v in HPA_COV.values())
HPA_ON = sum(v["n_on_platform"] for v in HPA_COV.values())

SIGN_KEPT_MIN = min(100 - sf(g, "0.2")["obs_pvc_pct"] for g in ORDER)   # percent
CC_RAW_MAX = max(abs(v["spearman"]) for v in CC["raw_concordance"].values())
CC_ADJ_MAX = max(abs(v["spearman"]) for v in CC["celltype_adjusted_concordance"].values())
CC_N_SIG = sum(1 for grp in ("raw_concordance", "celltype_adjusted_concordance")
               for v in CC[grp].values() if v["perm_p"] < 0.05)
CC_N = sum(len(CC[grp]) for grp in ("raw_concordance", "celltype_adjusted_concordance"))


def fkbp5_p(gse):
    return REV[gse]["perm_diff_corr"]["FKBP5"]["perm_p"]


def _half_up(x, nd):
    """Round half up on the decimal value as stored, so 0.5395 prints as 0.540."""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(str(x)).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP))


def p3(x):
    return _half_up(x, 3)


def p2(x):
    return _half_up(x, 2)


def words(n):
    return {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven",
            8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve",
            13: "thirteen"}.get(n, str(n))


def join_and(items):
    items = [str(i) for i in items]
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return ", ".join(items[:-1]) + f", and {items[-1]}"


if __name__ == "__main__":
    print("military WJ", WJ[MIL]["wj_unsigned"], "p", WJ[MIL]["perm_p"])
    print("sign kept at 0.2, minimum over cohorts:", round(SIGN_KEPT_MIN, 3))
    print("primary military p range:", sf_p_range(MIL))
    print("raw(400)", cfg_p_range("raw"), "hpa", cfg_p_range("hpa_lineage"),
          "marker", cfg_p_range("marker_all"))
    print("significant adjusted configs at 0.2:", SIG_ADJ)
    print("HPA on platform", HPA_ON, "of", HPA_IN)
    print("cross-cohort max raw", CC_RAW_MAX, "adj", CC_ADJ_MAX, "n sig", CC_N_SIG, "of", CC_N)
