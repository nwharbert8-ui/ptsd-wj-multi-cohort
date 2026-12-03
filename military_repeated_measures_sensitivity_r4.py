# -*- coding: utf-8 -*-
"""
Pipeline: Repeated-measures sensitivity analysis for the military cohort directional test
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    GSE81761 holds 109 arrays from 67 service members: 66 baseline samples and 43
    follow-up samples from the same people. The primary analysis uses one baseline sample
    per subject. This pipeline asks whether the directional (sign-flip) result is specific
    to that choice, by using ALL 109 arrays with a null that respects the design:
    diagnostic labels are permuted at the SUBJECT level, so both samples from one person
    always carry the same permuted label. A sample-level permutation on these data is not
    valid, because samples from one subject are not exchangeable with samples from another.

    Subject-level permutation preserves the number of control and PTSD subjects but not
    the exact number of arrays per group, since subjects contribute one or two arrays. The
    realized array counts per permutation are recorded.

    The observed statistic mixes baseline and post-treatment arrays within each group,
    and the null is built from the same mixed arrays, so the effect of that mixing on the
    p-value has no simple direction. This is why the baseline-only analysis is primary and
    this one is a sensitivity check.

    No cell-type adjustment is applied here. The purpose is only to check the unadjusted
    directional excess against a design-respecting null.

Dependencies: numpy, scipy, pandas
Input:  data/GSE81761 (through ptsd_wj_multi_cohort_pipeline.process_microarray_dataset)
Output: results/jpr_round2/military_repeated_measures_sensitivity.json
        results/jpr_round2/military_repeated_measures_sensitivity_provenance.json
"""
import os
import re
import sys
import json
import time
import gc
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ptsd_wj_multi_cohort_pipeline as pl
import celltype_robustness_r4 as base

# ----------------------------- CONFIG -----------------------------
GSE = "GSE81761"
GENE_CAP = 15000
N_PERM = int(os.environ.get("N_PERM", "400"))
RANDOM_SEED = 42
FORCE_RECOMPUTE = True
THRESH = base.THRESH
MIN_FLIP_EVENTS = base.MIN_FLIP_EVENTS
OUT_DIR = os.path.join(HERE, "results", "jpr_round2")
OUT_JSON = os.path.join(OUT_DIR, "military_repeated_measures_sensitivity.json")
OUT_PROV = os.path.join(OUT_DIR, "military_repeated_measures_sensitivity_provenance.json")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    np.random.seed(RANDOM_SEED)
    t0 = time.time()

    cfg = dict(pl.DATASETS[GSE])
    cfg.pop("sample_filter", None)          # all arrays, both timepoints
    e, m = pl.process_microarray_dataset(GSE, cfg)
    ids = m["sample_id"].values
    X = e[ids].values.astype(np.float64)
    genes = list(e.index)
    X, genes = base.cap_genes(X, genes, GENE_CAP)

    subject = []
    for s in m["source_name"]:
        mm = re.search(r"[Ss]ubject\s+(\d+)", str(s))
        if mm is None:
            sys.exit(f"cannot parse a subject number from source_name {s!r}")
        subject.append(int(mm.group(1)))
    subject = np.array(subject)
    is_ptsd = (m["group"].values == "PTSD")
    usub = np.unique(subject)
    sub_lab = np.array([is_ptsd[subject == s][0] for s in usub])
    mixed = [int(s) for s in usub if len(set(is_ptsd[subject == s])) > 1]
    if mixed:
        sys.exit(f"subjects with a diagnosis that differs between samples: {mixed}")
    per_subject = np.array([(subject == s).sum() for s in usub])
    print(f"\n{GSE}: {len(genes)} genes, {X.shape[1]} arrays from {len(usub)} subjects "
          f"({int((~sub_lab).sum())} control, {int(sub_lab.sum())} PTSD subjects; "
          f"{int((per_subject == 2).sum())} subjects with two arrays), N_PERM={N_PERM}",
          flush=True)

    def counts_for(mask_ptsd):
        return base.stratified_flip_counts(base.rank_normalize(X[:, ~mask_ptsd]),
                                           base.rank_normalize(X[:, mask_ptsd]), THRESH)

    obs_counts = counts_for(is_ptsd)
    obs = base.flip_rates(obs_counts)

    rng = np.random.RandomState(RANDOM_SEED)
    null = {t: [] for t in THRESH}
    n_ptsd_arrays = []
    for p in range(N_PERM):
        lut = dict(zip(usub, rng.permutation(sub_lab)))
        mp = np.array([lut[s] for s in subject])
        n_ptsd_arrays.append(int(mp.sum()))
        r = base.flip_rates(counts_for(mp))
        for t in THRESH:
            null[t].append(r[t])
        if (p + 1) % 50 == 0:
            print(f"    {p + 1}/{N_PERM} subject-level permutations "
                  f"({(time.time() - t0) / 60:.1f} min)", flush=True)
        gc.collect()

    res = {}
    for t in THRESH:
        a = np.array(null[t], dtype=np.float64)
        pairs, flips = obs_counts[t]
        under = (pairs == 0) or (flips < MIN_FLIP_EVENTS)
        ov = obs[t]
        pval = None if (under or np.isnan(ov)) else round(
            float((np.sum(a[np.isfinite(a)] >= ov) + 1) / (np.isfinite(a).sum() + 1)), 5)
        res[str(t)] = {
            "n_pairs": pairs, "n_flip": flips,
            "obs_pct": None if np.isnan(ov) else round(100 * ov, 5),
            "null_mean_pct": round(100 * float(np.nanmean(a)), 5),
            "null_sd_pct": round(100 * float(np.nanstd(a)), 5),
            "excess_pct_points": None if np.isnan(ov) else round(
                100 * (ov - float(np.nanmean(a))), 5),
            "p_obs_ge_null": pval, "underpowered": bool(under),
        }
        print(f"  min|r| {t:.2f}: pairs {pairs:,} flips {flips:,} "
              f"obs {res[str(t)]['obs_pct']} null {res[str(t)]['null_mean_pct']} p {pval}",
              flush=True)

    # Hard-Stop #17. Subject-level permutation keeps the number of subjects per group but
    # not the number of arrays per group. If the null flip rate depended on that array
    # count, the null would not be matched to the observed configuration. The dependence is
    # measured, per stratum, as the Spearman correlation across permutations between the
    # permuted PTSD array count and the null flip rate, and the p-value is recomputed on
    # the permutations whose array count is within two of the observed count.
    from scipy.stats import spearmanr
    npa = np.array(n_ptsd_arrays)
    n_obs_ptsd = int(is_ptsd.sum())
    near = np.abs(npa - n_obs_ptsd) <= 2
    null_check = {"observed_ptsd_arrays": n_obs_ptsd,
                  "permutations_within_two_arrays": int(near.sum()), "per_stratum": {}}
    for t in THRESH:
        a = np.array(null[t], dtype=np.float64)
        rho = spearmanr(npa, a).correlation if np.nanstd(a) > 0 else float("nan")
        entry = {"spearman_array_count_vs_null_rate":
                 None if not np.isfinite(rho) else round(float(rho), 4)}
        if res[str(t)]["p_obs_ge_null"] is not None and near.sum() >= 50:
            entry["p_matched_array_count"] = round(
                float((np.sum(a[near] >= obs[t]) + 1) / (near.sum() + 1)), 5)
        null_check["per_stratum"][str(t)] = entry
    print("  null matching check:", json.dumps(null_check["per_stratum"]), flush=True)

    out = {
        "gse": GSE,
        "analysis_unit": "all arrays (baseline and follow-up); labels permuted by subject",
        "n_genes": len(genes), "n_arrays": int(X.shape[1]),
        "n_subjects": int(len(usub)),
        "n_control_subjects": int((~sub_lab).sum()), "n_ptsd_subjects": int(sub_lab.sum()),
        "n_control_arrays": int((~is_ptsd).sum()), "n_ptsd_arrays": int(is_ptsd.sum()),
        "n_subjects_with_two_arrays": int((per_subject == 2).sum()),
        "permuted_ptsd_array_count_range": [int(min(n_ptsd_arrays)), int(max(n_ptsd_arrays))],
        "null_matching_check": null_check,
        "n_perm": N_PERM, "random_seed": RANDOM_SEED, "thresholds": THRESH,
        "results": res,
        "runtime_minutes": round((time.time() - t0) / 60, 2),
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)
    with open(OUT_PROV, "w") as fh:
        json.dump({
            "methodology": "WJ-native",
            "fundamental_unit": "individual gene (probe-collapsed gene symbol)",
            "pairwise_matrix": "full, no pre-filtering beyond variance-based gene cap",
            "correlation_method": "Spearman",
            "fdr_scope": "not applicable; permutation inference on stratified rates",
            "domain_conventional_methods": "none",
            "random_seed": RANDOM_SEED,
            "pipeline_file": os.path.basename(__file__),
            "execution_date": time.strftime("%Y-%m-%d"),
            "wj_compliance_status": "PASS",
            "null_model": "subject-level label permutation; the replication unit is the "
                          "subject, not the array",
            "note": "Direct stratified pair-level sign-flip rate (Layer 2I). Strata with "
                    "fewer than 100 flipped pairs carry no p-value (Hard-Stop #18).",
        }, fh, indent=2)
    print(f"\n-> {OUT_JSON}\ntotal runtime {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
