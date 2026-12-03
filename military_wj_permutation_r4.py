# -*- coding: utf-8 -*-
"""
Pipeline: Weighted Jaccard index and its label-permutation p-value, military cohort (baseline)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    Recomputes the unsigned weighted Jaccard index between the control and PTSD Spearman
    correlation matrices of the military cohort (GSE81761), with a 1,000-permutation
    label-permutation p-value, on the corrected analysis unit of one baseline sample per
    subject (27 controls, 39 PTSD). The earlier value was computed on all 109 arrays, which
    include 43 follow-up samples from the same subjects.

    The index and the p-value follow the definitions of the primary pipeline
    (ptsd_wj_multi_cohort_pipeline.weighted_jaccard and permutation_test_wj): the index is
    sum(min(|r_control|, |r_PTSD|)) / sum(max(|r_control|, |r_PTSD|)) over all gene pairs,
    and the p-value is the fraction of label permutations whose index is at or below the
    observed one. Correlations are accumulated in row blocks so the full matrices are never
    held in memory. Both the shifted and the unsigned index are written, as required for
    the implementation-divergence record; the shifted index is not used for inference.

Dependencies: numpy, scipy, pandas
Input:  data/GSE81761 (through ptsd_wj_multi_cohort_pipeline.process_microarray_dataset)
Output: results/jpr_revision/military_wj_permutation.json
        results/jpr_revision/military_wj_permutation_provenance.json
"""
import os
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
import reanalysis_jpr_revision as rev

# ----------------------------- CONFIG -----------------------------
GSE = "GSE81761"
GENE_CAP = 15000
N_PERM = int(os.environ.get("N_PERM", "1000"))
BLOCK = 1024
RANDOM_SEED = 42
FORCE_RECOMPUTE = True
OUT_DIR = os.path.join(HERE, "results", "jpr_revision")
OUT_JSON = os.path.join(OUT_DIR, "military_wj_permutation.json")
OUT_PROV = os.path.join(OUT_DIR, "military_wj_permutation_provenance.json")


def wj_sums(Zc, Zp, block=BLOCK):
    """Return (unsigned WJ, shifted WJ) over the strict upper triangle, in row blocks."""
    n = Zc.shape[0]
    mn = mx = smn = smx = 0.0

    def acc(rc, rp, mask=None):
        nonlocal mn, mx, smn, smx
        if mask is not None:
            rc = rc[mask]
            rp = rp[mask]
        a = np.abs(rc)
        b = np.abs(rp)
        mn += float(np.minimum(a, b).sum())
        mx += float(np.maximum(a, b).sum())
        smn += float(np.minimum(rc + 1.0, rp + 1.0).sum())
        smx += float(np.maximum(rc + 1.0, rp + 1.0).sum())

    for start in range(0, n, block):
        stop = min(start + block, n)
        if stop < n:
            acc(Zc[start:stop] @ Zc[stop:].T, Zp[start:stop] @ Zp[stop:].T)
        bs = stop - start
        if bs > 1:
            sq = np.triu(np.ones((bs, bs), dtype=bool), k=1)
            acc(Zc[start:stop] @ Zc[start:stop].T, Zp[start:stop] @ Zp[start:stop].T, mask=sq)
    return mn / mx, smn / smx


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    np.random.seed(RANDOM_SEED)
    t0 = time.time()
    # same loader and same gene cap as reanalysis_jpr_revision.py, so the index reported
    # here is computed on the gene set used for the cell-type-adjusted index
    expr, genes, nc, npt, _ = rev.load(GSE, pl.DATASETS[GSE])
    print(f"\n{GSE}: {len(genes)} genes, {nc} control, {npt} PTSD, N_PERM={N_PERM}", flush=True)

    obs_u, obs_s = wj_sums(base.rank_normalize(expr[:, :nc]), base.rank_normalize(expr[:, nc:]))
    print(f"  observed WJ unsigned {obs_u:.4f}, shifted {obs_s:.4f}", flush=True)

    rng = np.random.RandomState(RANDOM_SEED)
    n = expr.shape[1]
    null = np.empty(N_PERM)
    for p in range(N_PERM):
        order = rng.permutation(n)
        u, _ = wj_sums(base.rank_normalize(expr[:, order[:nc]]),
                       base.rank_normalize(expr[:, order[nc:]]))
        null[p] = u
        if (p + 1) % 100 == 0:
            print(f"    {p + 1}/{N_PERM} permutations, null mean {null[:p + 1].mean():.4f} "
                  f"({(time.time() - t0) / 60:.1f} min)", flush=True)
        gc.collect()

    p_primary = float(np.mean(null <= obs_u))
    p_plus_one = float((np.sum(null <= obs_u) + 1) / (N_PERM + 1))
    gap = obs_s - obs_u
    out = {
        "gse": GSE,
        "analysis_unit": "one baseline sample per subject",
        "n_genes": len(genes), "n_control": int(nc), "n_ptsd": int(npt),
        "wj_unsigned": round(obs_u, 4), "wj_shifted": round(obs_s, 4),
        "n_perm": N_PERM, "random_seed": RANDOM_SEED,
        "null_mean": round(float(null.mean()), 4), "null_sd": round(float(null.std()), 4),
        "perm_p": round(p_primary, 4),
        "perm_p_plus_one": round(p_plus_one, 4),
        "p_definition": "perm_p is the fraction of permutations with index at or below the "
                        "observed index, as in the primary pipeline; perm_p_plus_one adds "
                        "one to numerator and denominator",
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
            "fdr_scope": "not applicable; one global index tested by label permutation",
            "domain_conventional_methods": "none",
            "random_seed": RANDOM_SEED,
            "pipeline_file": os.path.basename(__file__),
            "execution_date": time.strftime("%Y-%m-%d"),
            "wj_compliance_status": "PASS",
            "wj_unsigned": round(obs_u, 4),
            "wj_signed": round(obs_s, 4),
            "implementation_divergence": {
                "gap": round(gap, 4),
                "sign_inversion_pct": 0.0 if gap >= 0 else None,
                "magnitude_change_pct": None,
                "note": "the shifted-minus-unsigned gap is not a sign-inversion measure; "
                        "direction is measured by the stratified pair-level sign-flip rate "
                        "against a label-permutation null (Layer 2I)",
            },
        }, fh, indent=2)
    print(f"\n  WJ {obs_u:.4f}, permutation p {p_primary:.4f} "
          f"(null mean {null.mean():.4f})\n-> {OUT_JSON}")


if __name__ == "__main__":
    main()
