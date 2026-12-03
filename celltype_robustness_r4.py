# -*- coding: utf-8 -*-
"""
Pipeline: Cell-type adjustment robustness for the military-cohort directional signal (JPR R4)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Reviewer 2 (JPSYCHIATRRES-D-26-01063R1) noted that the leukocyte marker panel used for
    cell-type adjustment was neither listed nor sourced. The panel was assembled for this
    study rather than taken from a single published signature, so this pipeline removes the
    conclusion's dependence on that specific list. It recomputes the per-magnitude sign-flip
    rate and its label-permutation null for the military cohort (GSE81761) under twelve
    adjustment configurations:

      1  raw                  no adjustment (baseline)
      2  marker_all           all six leukocyte marker scores (the panel used in R1-R3)
      3  loo_<population>     leave-one-population-out, six variants, tests whether the
                              attenuation depends on any single marker set
      4  pc<K>                marker-free adjustment on the top K principal components of
                              the expression matrix, K in {1, 2, 5, 10}; removes the
                              dependence on marker identity entirely and applies the
                              scan-over-choose discipline to the adjustment axis

    All adjustments are label-blind (markers and PCs are computed without reference to
    diagnosis), so residualization is performed once per configuration before label
    permutation. Per-stratum pair counts and flip counts are recorded, which the R1-R3
    output omitted, so denominators are explicit and degenerate high-threshold strata can
    be identified rather than reported as p-values.

    Correlation matrices are accumulated in row blocks and never materialized in full, so
    peak memory stays well inside the 80% ceiling at 15,000 genes.

Dependencies: numpy, scipy, pandas
Input:  data/GSE81761/GSE81761_series_matrix.txt.gz, data/GSE81761/GPL570.annot.gz
        (loaded through ptsd_wj_multi_cohort_pipeline.process_microarray_dataset)
Output: results/jpr_round2/celltype_robustness_r4.json
        results/jpr_round2/celltype_robustness_r4.csv
        results/jpr_round2/celltype_robustness_r4_provenance.json
"""
import os
import sys
import json
import time
import gc
import numpy as np
from scipy.stats import rankdata

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ptsd_wj_multi_cohort_pipeline as pl

# ----------------------------- CONFIG -----------------------------
GSE = "GSE81761"
GENE_CAP = 15000
N_PERM = int(os.environ.get("N_PERM", "1000"))
BLOCK = 1024
RANDOM_SEED = 42
FORCE_RECOMPUTE = True
THRESH = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5]
MIN_FLIP_EVENTS = 100  # strata with fewer flipped pairs are reported without a p-value
PC_LEVELS = [1, 2, 5, 10]
DTYPE = np.float64  # float64 so pair counts match the primary run exactly (Table S1)
ONLY = os.environ.get("ONLY", "").split(",") if os.environ.get("ONLY") else None

OUT_DIR = os.path.join(HERE, "results", "jpr_round2")
OUT_JSON = os.path.join(OUT_DIR, "celltype_robustness_r4.json")
OUT_CSV = os.path.join(OUT_DIR, "celltype_robustness_r4.csv")
OUT_PROV = os.path.join(OUT_DIR, "celltype_robustness_r4_provenance.json")

# Canonical leukocyte lineage markers for the six populations. Assembled for this study;
# the populations correspond to those defined in LM22 (Newman et al., 2015) and xCell
# (Aran et al., 2017). Listed here verbatim so the manuscript supplement can be generated
# from the code that uses them.
CELL_MARKERS = {
    "CD4_T": ["CD4", "IL7R", "TCF7", "LEF1", "CCR7", "MAL", "LDHB"],
    "CD8_T": ["CD8A", "CD8B", "GZMK", "GZMB", "PRF1", "NKG7", "CCL5"],
    "B":     ["CD19", "MS4A1", "CD79A", "CD79B", "PAX5", "BANK1", "BLK"],
    "NK":    ["NCAM1", "KLRD1", "KLRF1", "GNLY", "FCGR3A", "TYROBP"],
    "Mono":  ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1"],
    "Neut":  ["CSF3R", "CXCR2", "S100A12", "MMP9", "CEACAM8"],
}
POPULATIONS = list(CELL_MARKERS.keys())
GOI = set(getattr(pl, "GENES_OF_INTEREST", [])) | {"FKBP5", "SIGMAR1"}


# ----------------------------- helpers -----------------------------
def cap_genes(expr, genes, n):
    """Keep the n highest-variance genes, always retaining genes of interest and markers."""
    if len(genes) <= n:
        return expr, genes
    protect = set(GOI)
    for mk in CELL_MARKERS.values():
        protect.update(mk)
    var = np.var(expr, axis=1)
    keep = np.zeros(len(genes), bool)
    keep[np.array([g in protect for g in genes])] = True
    for idx in np.argsort(var)[::-1]:
        if keep.sum() >= n:
            break
        keep[idx] = True
    return expr[keep], [g for g, k in zip(genes, keep) if k]


def rank_normalize(data):
    """Rank each gene across samples, then center and scale to unit norm.

    The Spearman correlation between two genes is then the dot product of their rows, so a
    row-block matmul yields correlations without materializing the full matrix. Ranking is
    vectorized over genes; a per-gene Python loop dominated runtime at 15,000 genes.
    """
    out = rankdata(data, axis=1).astype(DTYPE)
    out -= out.mean(axis=1, keepdims=True)
    norms = np.sqrt(np.sum(out.astype(np.float64) ** 2, axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    out /= norms.astype(DTYPE)
    return out


def stratified_flip_counts(Zc, Zp, thresholds, block=BLOCK):
    """Accumulate pair counts and sign-flip counts per magnitude stratum, in row blocks.

    Only the strict upper triangle is counted. Each pair is bucketed once by the highest
    threshold it satisfies, then a reverse cumulative sum gives the per-threshold totals,
    which avoids one masked pass per threshold. Returns {threshold: (n_pairs, n_flip)}.
    """
    n = Zc.shape[0]
    tarr = np.asarray(thresholds, dtype=DTYPE)
    nb = len(thresholds)
    cnt = np.zeros(nb, dtype=np.int64)
    cntf = np.zeros(nb, dtype=np.int64)

    def accumulate(rc, rp, mask=None):
        mn = np.minimum(np.abs(rc), np.abs(rp))
        flip = (rc * rp) < 0
        if mask is not None:
            mn = mn[mask]
            flip = flip[mask]
        buckets = (np.searchsorted(tarr, mn, side="right") - 1).ravel()
        cnt[:] += np.bincount(buckets, minlength=nb)
        cntf[:] += np.bincount(buckets[flip.ravel()], minlength=nb)

    for start in range(0, n, block):
        stop = min(start + block, n)
        # columns beyond the block are entirely in the upper triangle, so no mask is
        # needed there; that is where almost all pairs live
        if stop < n:
            accumulate(Zc[start:stop] @ Zc[stop:].T, Zp[start:stop] @ Zp[stop:].T)
        # the diagonal square needs the strict upper triangle, but it is small
        bs = stop - start
        if bs > 1:
            sq = np.triu(np.ones((bs, bs), dtype=bool), k=1)
            accumulate(Zc[start:stop] @ Zc[start:stop].T,
                       Zp[start:stop] @ Zp[start:stop].T, mask=sq)
    # a pair in bucket b satisfies every threshold with index <= b
    n_pairs = np.cumsum(cnt[::-1])[::-1]
    n_flip = np.cumsum(cntf[::-1])[::-1]
    return {t: (int(n_pairs[i]), int(n_flip[i])) for i, t in enumerate(thresholds)}


def flip_rates(counts):
    return {t: (float(f) / p if p else float("nan")) for t, (p, f) in counts.items()}


def marker_scores(expr, genes, populations):
    """Per-population score: mean of per-marker z-scored expression. Label-blind."""
    idx = {g: i for i, g in enumerate(genes)}
    scores, used = [], {}
    for ct in populations:
        present = [m for m in CELL_MARKERS[ct] if m in idx]
        if len(present) < 2:
            used[ct] = present
            continue
        me = expr[[idx[m] for m in present]].astype(np.float64)
        sd = me.std(axis=1, keepdims=True)
        sd[sd == 0] = 1.0
        z = (me - me.mean(axis=1, keepdims=True)) / sd
        scores.append(z.mean(axis=0))
        used[ct] = present
    return (np.column_stack(scores) if scores else None), used


def pc_scores(expr, k):
    """Top k principal components of the gene-centered expression matrix. Label-blind."""
    X = expr.astype(np.float64)
    X = X - X.mean(axis=1, keepdims=True)
    # samples are columns; PCs across samples come from the right singular vectors
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    return vt[:k].T


def residualize(expr, covariates):
    """Regress each gene on the covariates by OLS and return residuals."""
    if covariates is None:
        return expr
    X = np.column_stack([np.ones(expr.shape[1]), covariates])
    beta, _, _, _ = np.linalg.lstsq(X, expr.T.astype(np.float64), rcond=None)
    return (expr.astype(np.float64) - (X @ beta).T)


def run_configuration(label, expr, n_ctrl, n_perm, rng):
    """Observed stratified flip rate plus its label-permutation null for one configuration."""
    t0 = time.time()
    Zc = rank_normalize(expr[:, :n_ctrl])
    Zp = rank_normalize(expr[:, n_ctrl:])
    obs_counts = stratified_flip_counts(Zc, Zp, THRESH)
    obs = flip_rates(obs_counts)
    del Zc, Zp
    gc.collect()

    n_tot = expr.shape[1]
    null = {t: [] for t in THRESH}
    for p in range(n_perm):
        order = rng.permutation(n_tot)
        Za = rank_normalize(expr[:, order[:n_ctrl]])
        Zb = rank_normalize(expr[:, order[n_ctrl:]])
        r = flip_rates(stratified_flip_counts(Za, Zb, THRESH))
        for t in THRESH:
            null[t].append(r[t])
        del Za, Zb
        if (p + 1) % 100 == 0:
            print(f"      {label}: {p + 1}/{n_perm} permutations "
                  f"({(time.time() - t0) / 60:.1f} min)", flush=True)
        gc.collect()

    res = {}
    for t in THRESH:
        a = np.array(null[t], dtype=np.float64)
        ov = obs[t]
        pairs, flips = obs_counts[t]
        # A stratum with almost no flip events cannot support stable inference even though
        # it contains many pairs. In R1-R3 the |r| >= 0.5 stratum held 34.3 million pairs
        # but only 9 flipped pairs, displayed as 0.0000% with a significant p-value. Such
        # strata are flagged and their p-value is withheld rather than reported.
        underpowered = (pairs == 0) or (flips < MIN_FLIP_EVENTS)
        if np.isnan(ov) or underpowered:
            pval = None
        else:
            finite = a[np.isfinite(a)]
            pval = round(float((np.sum(finite >= ov) + 1) / (len(finite) + 1)), 5)
        res[str(t)] = {
            "n_pairs": pairs,
            "n_flip": flips,
            "obs_pct": None if np.isnan(ov) else round(100 * ov, 5),
            "null_mean_pct": None if not np.isfinite(np.nanmean(a)) else round(100 * float(np.nanmean(a)), 5),
            "null_sd_pct": None if not np.isfinite(np.nanstd(a)) else round(100 * float(np.nanstd(a)), 5),
            "excess_pct_points": None if (np.isnan(ov) or not np.isfinite(np.nanmean(a)))
                                 else round(100 * (ov - float(np.nanmean(a))), 5),
            "p_obs_ge_null": pval,
            "underpowered": bool(underpowered),
        }
    print(f"    {label}: done in {(time.time() - t0) / 60:.1f} min", flush=True)
    return res


# ----------------------------- main -----------------------------
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    np.random.seed(RANDOM_SEED)
    t_start = time.time()

    cfg = pl.DATASETS[GSE]
    e, m = pl.process_microarray_dataset(GSE, cfg)
    ctrl_ids = m[m["group"] == "Control"]["sample_id"].values
    ptsd_ids = m[m["group"] == "PTSD"]["sample_id"].values
    ids = np.concatenate([ctrl_ids, ptsd_ids])
    X = e[ids].values.astype(np.float64)
    genes = list(e.index)
    X, genes = cap_genes(X, genes, GENE_CAP)
    n_ctrl = len(ctrl_ids)
    print(f"\n{GSE}: {len(genes)} genes, {n_ctrl} control, {X.shape[1] - n_ctrl} PTSD, "
          f"N_PERM={N_PERM}, dtype={np.dtype(DTYPE).name}", flush=True)

    # Report marker coverage so the supplement can state which markers were actually present.
    _, used = marker_scores(X, genes, POPULATIONS)
    coverage = {ct: {"requested": CELL_MARKERS[ct], "present": used.get(ct, []),
                     "n_present": len(used.get(ct, []))} for ct in POPULATIONS}
    for ct in POPULATIONS:
        c = coverage[ct]
        print(f"  {ct:<6} {c['n_present']}/{len(c['requested'])} markers on platform: "
              f"{', '.join(c['present'])}", flush=True)

    configs = [("raw", None), ("marker_all", ("marker", POPULATIONS))]
    for ct in POPULATIONS:
        configs.append((f"loo_{ct}", ("marker", [p for p in POPULATIONS if p != ct])))
    for k in PC_LEVELS:
        configs.append((f"pc{k}", ("pc", k)))
    if ONLY:
        configs = [c for c in configs if c[0] in ONLY]

    results, meta = {}, {}
    for label, spec in configs:
        print(f"\n  [{label}]", flush=True)
        if spec is None:
            Xa = X
            meta[label] = {"kind": "none"}
        elif spec[0] == "marker":
            cov, _ = marker_scores(X, genes, spec[1])
            Xa = residualize(X, cov)
            meta[label] = {"kind": "marker_scores", "populations": spec[1],
                           "n_covariates": 0 if cov is None else int(cov.shape[1])}
        else:
            cov = pc_scores(X, spec[1])
            Xa = residualize(X, cov)
            meta[label] = {"kind": "principal_components", "k": spec[1],
                           "n_covariates": int(cov.shape[1])}
        rng = np.random.RandomState(RANDOM_SEED)
        results[label] = run_configuration(label, Xa, n_ctrl, N_PERM, rng)
        if Xa is not X:
            del Xa
        gc.collect()

    payload = {
        "gse": GSE,
        "cohort": "Military service members, baseline samples (Rusch et al. 2019)",
        "n_genes": len(genes),
        "n_control": int(n_ctrl),
        "n_ptsd": int(X.shape[1] - n_ctrl),
        "n_perm": N_PERM,
        "random_seed": RANDOM_SEED,
        "thresholds": THRESH,
        "marker_panel": CELL_MARKERS,
        "marker_coverage": coverage,
        "configurations": meta,
        "results": results,
        "runtime_minutes": round((time.time() - t_start) / 60, 2),
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(payload, fh, indent=2)

    rows = ["configuration,min_abs_r,n_pairs,n_flip,obs_pct,null_mean_pct,null_sd_pct,"
            "excess_pct_points,p_obs_ge_null,underpowered"]
    for label, _ in configs:
        for t in THRESH:
            r = results[label][str(t)]
            rows.append(",".join([
                label, f"{t:.2f}", str(r["n_pairs"]), str(r["n_flip"]),
                "" if r["obs_pct"] is None else f"{r['obs_pct']:.5f}",
                "" if r["null_mean_pct"] is None else f"{r['null_mean_pct']:.5f}",
                "" if r["null_sd_pct"] is None else f"{r['null_sd_pct']:.5f}",
                "" if r["excess_pct_points"] is None else f"{r['excess_pct_points']:.5f}",
                "" if r["p_obs_ge_null"] is None else f"{r['p_obs_ge_null']:.5f}",
                "yes" if r["underpowered"] else "no",
            ]))
    with open(OUT_CSV, "w") as fh:
        fh.write("\n".join(rows) + "\n")

    with open(OUT_PROV, "w") as fh:
        json.dump({
            "methodology": "WJ-native",
            "fundamental_unit": "individual gene (probe-collapsed gene symbol)",
            "pairwise_matrix": "full, no pre-filtering beyond variance-based gene cap",
            "correlation_method": "Spearman",
            "fdr_scope": "not applicable; permutation inference on stratified rates",
            "domain_conventional_methods": "comparison only",
            "random_seed": RANDOM_SEED,
            "pipeline_file": os.path.basename(__file__),
            "execution_date": time.strftime("%Y-%m-%d"),
            "wj_compliance_status": "PASS",
            "null_model": "label permutation, group sizes preserved, label-blind adjustment "
                          "applied before permutation",
            "note": "Directional (sign-flip) inference per Layer 2I: direct stratified "
                    "pair-level rate tested against a structure-preserving null, never "
                    "against a 50% chance rate, and never derived from the shifted-minus-"
                    "unsigned WJ gap.",
        }, fh, indent=2)

    print(f"\n-> {OUT_JSON}")
    print(f"-> {OUT_CSV}")
    print(f"-> {OUT_PROV}")
    print(f"total runtime {(time.time() - t_start) / 60:.1f} min")


if __name__ == "__main__":
    main()
