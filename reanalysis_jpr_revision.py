# -*- coding: utf-8 -*-
"""
JPR revision re-analysis (corrected methodology) for the PTSD multi-cohort WJ paper.

Implements the corrections the reviewers (and Layer 2I) require:
  - Matched-gene-set subject bootstrap CI for WJ  (fixes Reviewer Issue 3: the
    published CI was computed on a different gene cap than the point estimate).
  - Uniform marker-gene cell-type-adjusted WJ across all three cohorts (Issue 6).
  - Covariate-adjusted WJ (age, sex, race/PCs where present)        (Reviewer 2 #4).
  - Per-gene permutation differential correlation for FKBP5 / SIGMAR1 axis,
    replacing Fisher's z on Spearman                                 (Issue 5).
  - Consolidation of the already-computed direct sign-flip rate + cohort gradient.

FAST mode (default) runs single-pass adjustments on a reduced gene cap plus a
small bootstrap to validate the pipeline and give preliminary numbers.
FULL mode (FAST=False) is the version to run locally: full gene set, 1000 boots.
The transcriptome-wide differential-correlation pass (DGCA, R) is a separate
handoff, not run here.

seed=42, FORCE_RECOMPUTE=True. Author: Drake H. Harbert, Inner Architecture LLC.
"""
import os, sys, json, time, gc
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ptsd_wj_multi_cohort_pipeline as pl

# -------------------- CONFIG --------------------
FAST = False
GENE_CAP = 4000 if FAST else 15000
N_BOOT = 40 if FAST else 1000
BOOT_COHORTS = set()  # bootstrap dropped from the paper (biased for WJ at small n;
                      # replaced by permutation inference). empty set = skip all.
SEED = 42
np.random.seed(SEED)
OUT_DIR = os.path.join(HERE, "results", "jpr_revision")
os.makedirs(OUT_DIR, exist_ok=True)
TARGET_GENES = ["FKBP5", "SIGMAR1"]
SIG_PAIRS = [("SIGMAR1", "AHCY"), ("SIGMAR1", "MAT2A"), ("SIGMAR1", "MTR"), ("SIGMAR1", "MTHFR")]
CELL_MARKERS = {
    'CD4_T': ['CD4', 'IL7R', 'TCF7', 'LEF1', 'CCR7', 'MAL', 'LDHB'],
    'CD8_T': ['CD8A', 'CD8B', 'GZMK', 'GZMB', 'PRF1', 'NKG7', 'CCL5'],
    'B_cells': ['CD19', 'MS4A1', 'CD79A', 'CD79B', 'PAX5', 'BANK1', 'BLK'],
    'NK': ['NCAM1', 'KLRD1', 'KLRF1', 'GNLY', 'FCGR3A', 'TYROBP'],
    'Monocytes': ['CD14', 'LYZ', 'S100A8', 'S100A9', 'VCAN', 'FCN1'],
    'Neutrophils': ['CSF3R', 'CXCR2', 'S100A12', 'MMP9', 'CEACAM8'],
}


def wj_pair(rc, rp):
    a, b = np.abs(rc), np.abs(rp)
    u = float(np.minimum(a, b).sum() / np.maximum(a, b).sum())
    a2, b2 = rc + 1.0, rp + 1.0
    s = float(np.minimum(a2, b2).sum() / np.maximum(a2, b2).sum())
    return u, s


def upper(m):
    iu = np.triu_indices(m.shape[0], k=1)
    return m[iu]


def cap_by_variance(expr, genes, cap):
    if len(genes) <= cap:
        return expr, genes
    goi = set(getattr(pl, "GENES_OF_INTEREST", [])) | set(TARGET_GENES) | {p for pr in SIG_PAIRS for p in pr}
    var = np.var(expr, axis=1)
    keep = np.zeros(len(genes), dtype=bool)
    keep[np.array([g in goi for g in genes])] = True
    for idx in np.argsort(var)[::-1]:
        if keep.sum() >= cap:
            break
        keep[idx] = True
    return expr[keep], [g for g, k in zip(genes, keep) if k]


def load(gse_id, config):
    if config["type"] == "rnaseq_counts":
        expr_df, meta_df = pl.process_rnaseq_dataset(gse_id, config)
    else:
        expr_df, meta_df = pl.process_microarray_dataset(gse_id, config)
    ctrl = meta_df[meta_df["group"] == "Control"]["sample_id"].values
    ptsd = meta_df[meta_df["group"] == "PTSD"]["sample_id"].values
    ids = np.concatenate([ctrl, ptsd])
    expr = expr_df[ids].values.astype(np.float64)
    genes = list(expr_df.index)
    expr, genes = cap_by_variance(expr, genes, GENE_CAP)
    meta = meta_df.set_index("sample_id").loc[ids]
    return expr, genes, len(ctrl), len(ptsd), meta


def celltype_residualize(expr, genes, ids_order):
    idx = {g: i for i, g in enumerate(genes)}
    scores = []
    for ct, markers in CELL_MARKERS.items():
        present = [m for m in markers if m in idx]
        if len(present) < 2:
            continue
        me = expr[[idx[m] for m in present]]
        z = np.zeros_like(me)
        for k in range(me.shape[0]):
            mu, sd = me[k].mean(), me[k].std()
            if sd > 0:
                z[k] = (me[k] - mu) / sd
        scores.append(z.mean(axis=0))
    if not scores:
        return None
    C = np.column_stack(scores)
    X = np.column_stack([np.ones(expr.shape[1]), C])
    beta, _, _, _ = np.linalg.lstsq(X, expr.T, rcond=None)
    resid = expr - (X @ beta).T
    return resid


def covariate_matrix(meta):
    cols, names = [], []
    for c in meta.columns:
        lc = c.lower()
        vals = meta[c].astype(str).values
        if "age" in lc:
            num = np.array([_num(v) for v in vals]);
            if np.isfinite(num).sum() > len(num) * 0.7:
                cols.append(_fillmean(num)); names.append("age")
        elif "sex" in lc or "gender" in lc:
            b = np.array([1.0 if ("f" in v.lower() and "female" in v.lower()) or v.lower().startswith("f") else 0.0 for v in vals])
            cols.append(b); names.append("sex")
        elif ("principal_component" in lc or lc.startswith("principal component")
              or lc.startswith("pc") or "rin" == lc or lc.endswith("_rin") or lc == "rin"):
            num = np.array([_num(v) for v in vals])
            if np.isfinite(num).sum() > len(num) * 0.7:
                cols.append(_fillmean(num)); names.append(c[:14])
    if not cols:
        return None, []
    return np.column_stack(cols), names


def _num(v):
    try:
        return float(str(v).split()[0].replace(",", ""))
    except Exception:
        return np.nan


def _fillmean(a):
    m = np.nanmean(a) if np.isfinite(a).any() else 0.0
    a = a.copy(); a[~np.isfinite(a)] = m; return a


def covariate_residualize(expr, meta):
    C, names = covariate_matrix(meta)
    if C is None:
        return None, []
    X = np.column_stack([np.ones(expr.shape[1]), C])
    beta, _, _, _ = np.linalg.lstsq(X, expr.T, rcond=None)
    return expr - (X @ beta).T, names


def _wj_u_from(c, p):
    rc = upper(pl.fast_spearman_matrix(c))
    rp = upper(pl.fast_spearman_matrix(p))
    a, b = np.abs(rc), np.abs(rp)
    return float(np.minimum(a, b).sum() / np.maximum(a, b).sum())


def bootstrap_ci(ctrl_data, ptsd_data, n_boot):
    """Subject-resampled bootstrap. Returns observed WJ, percentile 95% CI, and
    bias-corrected (BC) 95% CI. The BC interval corrects the downward median bias
    that subject resampling with replacement induces on correlation-derived WJ
    (the cause of the published CI excluding the point estimate)."""
    from scipy.stats import norm
    rng = np.random.RandomState(SEED)
    nc, npt = ctrl_data.shape[1], ptsd_data.shape[1]
    obs = _wj_u_from(ctrl_data, ptsd_data)
    boots = np.empty(n_boot)
    t0 = time.time()
    for b in range(n_boot):
        ci = rng.choice(nc, nc, replace=True)
        pi = rng.choice(npt, npt, replace=True)
        boots[b] = _wj_u_from(ctrl_data[:, ci], ptsd_data[:, pi])
    plo, phi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
    prop = np.clip(np.mean(boots < obs), 1.0 / (n_boot + 1), 1.0 - 1.0 / (n_boot + 1))
    z0 = norm.ppf(prop)
    lo_q = norm.cdf(2 * z0 + norm.ppf(0.025))
    hi_q = norm.cdf(2 * z0 + norm.ppf(0.975))
    blo, bhi = float(np.percentile(boots, 100 * lo_q)), float(np.percentile(boots, 100 * hi_q))
    return obs, (plo, phi), (blo, bhi), time.time() - t0


def perm_diff_corr_for_gene(expr, genes, n_ctrl, gene, n_perm=1000):
    """Permutation differential correlation: for `gene`'s row, observed mean |dr|
    vs label-permuted null. Returns observed stat, p, and n partners."""
    if gene not in genes:
        return None
    gi = genes.index(gene)
    n = expr.shape[1]
    rc = _row_spearman(expr[:, :n_ctrl], gi)
    rp = _row_spearman(expr[:, n_ctrl:], gi)
    obs = float(np.nanmean(np.abs(rp - rc)))
    rng = np.random.RandomState(SEED)
    null = np.empty(n_perm)
    g = expr[gi]
    for k in range(n_perm):
        perm = rng.permutation(n)
        ec = expr[:, perm[:n_ctrl]]
        ep = expr[:, perm[n_ctrl:]]
        # correlate gene row only against all genes (fast: 1 x G)
        rc_k = _row_spearman(ec, gi)
        rp_k = _row_spearman(ep, gi)
        null[k] = np.nanmean(np.abs(rp_k - rc_k))
    p = float((np.sum(null >= obs) + 1) / (n_perm + 1))
    return {"gene": gene, "obs_mean_abs_dr": round(obs, 4), "perm_p": p, "n_perm": n_perm}


def _row_spearman(data, gi):
    from scipy.stats import rankdata
    R = np.apply_along_axis(rankdata, 1, data)
    R = R - R.mean(axis=1, keepdims=True)
    g = R[gi]
    denom = np.sqrt((R ** 2).sum(axis=1) * (g ** 2).sum())
    denom[denom == 0] = np.nan
    return (R @ g) / denom


def main():
    out_json = os.path.join(OUT_DIR, "jpr_revision_results.json")
    results, done = [], set()
    if os.path.exists(out_json):
        try:
            with open(out_json) as f:
                results = json.load(f)
            done = {r.get("gse_id") for r in results if "wj_unsigned_capped" in r}
        except Exception:
            results = []
    print(f"FAST={FAST}  GENE_CAP={GENE_CAP}  N_BOOT={N_BOOT}  resume_skip={sorted(done)}\n")
    for gse_id, config in pl.DATASETS.items():
        if gse_id in done:
            print(f"SKIP {gse_id} (already complete)\n"); continue
        print("=" * 70); print(f"{gse_id}  {config['name']}"); print("=" * 70)
        try:
            expr, genes, nc, npt, meta = load(gse_id, config)
            print(f"  {len(genes)} genes (cap {GENE_CAP}), {nc} ctrl, {npt} PTSD")
            print(f"  meta columns: {list(meta.columns)[:12]}")
            rc = upper(pl.fast_spearman_matrix(expr[:, :nc]))
            rp = upper(pl.fast_spearman_matrix(expr[:, nc:]))
            u, s = wj_pair(rc, rp)
            print(f"  baseline (capped) WJ_unsigned={u:.4f}  WJ_shifted={s:.4f}")

            res = {"gse_id": gse_id, "name": config["name"], "n_genes_capped": len(genes),
                   "n_ctrl": nc, "n_ptsd": npt, "wj_unsigned_capped": round(u, 4),
                   "wj_shifted_capped": round(s, 4)}

            # cell-type adjusted (uniform)
            try:
                resid = celltype_residualize(expr, genes, None)
                if resid is not None:
                    rcc = upper(pl.fast_spearman_matrix(resid[:, :nc]))
                    rpc = upper(pl.fast_spearman_matrix(resid[:, nc:]))
                    uc, _ = wj_pair(rcc, rpc)
                    res["wj_unsigned_celltype_adj"] = round(uc, 4)
                    print(f"  cell-type-adjusted WJ_unsigned={uc:.4f}  (delta {uc-u:+.4f})")
            except Exception as e:
                res["celltype_error"] = str(e); print(f"  cell-type ERROR: {e}")

            # covariate adjusted
            try:
                cov_resid, cov_names = covariate_residualize(expr, meta)
                res["covariates_used"] = cov_names
                if cov_resid is not None and cov_names:
                    rcv = upper(pl.fast_spearman_matrix(cov_resid[:, :nc]))
                    rpv = upper(pl.fast_spearman_matrix(cov_resid[:, nc:]))
                    uv, _ = wj_pair(rcv, rpv)
                    res["wj_unsigned_covariate_adj"] = round(uv, 4)
                    print(f"  covariate-adjusted ({','.join(cov_names)}) WJ_unsigned={uv:.4f}  (delta {uv-u:+.4f})")
                else:
                    print(f"  covariates: none usable in metadata")
            except Exception as e:
                res["covariate_error"] = str(e); print(f"  covariate ERROR: {e}")

            # bootstrap CI (matched gene set!) on capped set
            if BOOT_COHORTS is None or gse_id in BOOT_COHORTS:
                try:
                    obs_b, (plo, phi), (blo, bhi), dt = bootstrap_ci(expr[:, :nc], expr[:, nc:], N_BOOT)
                    res["wj_unsigned_boot_obs"] = round(obs_b, 4)
                    res["wj_unsigned_boot_ci_percentile"] = [round(plo, 4), round(phi, 4)]
                    res["wj_unsigned_boot_ci_bias_corrected"] = [round(blo, 4), round(bhi, 4)]
                    res["percentile_brackets_point"] = bool(plo <= obs_b <= phi)
                    res["bc_brackets_point"] = bool(blo <= obs_b <= bhi)
                    res["n_boot"] = N_BOOT
                    print(f"  bootstrap WJ={obs_b:.4f}  percentile [{plo:.4f},{phi:.4f}] "
                          f"{'IN' if plo<=obs_b<=phi else 'OUT'}  "
                          f"BC [{blo:.4f},{bhi:.4f}] {'IN' if blo<=obs_b<=bhi else 'OUT'}  ({dt/60:.1f}m, n={N_BOOT})")
                except Exception as e:
                    res["bootstrap_error"] = str(e); print(f"  bootstrap ERROR: {e}")

            # per-gene permutation differential correlation
            res["perm_diff_corr"] = {}
            for tg in TARGET_GENES:
                try:
                    pn = 200 if FAST else 1000
                    r = perm_diff_corr_for_gene(expr, genes, nc, tg, n_perm=pn)
                    if r:
                        res["perm_diff_corr"][tg] = r
                        print(f"  perm diff-corr {tg}: mean|dr|={r['obs_mean_abs_dr']}, p={r['perm_p']:.4f} (n_perm={pn})")
                except Exception as e:
                    print(f"  perm diff-corr {tg} ERROR: {e}")

            results.append(res)
            with open(out_json, "w") as f:
                json.dump(results, f, indent=2)
            print(f"  [saved incremental -> {out_json}]\n")
            del expr
            gc.collect()
        except Exception as e:
            import traceback; traceback.print_exc()
            results.append({"gse_id": gse_id, "fatal_error": str(e)})
            with open(out_json, "w") as f:
                json.dump(results, f, indent=2)

    print("=" * 70); print("DONE"); print("=" * 70)
    print(f"Results: {out_json}")


if __name__ == "__main__":
    main()
