"""
Pipeline: PTSD WJ Robustness Analyses
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-03-20
Description:
    Robustness checks for the PTSD multi-cohort WJ analysis.
    Reads saved results + re-downloads raw data for additional analyses.
    CRITICAL: Common-genes WJ, SIGMAR1 preservation rank test,
              Pearson vs Spearman, cell-type deconvolution sensitivity.
    IMPORTANT: Bootstrap CI, effect sizes, batch effects.
    SUPPLEMENTARY: Binary Jaccard at multiple thresholds, sex distribution.
Dependencies: numpy, scipy, pandas, matplotlib, seaborn, statsmodels
Input: Saved results from ptsd_wj_multi_cohort_pipeline.py + raw GEO data
Output: Robustness results, supplementary figures, updated provenance
"""

import os
import sys
import time
import json
import gzip
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata, pearsonr, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings('ignore')

RANDOM_SEED = 42
np.random.seed(RANDOM_SEED)

BASE_DIR = r'G:\My Drive\inner_architecture_research\PTSD_WJ_multi_cohort'
DATA_DIR = os.path.join(BASE_DIR, 'data')
RESULTS_DIR = os.path.join(BASE_DIR, 'results')
FIGURES_DIR = os.path.join(BASE_DIR, 'figures')
ROBUST_DIR = os.path.join(RESULTS_DIR, 'robustness')
os.makedirs(ROBUST_DIR, exist_ok=True)

SIGMAR1_METH = ['AHCY', 'MAT2A', 'MTHFR', 'MTR']
GENES_OF_INTEREST = ['FKBP5', 'SIGMAR1', 'AHCY', 'MAT2A', 'MTHFR', 'MTR',
                     'NR3C1', 'NR3C2', 'BDNF', 'CRH', 'CRHR1', 'CREB1']

START = time.time()


def log(msg):
    elapsed = (time.time() - START) / 60
    print(f"[{elapsed:7.1f}m] {msg}", flush=True)


def fast_spearman_matrix(data):
    n_genes = data.shape[0]
    ranked = np.zeros_like(data)
    for i in range(n_genes):
        ranked[i] = rankdata(data[i])
    ranked -= ranked.mean(axis=1, keepdims=True)
    norms = np.sqrt(np.sum(ranked ** 2, axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    ranked /= norms
    corr = ranked @ ranked.T
    np.clip(corr, -1.0, 1.0, out=corr)
    return corr


def fast_pearson_matrix(data):
    centered = data - data.mean(axis=1, keepdims=True)
    norms = np.sqrt(np.sum(centered ** 2, axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    centered /= norms
    corr = centered @ centered.T
    np.clip(corr, -1.0, 1.0, out=corr)
    return corr


def weighted_jaccard(corr_A, corr_B):
    idx = np.triu_indices(corr_A.shape[0], k=1)
    a = np.abs(corr_A[idx])
    b = np.abs(corr_B[idx])
    num = np.minimum(a, b).sum()
    den = np.maximum(a, b).sum()
    return float(num / den) if den > 0 else 1.0


def binary_jaccard(corr_A, corr_B, threshold):
    idx = np.triu_indices(corr_A.shape[0], k=1)
    a = np.abs(corr_A[idx]) >= threshold
    b = np.abs(corr_B[idx]) >= threshold
    intersection = (a & b).sum()
    union = (a | b).sum()
    return float(intersection / union) if union > 0 else 1.0


# ============================================================================
# LOAD DATA
# ============================================================================
log("Loading expression data for all three cohorts...")

# We need to reload expression data for Pearson comparison and common-genes
# Import the loading functions from main pipeline
sys.path.insert(0, BASE_DIR)
from ptsd_wj_multi_cohort_pipeline import (
    parse_series_matrix, classify_ptsd_groups,
    parse_geo_annotation, collapse_probes_to_genes,
    filter_genes_rnaseq, filter_genes_microarray,
    download_file
)

# Dataset configs
DATASETS = {
    'GSE97356': {
        'type': 'rnaseq',
        'name': 'WTC (n=324)',
    },
    'GSE81761': {
        'type': 'microarray',
        'name': 'Military (n=109)',
        'annot': os.path.join(DATA_DIR, 'GSE81761', 'GPL570.annot.gz'),
    },
    'GSE67663': {
        'type': 'microarray',
        'name': 'PTSD+Dep (n=184)',
        'annot': os.path.join(DATA_DIR, 'GSE67663', 'GPL6884.annot.gz'),
    },
}

loaded = {}

for gse_id, cfg in DATASETS.items():
    log(f"\nLoading {gse_id}...")
    ds_dir = os.path.join(DATA_DIR, gse_id)

    if cfg['type'] == 'rnaseq':
        # Load counts
        counts = pd.read_csv(os.path.join(ds_dir, f'{gse_id}_RawCounts.csv.gz'),
                             index_col=0)
        counts.index = [str(g).upper() for g in counts.index]

        # Metadata
        meta_df, _ = parse_series_matrix(
            os.path.join(ds_dir, f'{gse_id}_series_matrix.txt.gz'))
        meta_df = classify_ptsd_groups(meta_df)

        # Align
        if not set(counts.columns) & set(meta_df['sample_id']):
            counts = counts.iloc[:, :len(meta_df)]
            counts.columns = meta_df['sample_id'].values

        common = sorted(set(counts.columns) & set(meta_df['sample_id']))
        counts = counts[common]
        meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

        # Normalize
        expr_df = filter_genes_rnaseq(counts, meta_df)

    else:
        # Microarray
        meta_df, expr_df = parse_series_matrix(
            os.path.join(ds_dir, f'{gse_id}_series_matrix.txt.gz'))
        meta_df = classify_ptsd_groups(meta_df)

        common = sorted(set(expr_df.columns) & set(meta_df['sample_id']))
        expr_df = expr_df[common]
        meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

        # Probe mapping
        if 'annot' in cfg and os.path.exists(cfg['annot']):
            probe_map = parse_geo_annotation(cfg['annot'])
            if probe_map:
                expr_df = collapse_probes_to_genes(expr_df, probe_map)

        expr_df = filter_genes_microarray(expr_df, meta_df)

    # Cap genes at 15000 for consistency
    MAX_GENES = 15000
    if len(expr_df) > MAX_GENES:
        gene_var = expr_df.var(axis=1)
        goi_mask = expr_df.index.isin(GENES_OF_INTEREST)
        keep = gene_var.nlargest(MAX_GENES).index.tolist()
        for g in expr_df.index[goi_mask]:
            if g not in keep:
                keep.append(g)
        expr_df = expr_df.loc[keep[:MAX_GENES + sum(goi_mask)]]

    ctrl_ids = meta_df[meta_df['group'] == 'Control']['sample_id'].values
    ptsd_ids = meta_df[meta_df['group'] == 'PTSD']['sample_id'].values

    loaded[gse_id] = {
        'expr': expr_df,
        'meta': meta_df,
        'ctrl_ids': ctrl_ids,
        'ptsd_ids': ptsd_ids,
        'genes': list(expr_df.index),
        'name': cfg['name'],
    }

    log(f"  {gse_id}: {len(expr_df)} genes, {len(ctrl_ids)} ctrl, {len(ptsd_ids)} PTSD")

# ============================================================================
# 1. COMMON-GENES WJ (CRITICAL)
# ============================================================================
log(f"\n{'='*70}")
log("1. COMMON-GENES WJ ANALYSIS")
log(f"{'='*70}")

gene_sets = [set(loaded[g]['genes']) for g in loaded]
common_genes = sorted(set.intersection(*gene_sets))
log(f"Common genes across all 3 datasets: {len(common_genes)}")

# Check GOI in common genes
goi_in_common = [g for g in GENES_OF_INTEREST if g in common_genes]
log(f"GOI in common set: {len(goi_in_common)} — {', '.join(goi_in_common)}")

common_wj = {}
for gse_id, data in loaded.items():
    expr = data['expr'].loc[[g for g in common_genes if g in data['expr'].index]]
    ctrl_data = expr[data['ctrl_ids']].values.astype(np.float64)
    ptsd_data = expr[data['ptsd_ids']].values.astype(np.float64)

    corr_ctrl = fast_spearman_matrix(ctrl_data)
    corr_ptsd = fast_spearman_matrix(ptsd_data)
    wj = weighted_jaccard(corr_ctrl, corr_ptsd)
    common_wj[gse_id] = wj
    log(f"  {gse_id} ({data['name']}): WJ on {len(expr)} common genes = {wj:.4f}")

log(f"\nComparison (common genes vs all genes):")
original_wj = {'GSE97356': 0.8537, 'GSE81761': 0.7327, 'GSE67663': 0.5439}
for gse_id in loaded:
    diff = common_wj[gse_id] - original_wj[gse_id]
    log(f"  {gse_id}: all={original_wj[gse_id]:.4f}, common={common_wj[gse_id]:.4f}, "
        f"diff={diff:+.4f}")

# Save
pd.DataFrame([
    {'dataset': g, 'name': loaded[g]['name'],
     'wj_all_genes': original_wj[g], 'wj_common_genes': common_wj[g],
     'n_common': len(common_genes)}
    for g in loaded
]).to_csv(os.path.join(ROBUST_DIR, 'common_genes_wj.csv'), index=False)

# ============================================================================
# 2. SIGMAR1 PRESERVATION RANK TEST (CRITICAL)
# ============================================================================
log(f"\n{'='*70}")
log("2. SIGMAR1 PRESERVATION RANK TEST")
log(f"{'='*70}")

for gse_id, data in loaded.items():
    log(f"\n  {gse_id} ({data['name']}):")
    expr = data['expr']
    ctrl_data = expr[data['ctrl_ids']].values.astype(np.float64)
    ptsd_data = expr[data['ptsd_ids']].values.astype(np.float64)
    genes = list(expr.index)

    corr_ctrl = fast_spearman_matrix(ctrl_data)
    corr_ptsd = fast_spearman_matrix(ptsd_data)

    # Compute preservation for ALL pairs
    idx_i, idx_j = np.triu_indices(len(genes), k=1)
    r_ctrl = corr_ctrl[idx_i, idx_j]
    r_ptsd = corr_ptsd[idx_i, idx_j]

    # Unsigned preservation: |r_ptsd| / |r_ctrl|
    with np.errstate(divide='ignore', invalid='ignore'):
        abs_pres = np.where(np.abs(r_ctrl) > 0.05,
                            np.abs(r_ptsd) / np.abs(r_ctrl), np.nan)

    # Remove NaN/Inf
    valid = np.isfinite(abs_pres)
    abs_pres_valid = abs_pres[valid]

    # Distribution stats
    median_pres = np.nanmedian(abs_pres_valid)
    mean_pres = np.nanmean(abs_pres_valid[abs_pres_valid < 10])  # cap outliers
    log(f"    All-pair preservation: median={median_pres:.3f}, "
        f"mean(capped)={mean_pres:.3f}")

    # SIGMAR1-methylation pairs
    for partner in SIGMAR1_METH:
        if 'SIGMAR1' in genes and partner in genes:
            i_sig = genes.index('SIGMAR1')
            j_part = genes.index(partner)
            r_c = corr_ctrl[i_sig, j_part]
            r_p = corr_ptsd[i_sig, j_part]
            pres = abs(r_p) / abs(r_c) if abs(r_c) > 0.05 else float('nan')

            # Percentile rank in all-pair distribution
            if np.isfinite(pres):
                percentile = np.nanmean(abs_pres_valid <= pres) * 100
                log(f"    SIGMAR1-{partner}: preservation={pres:.3f}, "
                    f"percentile={percentile:.1f}%")
            else:
                log(f"    SIGMAR1-{partner}: preservation=N/A (ctrl r too small)")

    # FKBP5 preservation for comparison
    if 'FKBP5' in genes:
        fkbp5_idx = genes.index('FKBP5')
        fkbp5_pres = []
        for j in range(len(genes)):
            if j == fkbp5_idx:
                continue
            r_c = corr_ctrl[fkbp5_idx, j]
            r_p = corr_ptsd[fkbp5_idx, j]
            if abs(r_c) > 0.05:
                fkbp5_pres.append(abs(r_p) / abs(r_c))

        if fkbp5_pres:
            fkbp5_median = np.median(fkbp5_pres)
            fkbp5_pctile = np.nanmean(abs_pres_valid <= fkbp5_median) * 100
            log(f"    FKBP5 median preservation: {fkbp5_median:.3f}, "
                f"percentile={fkbp5_pctile:.1f}%")

# ============================================================================
# 3. PEARSON vs SPEARMAN COMPARISON (CRITICAL)
# ============================================================================
log(f"\n{'='*70}")
log("3. PEARSON vs SPEARMAN WJ COMPARISON")
log(f"{'='*70}")

pearson_wj = {}
for gse_id, data in loaded.items():
    expr = data['expr']
    ctrl_data = expr[data['ctrl_ids']].values.astype(np.float64)
    ptsd_data = expr[data['ptsd_ids']].values.astype(np.float64)

    corr_ctrl_p = fast_pearson_matrix(ctrl_data)
    corr_ptsd_p = fast_pearson_matrix(ptsd_data)
    wj_p = weighted_jaccard(corr_ctrl_p, corr_ptsd_p)

    corr_ctrl_s = fast_spearman_matrix(ctrl_data)
    corr_ptsd_s = fast_spearman_matrix(ptsd_data)
    wj_s = weighted_jaccard(corr_ctrl_s, corr_ptsd_s)

    pearson_wj[gse_id] = wj_p
    diff = wj_p - wj_s
    log(f"  {gse_id}: Spearman WJ={wj_s:.4f}, Pearson WJ={wj_p:.4f}, "
        f"diff={diff:+.4f}")

pd.DataFrame([
    {'dataset': g, 'spearman_wj': original_wj[g],
     'pearson_wj': pearson_wj[g], 'difference': pearson_wj[g] - original_wj[g]}
    for g in loaded
]).to_csv(os.path.join(ROBUST_DIR, 'pearson_vs_spearman.csv'), index=False)

# ============================================================================
# 4. CELL-TYPE DECONVOLUTION SENSITIVITY (CRITICAL - blood genomics)
# ============================================================================
log(f"\n{'='*70}")
log("4. CELL-TYPE DECONVOLUTION SENSITIVITY")
log(f"{'='*70}")

CELL_MARKERS = {
    'CD4_T': ['CD4', 'IL7R', 'TCF7', 'LEF1', 'CCR7', 'MAL', 'LDHB'],
    'CD8_T': ['CD8A', 'CD8B', 'GZMK', 'GZMB', 'PRF1', 'NKG7', 'CCL5'],
    'B_cells': ['CD19', 'MS4A1', 'CD79A', 'CD79B', 'PAX5', 'BANK1', 'BLK'],
    'NK': ['NCAM1', 'KLRD1', 'KLRF1', 'GNLY', 'FCGR3A', 'TYROBP'],
    'Monocytes': ['CD14', 'LYZ', 'S100A8', 'S100A9', 'VCAN', 'FCN1'],
    'Neutrophils': ['CSF3R', 'CXCR2', 'S100A12', 'MMP9', 'CEACAM8'],
}

for gse_id, data in loaded.items():
    log(f"\n  {gse_id} ({data['name']}):")
    expr = data['expr']
    genes = list(expr.index)
    all_ids = np.concatenate([data['ctrl_ids'], data['ptsd_ids']])
    group_labels = (['Control'] * len(data['ctrl_ids']) +
                    ['PTSD'] * len(data['ptsd_ids']))

    # Estimate cell proportions
    cell_scores = {}
    for cell_type, markers in CELL_MARKERS.items():
        present = [m for m in markers if m in genes]
        if len(present) < 2:
            continue

        marker_expr = expr.loc[present, all_ids].values.astype(float)
        # Z-score each marker across samples
        z_scored = np.zeros_like(marker_expr)
        for k in range(marker_expr.shape[0]):
            row = marker_expr[k]
            mu, sigma = np.mean(row), np.std(row)
            if sigma > 0:
                z_scored[k] = (row - mu) / sigma
        cell_scores[cell_type] = np.mean(z_scored, axis=0)

    if not cell_scores:
        log(f"    Insufficient markers for deconvolution")
        continue

    # Test if cell proportions differ between groups
    n_ctrl = len(data['ctrl_ids'])
    log(f"    Cell type differences (PTSD vs Control):")
    any_sig = False
    for ct, scores in cell_scores.items():
        ctrl_s = scores[:n_ctrl]
        ptsd_s = scores[n_ctrl:]
        t, p = stats.ttest_ind(ctrl_s, ptsd_s, equal_var=False)
        sig = '*' if p < 0.05 else ''
        if p < 0.05:
            any_sig = True
        log(f"      {ct}: ctrl={np.mean(ctrl_s):.3f}, "
            f"PTSD={np.mean(ptsd_s):.3f}, p={p:.4f} {sig}")

    if any_sig:
        log(f"    Significant cell-type differences detected.")
        log(f"    Computing WJ after regressing out cell proportions...")

        # Regress out cell proportions from expression data
        cell_matrix = np.column_stack(list(cell_scores.values()))
        expr_vals = expr[all_ids].values.astype(float)

        # OLS residuals: for each gene, regress on cell proportions
        from numpy.linalg import lstsq
        X = np.column_stack([np.ones(len(all_ids)), cell_matrix])
        residuals = np.zeros_like(expr_vals)
        for i in range(expr_vals.shape[0]):
            y = expr_vals[i]
            mask = ~np.isnan(y)
            if mask.sum() > X.shape[1]:
                beta, _, _, _ = lstsq(X[mask], y[mask], rcond=None)
                residuals[i, mask] = y[mask] - X[mask] @ beta
            else:
                residuals[i] = y

        # Recompute WJ on residualized expression
        ctrl_resid = residuals[:, :n_ctrl]
        ptsd_resid = residuals[:, n_ctrl:]
        corr_ctrl_r = fast_spearman_matrix(ctrl_resid)
        corr_ptsd_r = fast_spearman_matrix(ptsd_resid)
        wj_adjusted = weighted_jaccard(corr_ctrl_r, corr_ptsd_r)

        log(f"    WJ before adjustment: {original_wj[gse_id]:.4f}")
        log(f"    WJ after cell-type adjustment: {wj_adjusted:.4f}")
        log(f"    Difference: {wj_adjusted - original_wj[gse_id]:+.4f}")

        # Check SIGMAR1 preservation after adjustment
        if 'SIGMAR1' in genes:
            sig_idx = genes.index('SIGMAR1')
            for partner in SIGMAR1_METH:
                if partner in genes:
                    p_idx = genes.index(partner)
                    r_c = corr_ctrl_r[sig_idx, p_idx]
                    r_p = corr_ptsd_r[sig_idx, p_idx]
                    pres = (r_p / r_c * 100) if abs(r_c) > 0.01 else float('nan')
                    log(f"      SIGMAR1-{partner} after adjustment: "
                        f"ctrl={r_c:.3f}, PTSD={r_p:.3f}, pres={pres:.0f}%")
    else:
        log(f"    No significant cell-type differences. Adjustment not needed.")

# ============================================================================
# 5. BOOTSTRAP CI FOR WJ (IMPORTANT)
# ============================================================================
log(f"\n{'='*70}")
log("5. BOOTSTRAP CONFIDENCE INTERVALS FOR WJ")
log(f"{'='*70}")

N_BOOTSTRAP = 500
rng = np.random.RandomState(RANDOM_SEED)

for gse_id, data in loaded.items():
    log(f"\n  {gse_id} ({data['name']}):")
    expr = data['expr']
    ctrl_data = expr[data['ctrl_ids']].values.astype(np.float64)
    ptsd_data = expr[data['ptsd_ids']].values.astype(np.float64)
    n_ctrl = ctrl_data.shape[1]
    n_ptsd = ptsd_data.shape[1]

    boot_wj = np.zeros(N_BOOTSTRAP)
    t0 = time.time()
    for b in range(N_BOOTSTRAP):
        # Resample subjects with replacement within each group
        ctrl_idx = rng.choice(n_ctrl, n_ctrl, replace=True)
        ptsd_idx = rng.choice(n_ptsd, n_ptsd, replace=True)

        boot_ctrl = fast_spearman_matrix(ctrl_data[:, ctrl_idx])
        boot_ptsd = fast_spearman_matrix(ptsd_data[:, ptsd_idx])
        boot_wj[b] = weighted_jaccard(boot_ctrl, boot_ptsd)

        if (b + 1) % 100 == 0:
            elapsed = time.time() - t0
            remaining = elapsed / (b + 1) * (N_BOOTSTRAP - b - 1) / 60
            log(f"    Bootstrap {b+1}/{N_BOOTSTRAP} (~{remaining:.1f}m remaining)")

    ci_lo = np.percentile(boot_wj, 2.5)
    ci_hi = np.percentile(boot_wj, 97.5)
    log(f"    WJ = {original_wj[gse_id]:.4f} [95% CI: {ci_lo:.4f} - {ci_hi:.4f}]")

    # Save
    pd.DataFrame({'bootstrap_wj': boot_wj}).to_csv(
        os.path.join(ROBUST_DIR, f'{gse_id}_bootstrap_ci.csv'), index=False)

# ============================================================================
# 6. EFFECT SIZE (IMPORTANT)
# ============================================================================
log(f"\n{'='*70}")
log("6. EFFECT SIZES")
log(f"{'='*70}")

for gse_id in loaded:
    null_file = os.path.join(RESULTS_DIR, gse_id, f'{gse_id}_null_distribution.csv')
    if os.path.exists(null_file):
        null = pd.read_csv(null_file)['null_wj'].values
        obs = original_wj[gse_id]
        z_score = (obs - null.mean()) / null.std()
        cohens_d = (null.mean() - obs) / null.std()  # positive = more reorganization
        log(f"  {gse_id}: z={z_score:.2f}, Cohen's d={cohens_d:.2f} "
            f"(obs={obs:.4f}, null mean={null.mean():.4f}, null std={null.std():.4f})")

# ============================================================================
# 7. BATCH EFFECT CHECK (IMPORTANT)
# ============================================================================
log(f"\n{'='*70}")
log("7. BATCH EFFECT CHECK")
log(f"{'='*70}")

for gse_id, data in loaded.items():
    meta = data['meta']
    batch_cols = [c for c in meta.columns if 'batch' in c.lower()]
    if not batch_cols:
        log(f"  {gse_id}: No batch column found")
        continue

    for bc in batch_cols:
        log(f"  {gse_id} batch column: '{bc}'")
        # Check if batch is confounded with group
        ct = pd.crosstab(meta['group'], meta[bc])
        log(f"    Cross-tabulation:\n{ct.to_string()}")
        # Chi-squared test
        chi2, p, dof, expected = stats.chi2_contingency(ct)
        log(f"    Chi-squared test: chi2={chi2:.2f}, p={p:.4f}")
        if p < 0.05:
            log(f"    WARNING: Batch is significantly associated with group!")
        else:
            log(f"    OK: Batch is not significantly associated with group.")

# ============================================================================
# 8. BINARY JACCARD SENSITIVITY (NICE TO HAVE)
# ============================================================================
log(f"\n{'='*70}")
log("8. BINARY JACCARD AT MULTIPLE THRESHOLDS")
log(f"{'='*70}")

thresholds = [0.2, 0.3, 0.5]
for gse_id, data in loaded.items():
    expr = data['expr']
    ctrl_data = expr[data['ctrl_ids']].values.astype(np.float64)
    ptsd_data = expr[data['ptsd_ids']].values.astype(np.float64)
    corr_ctrl = fast_spearman_matrix(ctrl_data)
    corr_ptsd = fast_spearman_matrix(ptsd_data)

    log(f"\n  {gse_id}:")
    for t in thresholds:
        bj = binary_jaccard(corr_ctrl, corr_ptsd, t)
        log(f"    threshold={t}: Binary Jaccard = {bj:.4f}")

# ============================================================================
# 9. SEX DISTRIBUTION (NICE TO HAVE)
# ============================================================================
log(f"\n{'='*70}")
log("9. SEX DISTRIBUTION")
log(f"{'='*70}")

for gse_id, data in loaded.items():
    meta = data['meta']
    sex_cols = [c for c in meta.columns if 'sex' in c.lower() or 'gender' in c.lower()]
    if sex_cols:
        for sc in sex_cols:
            ct = pd.crosstab(meta['group'], meta[sc])
            log(f"  {gse_id} ({sc}):\n{ct.to_string()}")
    else:
        log(f"  {gse_id}: No sex column found")

# ============================================================================
# SUMMARY
# ============================================================================
log(f"\n{'='*70}")
log("ROBUSTNESS ANALYSIS COMPLETE")
log(f"{'='*70}")
log(f"All results saved to: {ROBUST_DIR}")
log(f"Total time: {(time.time()-START)/60:.1f} minutes")
