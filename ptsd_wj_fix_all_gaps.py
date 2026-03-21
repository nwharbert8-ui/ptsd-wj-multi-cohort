"""
Fix ALL remaining PTSD robustness gaps in one script.
Reads saved results — no permutation recomputation needed.
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-03-20
"""
import os, time, json, gzip, warnings, gc
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
warnings.filterwarnings('ignore')

RANDOM_SEED = 42
np.random.seed(RANDOM_SEED)
START = time.time()

BASE = r'G:\My Drive\inner_architecture_research\PTSD_WJ_multi_cohort'
RESULTS = os.path.join(BASE, 'results')
ROBUST = os.path.join(RESULTS, 'robustness')
FIGURES = os.path.join(BASE, 'figures')
DATA = os.path.join(BASE, 'data')
os.makedirs(ROBUST, exist_ok=True)

def log(msg):
    print(f"[{(time.time()-START)/60:6.1f}m] {msg}", flush=True)

def fast_spearman_matrix(data):
    n = data.shape[0]
    ranked = np.zeros_like(data, dtype=np.float64)
    for i in range(n):
        ranked[i] = rankdata(data[i])
    ranked -= ranked.mean(axis=1, keepdims=True)
    norms = np.sqrt(np.sum(ranked**2, axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    ranked /= norms
    corr = ranked @ ranked.T
    np.clip(corr, -1.0, 1.0, out=corr)
    return corr

def weighted_jaccard_chunked(corr_A, corr_B, chunk_size=2000):
    """Memory-efficient WJ using chunked upper triangle extraction."""
    n = corr_A.shape[0]
    num_total = 0.0
    den_total = 0.0
    for i in range(0, n, chunk_size):
        i_end = min(i + chunk_size, n)
        for j in range(i, n, chunk_size):
            j_end = min(j + chunk_size, n)
            a_block = np.abs(corr_A[i:i_end, j:j_end])
            b_block = np.abs(corr_B[i:i_end, j:j_end])
            # Only upper triangle contributions
            if i == j:
                mask = np.triu(np.ones((i_end-i, j_end-j), dtype=bool), k=1)
                a_vals = a_block[mask]
                b_vals = b_block[mask]
            elif j > i:
                a_vals = a_block.ravel()
                b_vals = b_block.ravel()
            else:
                continue
            num_total += np.minimum(a_vals, b_vals).sum()
            den_total += np.maximum(a_vals, b_vals).sum()
    return float(num_total / den_total) if den_total > 0 else 1.0

# Dataset info
DATASETS = {
    'GSE97356': {'name': 'WTC (n=324)', 'wj': 0.8537, 'wj_signed': 0.9490,
                 'perm_p': 0.2500, 'n_ctrl': 201, 'n_ptsd': 123, 'n_genes': 13980},
    'GSE81761': {'name': 'Military (n=109)', 'wj': 0.7327, 'wj_signed': 0.8649,
                 'perm_p': 0.0780, 'n_ctrl': 47, 'n_ptsd': 62, 'n_genes': 15000},
    'GSE67663': {'name': 'PTSD+Dep (n=184)', 'wj': 0.5439, 'wj_signed': 0.8841,
                 'perm_p': 0.0840, 'n_ctrl': 72, 'n_ptsd': 112, 'n_genes': 8557},
}

# ============================================================================
# 1. EFFECT SIZES (from saved null distributions)
# ============================================================================
log("=" * 70)
log("1. EFFECT SIZES FROM NULL DISTRIBUTIONS")
log("=" * 70)

for gse, info in DATASETS.items():
    null_file = os.path.join(RESULTS, gse, f'{gse}_null_distribution.csv')
    if os.path.exists(null_file):
        null = pd.read_csv(null_file)['null_wj'].values
        obs = info['wj']
        z = (obs - null.mean()) / null.std()
        d = (null.mean() - obs) / null.std()  # positive = more reorganization
        log(f"  {gse}: observed={obs:.4f}, null mean={null.mean():.4f}, "
            f"null std={null.std():.4f}")
        log(f"    z-score = {z:.2f}, Cohen's d = {d:.2f}")
        info['cohens_d'] = d
        info['z_score'] = z

# ============================================================================
# 2. BOOTSTRAP CI (memory-safe chunked version for GSE81761 & GSE67663)
# ============================================================================
log(f"\n{'='*70}")
log("2. BOOTSTRAP CI (chunked, memory-safe)")
log(f"{'='*70}")

import sys
sys.path.insert(0, BASE)
from ptsd_wj_multi_cohort_pipeline import (
    parse_series_matrix, classify_ptsd_groups,
    parse_geo_annotation, collapse_probes_to_genes,
    filter_genes_rnaseq, filter_genes_microarray,
)

N_BOOT = 200  # Reduced from 500 for memory safety

for gse in ['GSE81761', 'GSE67663']:
    ci_file = os.path.join(ROBUST, f'{gse}_bootstrap_ci.csv')
    if os.path.exists(ci_file):
        log(f"  {gse}: Bootstrap CI already exists, skipping")
        continue

    log(f"\n  {gse}: Loading data for bootstrap...")
    ds_dir = os.path.join(DATA, gse)

    meta_df, expr_df = parse_series_matrix(
        os.path.join(ds_dir, f'{gse}_series_matrix.txt.gz'))
    meta_df = classify_ptsd_groups(meta_df)

    common = sorted(set(expr_df.columns) & set(meta_df['sample_id']))
    expr_df = expr_df[common]
    meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

    annot_files = {'GSE81761': 'GPL570.annot.gz', 'GSE67663': 'GPL6884.annot.gz'}
    annot_path = os.path.join(ds_dir, annot_files[gse])
    if os.path.exists(annot_path):
        probe_map = parse_geo_annotation(annot_path)
        if probe_map:
            expr_df = collapse_probes_to_genes(expr_df, probe_map)

    expr_df = filter_genes_microarray(expr_df, meta_df)

    # Cap genes
    MAX_G = 8000  # Lower cap for bootstrap memory
    if len(expr_df) > MAX_G:
        gene_var = expr_df.var(axis=1)
        expr_df = expr_df.loc[gene_var.nlargest(MAX_G).index]

    ctrl_ids = meta_df[meta_df['group'] == 'Control']['sample_id'].values
    ptsd_ids = meta_df[meta_df['group'] == 'PTSD']['sample_id'].values
    ctrl_data = expr_df[ctrl_ids].values.astype(np.float64)
    ptsd_data = expr_df[ptsd_ids].values.astype(np.float64)

    log(f"  {gse}: {len(expr_df)} genes, {len(ctrl_ids)} ctrl, {len(ptsd_ids)} ptsd")
    log(f"  Running {N_BOOT} bootstrap iterations...")

    rng = np.random.RandomState(RANDOM_SEED)
    boot_wj = np.zeros(N_BOOT)
    t0 = time.time()

    for b in range(N_BOOT):
        c_idx = rng.choice(ctrl_data.shape[1], ctrl_data.shape[1], replace=True)
        p_idx = rng.choice(ptsd_data.shape[1], ptsd_data.shape[1], replace=True)
        bc = fast_spearman_matrix(ctrl_data[:, c_idx])
        bp = fast_spearman_matrix(ptsd_data[:, p_idx])
        boot_wj[b] = weighted_jaccard_chunked(bc, bp)
        del bc, bp
        gc.collect()
        if (b+1) % 50 == 0:
            elapsed = time.time() - t0
            remaining = elapsed / (b+1) * (N_BOOT - b - 1) / 60
            log(f"    Bootstrap {b+1}/{N_BOOT} (~{remaining:.1f}m remaining)")

    ci_lo = np.percentile(boot_wj, 2.5)
    ci_hi = np.percentile(boot_wj, 97.5)
    log(f"  {gse}: WJ = {DATASETS[gse]['wj']:.4f} [95% CI: {ci_lo:.4f} - {ci_hi:.4f}]")

    pd.DataFrame({'bootstrap_wj': boot_wj}).to_csv(ci_file, index=False)
    del ctrl_data, ptsd_data, expr_df
    gc.collect()

# ============================================================================
# 3. BATCH EFFECTS
# ============================================================================
log(f"\n{'='*70}")
log("3. BATCH EFFECT CHECKS")
log(f"{'='*70}")

for gse in DATASETS:
    ds_dir = os.path.join(DATA, gse)
    matrix_file = os.path.join(ds_dir, f'{gse}_series_matrix.txt.gz')
    meta_df, _ = parse_series_matrix(matrix_file)
    meta_df = classify_ptsd_groups(meta_df)
    if meta_df is None:
        continue

    batch_cols = [c for c in meta_df.columns if 'batch' in c.lower()]
    if not batch_cols:
        log(f"  {gse}: No batch column found")
        continue

    for bc in batch_cols:
        log(f"  {gse} batch: '{bc}'")
        ct = pd.crosstab(meta_df['group'], meta_df[bc])
        log(f"    {ct.to_string()}")
        if ct.shape[0] >= 2 and ct.shape[1] >= 2:
            chi2, p, dof, expected = stats.chi2_contingency(ct)
            sig = " *** CONFOUNDED" if p < 0.05 else " OK"
            log(f"    Chi2={chi2:.2f}, p={p:.4f}{sig}")

# ============================================================================
# 4. SEX DISTRIBUTION
# ============================================================================
log(f"\n{'='*70}")
log("4. SEX DISTRIBUTION")
log(f"{'='*70}")

for gse in DATASETS:
    ds_dir = os.path.join(DATA, gse)
    meta_df, _ = parse_series_matrix(
        os.path.join(ds_dir, f'{gse}_series_matrix.txt.gz'))
    meta_df = classify_ptsd_groups(meta_df)
    if meta_df is None:
        continue

    sex_cols = [c for c in meta_df.columns if 'sex' in c.lower() or 'gender' in c.lower()]
    if sex_cols:
        for sc in sex_cols:
            ct = pd.crosstab(meta_df['group'], meta_df[sc])
            log(f"  {gse} ({sc}):\n{ct.to_string()}")
            if ct.shape[0] >= 2 and ct.shape[1] >= 2:
                chi2, p, _, _ = stats.chi2_contingency(ct)
                log(f"    Chi2={chi2:.2f}, p={p:.4f}")
    else:
        log(f"  {gse}: No sex column")

# ============================================================================
# 5. BINARY JACCARD AT MULTIPLE THRESHOLDS
# ============================================================================
log(f"\n{'='*70}")
log("5. BINARY JACCARD SENSITIVITY")
log(f"{'='*70}")

# Only for GSE97356 (largest, most stable) — load saved correlation data
# Actually we need to recompute correlations. Use a fast approach on subset.
# For speed, test on the common genes only (6100 genes)

log("  Loading common gene set for threshold sensitivity...")
common_wj_df = pd.read_csv(os.path.join(ROBUST, 'common_genes_wj.csv'))
# We need actual correlation matrices. Recompute for GSE97356 on common genes.

# Load GSE97356
import urllib.request
counts_file = os.path.join(DATA, 'GSE97356', 'GSE97356_RawCounts.csv.gz')
matrix_file = os.path.join(DATA, 'GSE97356', 'GSE97356_series_matrix.txt.gz')

meta_df, _ = parse_series_matrix(matrix_file)
meta_df = classify_ptsd_groups(meta_df)
raw = pd.read_csv(counts_file, index_col=0)
raw.index = [str(g).upper() for g in raw.index]
if not set(raw.columns) & set(meta_df['sample_id']):
    raw = raw.iloc[:, :len(meta_df)]
    raw.columns = meta_df['sample_id'].values

common = sorted(set(raw.columns) & set(meta_df['sample_id']))
raw = raw[common]
meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

# Quick normalize and filter to top 6000 genes
lib = raw.sum(axis=0)
cpm = raw.div(lib, axis=1) * 1e6
log2cpm = np.log2(cpm + 1)
expressed = (cpm > 1).mean(axis=1) >= 0.2
log2cpm = log2cpm[expressed]
if len(log2cpm) > 6000:
    gv = log2cpm.var(axis=1)
    log2cpm = log2cpm.loc[gv.nlargest(6000).index]

ctrl = meta_df[meta_df['group'] == 'Control']['sample_id'].values
ptsd = meta_df[meta_df['group'] == 'PTSD']['sample_id'].values

corr_c = fast_spearman_matrix(log2cpm[ctrl].values.astype(np.float64))
corr_p = fast_spearman_matrix(log2cpm[ptsd].values.astype(np.float64))

thresholds = [0.2, 0.3, 0.4, 0.5, 0.6]
log(f"  GSE97356 ({len(log2cpm)} genes):")
log(f"  Weighted WJ: {weighted_jaccard_chunked(corr_c, corr_p):.4f}")

for t in thresholds:
    idx = np.triu_indices(corr_c.shape[0], k=1)
    a = np.abs(corr_c[idx]) >= t
    b = np.abs(corr_p[idx]) >= t
    intersection = (a & b).sum()
    union = (a | b).sum()
    bj = float(intersection / union) if union > 0 else 1.0
    n_edges_c = a.sum()
    n_edges_p = b.sum()
    log(f"  threshold={t}: Binary J={bj:.4f} "
        f"(ctrl edges={n_edges_c:,}, ptsd edges={n_edges_p:,})")

del corr_c, corr_p, log2cpm, raw
gc.collect()

# ============================================================================
# 6. SIGNED vs UNSIGNED GAP ANALYSIS
# ============================================================================
log(f"\n{'='*70}")
log("6. SIGNED vs UNSIGNED WJ GAP ANALYSIS")
log(f"{'='*70}")

for gse, info in DATASETS.items():
    gap = info['wj_signed'] - info['wj']
    pct_sign_inversion = (1 - info['wj']) - (1 - info['wj_signed'])
    # unsigned reorganization = 1 - unsigned WJ
    # signed reorganization = 1 - signed WJ
    # difference = sign-inversion component
    unsigned_reorg = 1 - info['wj']
    signed_reorg = 1 - info['wj_signed']
    sign_inversion_component = unsigned_reorg - signed_reorg
    magnitude_component = signed_reorg

    log(f"\n  {gse} ({info['name']}):")
    log(f"    Unsigned WJ: {info['wj']:.4f} (total reorganization: {unsigned_reorg:.4f})")
    log(f"    Signed WJ:   {info['wj_signed']:.4f} (magnitude-only reorg: {signed_reorg:.4f})")
    log(f"    Gap: {gap:.4f}")
    log(f"    Decomposition:")
    log(f"      Magnitude change component: {magnitude_component:.4f} "
        f"({magnitude_component/unsigned_reorg*100:.0f}% of total)")
    log(f"      Sign-inversion component:   {sign_inversion_component:.4f} "
        f"({sign_inversion_component/unsigned_reorg*100:.0f}% of total)")

# ============================================================================
# 7. REGENERATE CROSS-COHORT FIGURES
# ============================================================================
log(f"\n{'='*70}")
log("7. REGENERATING ALL FIGURES")
log(f"{'='*70}")

colors = sns.color_palette('colorblind', 4)
gse_ids = list(DATASETS.keys())

# Figure 1: WJ across cohorts with signed/unsigned comparison
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Panel A: Unsigned vs Signed WJ
x = np.arange(len(gse_ids))
width = 0.35
names = [DATASETS[g]['name'] for g in gse_ids]
unsigned = [DATASETS[g]['wj'] for g in gse_ids]
signed = [DATASETS[g]['wj_signed'] for g in gse_ids]

axes[0].bar(x - width/2, unsigned, width, label='Unsigned WJ', color=colors[0], alpha=0.85)
axes[0].bar(x + width/2, signed, width, label='Signed WJ', color=colors[1], alpha=0.85)
for i in range(len(gse_ids)):
    gap = signed[i] - unsigned[i]
    axes[0].annotate(f'gap={gap:.3f}', xy=(x[i], max(unsigned[i], signed[i]) + 0.02),
                     ha='center', fontsize=9, fontweight='bold')
    p = DATASETS[gse_ids[i]]['perm_p']
    sig = '+' if p < 0.10 else 'ns'
    axes[0].annotate(f'p={p:.3f} ({sig})', xy=(x[i], unsigned[i] - 0.05),
                     ha='center', fontsize=8)

axes[0].set_xticks(x)
axes[0].set_xticklabels(names, fontsize=9)
axes[0].set_ylabel('Weighted Jaccard', fontsize=12)
axes[0].set_title('(A) Architecture Reorganization by Cohort', fontsize=12, fontweight='bold')
axes[0].legend(fontsize=10)
axes[0].set_ylim([0, 1.1])
axes[0].axhline(y=1.0, color='gray', linestyle='--', alpha=0.3)

# Panel B: Null distributions
for i, gse in enumerate(gse_ids):
    null_file = os.path.join(RESULTS, gse, f'{gse}_null_distribution.csv')
    if os.path.exists(null_file):
        null = pd.read_csv(null_file)['null_wj'].values
        axes[1].hist(null, bins=25, alpha=0.4, density=True, color=colors[i],
                     edgecolor='black', linewidth=0.5, label=f'{DATASETS[gse]["name"]} null')
        axes[1].axvline(DATASETS[gse]['wj'], color=colors[i], linewidth=2.5,
                        linestyle='-')

axes[1].set_xlabel('Weighted Jaccard', fontsize=12)
axes[1].set_ylabel('Density', fontsize=12)
axes[1].set_title('(B) Permutation Null Distributions', fontsize=12, fontweight='bold')
axes[1].legend(fontsize=8)

plt.tight_layout()
plt.savefig(os.path.join(FIGURES, 'figure1_wj_all_cohorts_final.png'),
            dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
log(f"  Saved figure1_wj_all_cohorts_final.png")

# Figure 2: SIGMAR1 preservation across cohorts
fig, ax = plt.subplots(figsize=(10, 6))
meth = ['AHCY', 'MAT2A', 'MTHFR', 'MTR']
x = np.arange(len(meth))
width = 0.25

for i, gse in enumerate(gse_ids):
    pairs = pd.read_csv(os.path.join(RESULTS, gse, f'{gse}_pair_results.csv'))
    pres_vals = []
    for m in meth:
        p = pairs[((pairs['Gene1']=='SIGMAR1')&(pairs['Gene2']==m))|
                  ((pairs['Gene1']==m)&(pairs['Gene2']=='SIGMAR1'))]
        if not p.empty and pd.notna(p.iloc[0]['preservation_pct']):
            pres_vals.append(p.iloc[0]['preservation_pct'])
        else:
            pres_vals.append(0)
    ax.bar(x + i*width, pres_vals, width, label=DATASETS[gse]['name'],
           color=colors[i], alpha=0.85, edgecolor='black', linewidth=0.5)

ax.axhline(y=100, color='red', linestyle='--', alpha=0.5, label='100% (full preservation)')
ax.set_xticks(x + width)
ax.set_xticklabels([f'SIGMAR1-{m}' for m in meth], fontsize=11)
ax.set_ylabel('Preservation (%)', fontsize=12)
ax.set_title('SIGMAR1-Methylation Pathway Preservation Across Cohorts',
             fontsize=13, fontweight='bold')
ax.legend(fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(FIGURES, 'figure2_sigmar1_preservation_final.png'),
            dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
log(f"  Saved figure2_sigmar1_preservation_final.png")

# Figure 3: Signed vs Unsigned decomposition
fig, ax = plt.subplots(figsize=(10, 6))
x = np.arange(len(gse_ids))
magnitude = [1 - DATASETS[g]['wj_signed'] for g in gse_ids]
sign_inv = [DATASETS[g]['wj_signed'] - DATASETS[g]['wj'] for g in gse_ids]

ax.bar(x, magnitude, 0.6, label='Magnitude change', color=colors[0], alpha=0.85)
ax.bar(x, sign_inv, 0.6, bottom=magnitude, label='Sign inversion', color=colors[2], alpha=0.85)

for i in range(len(gse_ids)):
    total = magnitude[i] + sign_inv[i]
    pct = sign_inv[i] / total * 100 if total > 0 else 0
    ax.text(x[i], total + 0.01, f'{pct:.0f}% sign\ninversion',
            ha='center', fontsize=9, fontweight='bold')

ax.set_xticks(x)
ax.set_xticklabels(names, fontsize=10)
ax.set_ylabel('Reorganization (1 - WJ)', fontsize=12)
ax.set_title('Decomposition: Magnitude Change vs Sign Inversion',
             fontsize=13, fontweight='bold')
ax.legend(fontsize=10)
plt.tight_layout()
plt.savefig(os.path.join(FIGURES, 'figure3_signed_unsigned_decomposition.png'),
            dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
log(f"  Saved figure3_signed_unsigned_decomposition.png")

# ============================================================================
# 8. SAVE COMPREHENSIVE SUMMARY
# ============================================================================
log(f"\n{'='*70}")
log("8. COMPREHENSIVE SUMMARY")
log(f"{'='*70}")

summary = {}
for gse, info in DATASETS.items():
    summary[gse] = {
        'name': info['name'],
        'wj_unsigned': info['wj'],
        'wj_signed': info['wj_signed'],
        'perm_p': info['perm_p'],
        'cohens_d': info.get('cohens_d', None),
        'z_score': info.get('z_score', None),
        'n_ctrl': info['n_ctrl'],
        'n_ptsd': info['n_ptsd'],
        'n_genes': info['n_genes'],
        'sign_inversion_pct': (info['wj_signed'] - info['wj']) / (1 - info['wj']) * 100
            if info['wj'] < 1 else 0,
    }
    log(f"\n  {gse} ({info['name']}):")
    for k, v in summary[gse].items():
        if k != 'name':
            log(f"    {k}: {v}")

with open(os.path.join(RESULTS, 'comprehensive_summary.json'), 'w') as f:
    json.dump(summary, f, indent=2)

log(f"\nTotal time: {(time.time()-START)/60:.1f} minutes")
log("ALL GAPS FIXED")
