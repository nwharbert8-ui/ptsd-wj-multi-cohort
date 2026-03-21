"""
Post-processing: Read saved WJ results, generate cross-cohort analysis and figures.
Reads from results/ directory — does NOT rerun permutation tests.
Author: Drake H. Harbert (D.H.H.)
"""
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

BASE_DIR = r'G:\My Drive\inner_architecture_research\PTSD_WJ_multi_cohort'
RESULTS_DIR = os.path.join(BASE_DIR, 'results')
FIGURES_DIR = os.path.join(BASE_DIR, 'figures')
os.makedirs(FIGURES_DIR, exist_ok=True)

GENES_OF_INTEREST = ['FKBP5', 'SIGMAR1', 'AHCY', 'MAT2A', 'MTHFR', 'MTR',
                     'NR3C1', 'NR3C2', 'BDNF', 'CRH', 'CRHR1', 'CREB1',
                     'INMT', 'DDC', 'TPH1', 'TPH2']

# Load results from both datasets
datasets = {
    'GSE97356': {
        'name': 'WTC Responders\n(Kuan 2017, n=324)',
        'short': 'WTC (n=324)',
        'n_ctrl': 201, 'n_ptsd': 123, 'n_genes': 13980,
        'wj': 0.8537, 'wj_signed': 0.9490, 'perm_p': 0.2500,
        'platform': 'RNA-seq',
    },
    'GSE81761': {
        'name': 'Military PTSD\n(Breen 2015, n=109)',
        'short': 'Military (n=109)',
        'n_ctrl': 47, 'n_ptsd': 62, 'n_genes': 15000,
        'wj': 0.7327, 'wj_signed': 0.8649, 'perm_p': 0.0780,
        'platform': 'Microarray',
    },
}

print("=" * 70)
print("PTSD WJ POST-PROCESSING: CROSS-COHORT ANALYSIS")
print("=" * 70)

# Load pair results
for gse_id, info in datasets.items():
    pair_file = os.path.join(RESULTS_DIR, gse_id, f'{gse_id}_pair_results.csv')
    info['pairs'] = pd.read_csv(pair_file)
    info['n_fdr'] = info['pairs']['fdr_significant'].sum()

    disr_file = os.path.join(RESULTS_DIR, gse_id, f'{gse_id}_gene_disruption.csv')
    if os.path.exists(disr_file):
        info['disruption'] = pd.read_csv(disr_file)
    else:
        info['disruption'] = pd.DataFrame()

    null_file = os.path.join(RESULTS_DIR, gse_id, f'{gse_id}_null_distribution.csv')
    if os.path.exists(null_file):
        info['null_dist'] = pd.read_csv(null_file)['null_wj'].values
    else:
        info['null_dist'] = np.array([])

    print(f"\n{gse_id}: {info['short']}")
    print(f"  WJ (unsigned): {info['wj']:.4f}")
    print(f"  WJ (signed):   {info['wj_signed']:.4f}")
    print(f"  Permutation p: {info['perm_p']:.4f}")
    print(f"  FDR-sig pairs: {info['n_fdr']:,}")
    print(f"  Total pairs stored: {len(info['pairs']):,}")

# ========================================================================
# CROSS-COHORT CONVERGENCE
# ========================================================================
print(f"\n{'='*70}")
print("CROSS-COHORT CONVERGENCE")
print(f"{'='*70}")

# Find genes that appear in FDR-sig pairs across both datasets
gene_disruption_by_dataset = {}
for gse_id, info in datasets.items():
    fdr_pairs = info['pairs'][info['pairs']['fdr_significant'] == True]
    genes = set(fdr_pairs['Gene1'].tolist() + fdr_pairs['Gene2'].tolist())
    gene_disruption_by_dataset[gse_id] = genes
    print(f"\n{gse_id}: {len(genes)} genes involved in FDR-sig pairs")

# Intersection
if all(len(v) > 0 for v in gene_disruption_by_dataset.values()):
    convergent_genes = set.intersection(*gene_disruption_by_dataset.values())
    print(f"\nGenes disrupted in BOTH datasets: {len(convergent_genes)}")
    if convergent_genes:
        # Sort by total disruption count
        conv_details = []
        for gene in convergent_genes:
            total = 0
            for gse_id, info in datasets.items():
                if not info['disruption'].empty:
                    g_row = info['disruption'][info['disruption']['Gene'] == gene]
                    if not g_row.empty:
                        total += g_row.iloc[0]['FDR_sig_pairs']
            goi_marker = " <<< GOI" if gene in GENES_OF_INTEREST else ""
            conv_details.append((gene, total, goi_marker))

        conv_details.sort(key=lambda x: -x[1])
        print("\nTop convergent genes:")
        for gene, total, marker in conv_details[:30]:
            print(f"  {gene}: {total} total FDR pairs across datasets{marker}")

# FKBP5 cross-cohort summary
print(f"\n{'='*70}")
print("FKBP5 CROSS-COHORT SUMMARY")
print(f"{'='*70}")
for gse_id, info in datasets.items():
    pairs = info['pairs']
    fkbp5 = pairs[(pairs['Gene1'] == 'FKBP5') | (pairs['Gene2'] == 'FKBP5')]
    fkbp5_fdr = fkbp5[fkbp5['fdr_significant'] == True]
    fkbp5_nominal = fkbp5[fkbp5['fisher_p'] < 0.05]

    # Direction analysis
    neg_dr = fkbp5[fkbp5['delta_r'] < -0.3]

    print(f"\n{gse_id} ({info['short']}):")
    print(f"  Total FKBP5 pairs tested: {len(fkbp5):,}")
    print(f"  Nominal (p<0.05): {len(fkbp5_nominal):,}")
    print(f"  FDR-significant: {len(fkbp5_fdr)}")
    print(f"  Pairs with dr < -0.3 (disconnection): {len(neg_dr)}")

    if not fkbp5_fdr.empty:
        print(f"  FDR-significant FKBP5 pairs:")
        for _, r in fkbp5_fdr.iterrows():
            partner = r['Gene2'] if r['Gene1'] == 'FKBP5' else r['Gene1']
            print(f"    FKBP5-{partner}: ctrl={r['r_ctrl']:.3f} "
                  f"PTSD={r['r_ptsd']:.3f} dr={r['delta_r']:+.3f} "
                  f"q={r['fisher_q']:.4f}")

# SIGMAR1 methylation cross-cohort
print(f"\n{'='*70}")
print("SIGMAR1-METHYLATION PRESERVATION CROSS-COHORT")
print(f"{'='*70}")
meth_genes = ['AHCY', 'MAT2A', 'MTHFR', 'MTR']
for partner in meth_genes:
    print(f"\n  SIGMAR1-{partner}:")
    for gse_id, info in datasets.items():
        pairs = info['pairs']
        p = pairs[((pairs['Gene1'] == 'SIGMAR1') & (pairs['Gene2'] == partner)) |
                  ((pairs['Gene1'] == partner) & (pairs['Gene2'] == 'SIGMAR1'))]
        if not p.empty:
            r = p.iloc[0]
            pres = f"{r['preservation_pct']:.0f}%" if pd.notna(r['preservation_pct']) else "N/A"
            print(f"    {gse_id}: ctrl={r['r_ctrl']:.3f} PTSD={r['r_ptsd']:.3f} "
                  f"preservation={pres}")
        else:
            print(f"    {gse_id}: not found")

# ========================================================================
# FIGURES
# ========================================================================
print(f"\n{'='*70}")
print("GENERATING FIGURES")
print(f"{'='*70}")

colors = sns.color_palette('colorblind', 4)

# Figure 1: WJ comparison across cohorts
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Panel A: WJ values
gse_ids = list(datasets.keys())
names = [datasets[g]['short'] for g in gse_ids]
wj_vals = [datasets[g]['wj'] for g in gse_ids]
p_vals = [datasets[g]['perm_p'] for g in gse_ids]

bars = axes[0].bar(range(len(names)), wj_vals, color=[colors[0], colors[1]],
                   alpha=0.85, edgecolor='black', linewidth=0.8, width=0.6)
for i, (wj, p) in enumerate(zip(wj_vals, p_vals)):
    sig = '**' if p < 0.01 else ('*' if p < 0.05 else
          ('+' if p < 0.10 else 'ns'))
    axes[0].text(i, wj + 0.015, f'WJ={wj:.3f}\np={p:.3f} ({sig})',
                 ha='center', fontsize=10, fontweight='bold')
axes[0].set_xticks(range(len(names)))
axes[0].set_xticklabels(names, fontsize=11)
axes[0].set_ylabel('Weighted Jaccard Index', fontsize=12)
axes[0].set_title('(A) Correlation Architecture Reorganization', fontsize=13,
                  fontweight='bold')
axes[0].set_ylim([0, 1.05])
axes[0].axhline(y=1.0, color='gray', linestyle='--', alpha=0.3)

# Panel B: Null distributions
for i, gse_id in enumerate(gse_ids):
    info = datasets[gse_id]
    if len(info['null_dist']) > 0:
        axes[1].hist(info['null_dist'], bins=30, alpha=0.5, density=True,
                     color=colors[i], label=f"{info['short']} null",
                     edgecolor='black', linewidth=0.5)
        axes[1].axvline(info['wj'], color=colors[i], linewidth=2.5,
                        linestyle='-', label=f"{info['short']} observed")
axes[1].set_xlabel('Weighted Jaccard', fontsize=12)
axes[1].set_ylabel('Density', fontsize=12)
axes[1].set_title('(B) Permutation Test Null Distributions', fontsize=13,
                  fontweight='bold')
axes[1].legend(fontsize=9)

plt.tight_layout()
fig1_path = os.path.join(FIGURES_DIR, 'figure1_wj_cross_cohort.png')
plt.savefig(fig1_path, dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
print(f"  Saved: {fig1_path}")

# Figure 2: FKBP5 disconnection pattern
fig, axes = plt.subplots(1, 2, figsize=(16, 7))

for ax_idx, gse_id in enumerate(gse_ids):
    ax = axes[ax_idx]
    info = datasets[gse_id]
    pairs = info['pairs']
    fkbp5 = pairs[(pairs['Gene1'] == 'FKBP5') | (pairs['Gene2'] == 'FKBP5')]
    fkbp5 = fkbp5.sort_values('fisher_p').head(15)

    partners = []
    for _, r in fkbp5.iterrows():
        p = r['Gene2'] if r['Gene1'] == 'FKBP5' else r['Gene1']
        partners.append(p)

    x = np.arange(len(partners))
    width = 0.35

    ctrl_r = fkbp5['r_ctrl'].values
    ptsd_r = fkbp5['r_ptsd'].values
    q_vals = fkbp5['fisher_q'].values

    ax.bar(x - width / 2, ctrl_r, width, label='Control', color=colors[0],
           alpha=0.85)
    ax.bar(x + width / 2, ptsd_r, width, label='PTSD', color=colors[1],
           alpha=0.85)

    for i, q in enumerate(q_vals):
        if q < 0.05:
            y_max = max(abs(ctrl_r[i]), abs(ptsd_r[i])) + 0.08
            ax.text(x[i], y_max, '*', ha='center', fontsize=14,
                    fontweight='bold', color='red')

    ax.set_xticks(x)
    ax.set_xticklabels(partners, rotation=45, ha='right', fontsize=8)
    ax.set_ylabel('Spearman r', fontsize=11)
    ax.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    ax.legend(fontsize=9)
    ax.set_title(f'{info["short"]}', fontsize=12, fontweight='bold')

plt.suptitle('FKBP5 Top Disrupted Correlations in PTSD', fontsize=14,
             fontweight='bold', y=1.02)
plt.tight_layout()
fig2_path = os.path.join(FIGURES_DIR, 'figure2_fkbp5_disconnection.png')
plt.savefig(fig2_path, dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
print(f"  Saved: {fig2_path}")

# Figure 3: SIGMAR1 methylation preservation
fig, ax = plt.subplots(figsize=(10, 6))
meth_genes_ext = ['AHCY', 'MAT2A', 'MTHFR', 'MTR']
x = np.arange(len(meth_genes_ext))
width = 0.35

for i, gse_id in enumerate(gse_ids):
    info = datasets[gse_id]
    pairs = info['pairs']
    ctrl_vals = []
    ptsd_vals = []
    for m in meth_genes_ext:
        p = pairs[((pairs['Gene1'] == 'SIGMAR1') & (pairs['Gene2'] == m)) |
                  ((pairs['Gene1'] == m) & (pairs['Gene2'] == 'SIGMAR1'))]
        if not p.empty:
            ctrl_vals.append(p.iloc[0]['r_ctrl'])
            ptsd_vals.append(p.iloc[0]['r_ptsd'])
        else:
            ctrl_vals.append(0)
            ptsd_vals.append(0)

    offset = (i - 0.5) * width * 1.5
    bars_ctrl = ax.bar(x + offset - width / 2, ctrl_vals, width * 0.45,
                       label=f'{info["short"]} Control', color=colors[i],
                       alpha=0.6)
    bars_ptsd = ax.bar(x + offset + width / 2, ptsd_vals, width * 0.45,
                       label=f'{info["short"]} PTSD', color=colors[i],
                       alpha=0.9, hatch='//')

labels = [f'SIGMAR1-{m}' for m in meth_genes_ext]
ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=11)
ax.set_ylabel('Spearman r', fontsize=12)
ax.set_title('SIGMAR1-Methylation Pathway Preservation Across Cohorts',
             fontsize=13, fontweight='bold')
ax.legend(fontsize=8, ncol=2)
ax.axhline(y=0, color='gray', linestyle='--', alpha=0.3)

plt.tight_layout()
fig3_path = os.path.join(FIGURES_DIR, 'figure3_sigmar1_methylation_preservation.png')
plt.savefig(fig3_path, dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
print(f"  Saved: {fig3_path}")

# Figure 4: FDR-sig pairs count comparison
fig, ax = plt.subplots(figsize=(8, 5))
fdr_counts = [datasets[g]['n_fdr'] for g in gse_ids]
bars = ax.bar(range(len(names)), fdr_counts, color=[colors[0], colors[1]],
              alpha=0.85, edgecolor='black', width=0.6)
for i, c in enumerate(fdr_counts):
    ax.text(i, c + max(fdr_counts) * 0.02, f'{c:,}', ha='center',
            fontsize=12, fontweight='bold')
ax.set_xticks(range(len(names)))
ax.set_xticklabels(names, fontsize=11)
ax.set_ylabel('Number of FDR-Significant Pairs', fontsize=12)
ax.set_title('FDR-Significant Pair-Level Reorganization', fontsize=13,
             fontweight='bold')
plt.tight_layout()
fig4_path = os.path.join(FIGURES_DIR, 'figure4_fdr_pair_counts.png')
plt.savefig(fig4_path, dpi=300, bbox_inches='tight', facecolor='white')
plt.close()
print(f"  Saved: {fig4_path}")

print(f"\n{'='*70}")
print("POST-PROCESSING COMPLETE")
print(f"All figures saved to: {FIGURES_DIR}")
print(f"{'='*70}")
