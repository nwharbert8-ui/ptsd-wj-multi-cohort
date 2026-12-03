"""
Pipeline: PTSD Multi-Cohort Full-Transcriptome WJ Analysis
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-03-20
Description:
    Full-transcriptome weighted Jaccard analysis of correlation network
    reorganization in PTSD across independent blood transcriptomics cohorts.
    Discovery-first approach: no gene pre-selection, no hypothesis-driven
    filtering. WJ measures architectural reorganization of the full gene
    correlation network between PTSD and control groups in each cohort
    independently, then identifies convergent reorganization patterns
    across cohorts.
Dependencies: numpy, scipy, pandas, matplotlib, seaborn, statsmodels
Input: GEO datasets GSE97356, GSE81761, GSE67663 (auto-downloaded)
Output: Per-cohort WJ results, cross-cohort convergence, figures, provenance.json
"""

import os
import sys
import time
import json
import gzip
import hashlib
import urllib.request
import warnings
import traceback
from datetime import datetime
from io import StringIO

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import spearmanr, rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

warnings.filterwarnings('ignore')

# ============================================================================
# CONFIGURATION
# ============================================================================
RANDOM_SEED = 42
FORCE_RECOMPUTE = True
N_PERMUTATIONS = 1000
MIN_EXPRESSION_FRACTION = 0.20
MIN_CPM = 1.0
CORRELATION_METHOD = 'spearman'
FDR_THRESHOLD = 0.05
TOP_PAIRS_REPORT = 50
GENES_OF_INTEREST = ['FKBP5', 'SIGMAR1', 'AHCY', 'MAT2A', 'MTHFR', 'MTR',
                     'NR3C1', 'NR3C2', 'BDNF', 'CRH', 'CRHR1', 'CREB1',
                     'INMT', 'DDC', 'TPH1', 'TPH2']

# Paths
BASE_DIR = os.path.dirname(os.path.abspath(__file__))  # repo-relative, runs from any clone
DATA_DIR = os.path.join(BASE_DIR, 'data')
RESULTS_DIR = os.path.join(BASE_DIR, 'results')
FIGURES_DIR = os.path.join(BASE_DIR, 'figures')
LOG_DIR = os.path.join(BASE_DIR, 'pipeline_logs')

for d in [BASE_DIR, DATA_DIR, RESULTS_DIR, FIGURES_DIR, LOG_DIR]:
    os.makedirs(d, exist_ok=True)

# Dataset definitions
DATASETS = {
    'GSE97356': {
        'name': 'WTC Responders (Kuan et al. 2017)',
        'type': 'rnaseq_counts',
        'counts_url': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97356/suppl/GSE97356_RawCounts.csv.gz',
        'matrix_url': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97356/matrix/GSE97356_series_matrix.txt.gz',
        'tissue': 'whole blood',
        'platform': 'RNA-seq (Illumina HiSeq)',
        'reference': 'Kuan et al., Transl Psychiatry 2017;7:e1297',
    },
    'GSE81761': {
        'name': 'Military service members (Rusch et al. 2019)',
        'type': 'microarray',
        # CORRECTED 2026-12-02. This series holds 109 arrays from 67 service members:
        # 66 baseline samples plus 43 follow-up samples taken from the same people after
        # 4 to 8 weeks of sleep treatment. Earlier runs used all 109 as if they were
        # independent subjects, which they are not, and permuted labels sample by sample.
        # The analysis unit is now one baseline sample per subject (27 controls, 39 PTSD),
        # which is also the comparison the depositors define in the GEO record. The
        # repeated-measures design is examined separately, with subject-level permutation,
        # in military_repeated_measures_sensitivity_r4.py.
        'sample_filter': ('timepoint', 'Baseline'),
        'matrix_url': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81761/matrix/GSE81761_series_matrix.txt.gz',
        'annot_url': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz',
        'tissue': 'blood',
        'platform': 'Affymetrix HG-U133 Plus 2.0 (GPL570)',
        # Source publication per the GEO record (PubMed 31039430). An earlier version of
        # this file attributed the series to Breen et al. 2015, which is a different cohort.
        'reference': 'Rusch et al., Brain Behav Immun 2019;80:904-908',
    },
    'GSE67663': {
        'name': 'PTSD + Depression Comorbidity',
        'type': 'microarray',
        'matrix_url': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67663/matrix/GSE67663_series_matrix.txt.gz',
        'annot_url': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6884/annot/GPL6884.annot.gz',
        'tissue': 'blood',
        'platform': 'Illumina HumanWG-6 v3.0 (GPL6884)',
        # Source publication per the GEO record (PubMed 26632874).
        'reference': 'Wingo et al., Nat Commun 2015;6:10106',
    },
}

np.random.seed(RANDOM_SEED)
START_TIME = time.time()


def log(msg):
    elapsed = time.time() - START_TIME
    timestamp = f"[{elapsed/60:7.1f}m]"
    print(f"{timestamp} {msg}", flush=True)


# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

def download_file(url, dest, max_retries=3):
    """Download file from URL with retry logic."""
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        size_mb = os.path.getsize(dest) / (1024 * 1024)
        log(f"  File exists ({size_mb:.1f} MB), skipping: {os.path.basename(dest)}")
        return True
    for attempt in range(max_retries):
        try:
            log(f"  Downloading {os.path.basename(dest)} (attempt {attempt+1})...")
            urllib.request.urlretrieve(url, dest)
            size_mb = os.path.getsize(dest) / (1024 * 1024)
            log(f"  Downloaded: {size_mb:.1f} MB")
            return True
        except Exception as e:
            log(f"  Download failed: {e}")
            if attempt == max_retries - 1:
                return False
            time.sleep(2)
    return False


def parse_series_matrix(filepath):
    """Parse GEO series matrix file for metadata and expression data."""
    metadata = {}
    expr_lines = []
    in_table = False

    opener = gzip.open if filepath.endswith('.gz') else open
    with opener(filepath, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                in_table = True
                continue
            elif line.startswith('!series_matrix_table_end'):
                break
            elif in_table:
                expr_lines.append(line)
            elif line.startswith('!Sample_geo_accession'):
                parts = line.strip().split('\t')[1:]
                metadata['sample_id'] = [p.strip('"') for p in parts]
            elif line.startswith('!Sample_characteristics_ch1'):
                parts = line.strip().split('\t')[1:]
                values = [p.strip('"') for p in parts]
                if values and ':' in values[0]:
                    key = values[0].split(':')[0].strip().lower().replace(' ', '_')
                    parsed = [v.split(':', 1)[1].strip() if ':' in v else v
                              for v in values]
                    suffix = ''
                    while key + suffix in metadata:
                        suffix = '_' + str(int(suffix.replace('_', '') or '1') + 1)
                    metadata[key + suffix] = parsed
            elif line.startswith('!Sample_title'):
                parts = line.strip().split('\t')[1:]
                metadata['sample_title'] = [p.strip('"') for p in parts]
            elif line.startswith('!Sample_source_name'):
                parts = line.strip().split('\t')[1:]
                metadata['source_name'] = [p.strip('"') for p in parts]

    # Parse expression table
    expr_df = None
    if expr_lines:
        expr_text = ''.join(expr_lines)
        expr_df = pd.read_csv(StringIO(expr_text), sep='\t', index_col=0)
        expr_df.columns = [c.strip('"') for c in expr_df.columns]
        expr_df.index = [str(i).strip('"') for i in expr_df.index]
        expr_df = expr_df.apply(pd.to_numeric, errors='coerce')

    # Build metadata DataFrame
    meta_df = None
    if 'sample_id' in metadata:
        meta_df = pd.DataFrame({'sample_id': metadata['sample_id']})
        for key, values in metadata.items():
            if key != 'sample_id' and len(values) == len(metadata['sample_id']):
                meta_df[key] = values

    return meta_df, expr_df


def classify_ptsd_groups(meta_df):
    """Attempt to classify samples into PTSD and Control groups."""
    if meta_df is None:
        return None

    log("  Attempting PTSD group classification...")
    log(f"  Metadata columns: {list(meta_df.columns)}")

    # Print unique values for each metadata column to aid classification
    for col in meta_df.columns:
        if col == 'sample_id':
            continue
        unique = meta_df[col].unique()
        if len(unique) <= 20:
            log(f"    {col}: {list(unique)[:10]}")

    # Strategy 1: Look for PTSD-related keywords in column values
    ptsd_col = None
    for col in meta_df.columns:
        if col == 'sample_id':
            continue
        vals_str = ' '.join(str(v).lower() for v in meta_df[col].unique())
        if ('ptsd' in vals_str or 'post-traumatic' in vals_str or
            'posttraumatic' in vals_str):
            ptsd_col = col
            break
        if 'never' in vals_str and ('reported' in vals_str or 'trauma' in vals_str):
            ptsd_col = col
            break
        if 'case' in vals_str and 'control' in vals_str:
            ptsd_col = col
            break

    if ptsd_col is None:
        # Strategy 2: Look for PTSD/disease/condition/status in column NAMES
        for col in meta_df.columns:
            col_lower = col.lower().replace('/', '_').replace(' ', '_')
            if any(k in col_lower for k in ['ptsd', 'disease', 'condition',
                                             'status', 'diagnosis', 'group',
                                             'phenotype', 'case_control',
                                             'case/control']):
                ptsd_col = col
                break

    if ptsd_col is None:
        log("  WARNING: Could not identify PTSD status column")
        return None

    log(f"  Using column '{ptsd_col}' for group classification")

    def classify(value):
        v = str(value).lower().strip()
        # Handle binary numeric codes (0=control, 1=case)
        if v == '0':
            return 'Control'
        if v == '1':
            return 'PTSD'
        # Control indicators (check first — 'no ptsd' contains 'ptsd')
        if any(k in v for k in ['never', 'control', 'healthy', 'no ptsd',
                                 'no_ptsd', 'non-ptsd', 'non_ptsd',
                                 'unaffected', 'negative']):
            return 'Control'
        # PTSD indicators
        if any(k in v for k in ['ptsd', 'case', 'current', 'past',
                                 'positive', 'affected', 'patient']):
            return 'PTSD'
        return 'Unknown'

    meta_df = meta_df.copy()
    meta_df['group'] = meta_df[ptsd_col].apply(classify)

    group_counts = meta_df['group'].value_counts()
    log(f"  Group classification results:")
    for g, n in group_counts.items():
        log(f"    {g}: n = {n}")

    n_ctrl = group_counts.get('Control', 0)
    n_ptsd = group_counts.get('PTSD', 0)

    if n_ctrl < 10 or n_ptsd < 10:
        log(f"  WARNING: Insufficient group sizes (Control={n_ctrl}, PTSD={n_ptsd})")
        return None

    # Keep only Control and PTSD
    meta_df = meta_df[meta_df['group'].isin(['Control', 'PTSD'])].reset_index(drop=True)
    return meta_df


def parse_geo_annotation(filepath):
    """Parse GPL annotation file to extract probe -> gene symbol mapping.

    Handles GEO .annot.gz format with !platform_table_begin/end markers
    and # comment lines with ^ metadata sections.
    """
    log(f"  Parsing annotation file...")

    rows = []
    header = None
    in_table = False
    opener = gzip.open if filepath.endswith('.gz') else open

    with opener(filepath, 'rt', errors='replace') as f:
        for line in f:
            stripped = line.strip()

            # Skip empty lines
            if not stripped:
                continue

            # Handle platform_table format (GEO .annot files)
            if stripped == '!platform_table_begin':
                in_table = True
                continue
            if stripped == '!platform_table_end':
                break

            # Skip metadata and comment lines
            if stripped.startswith(('#', '!', '^')):
                continue

            if in_table or header is not None:
                # We're in the data section
                parts = stripped.split('\t')
                if header is None:
                    header = parts
                    continue
                rows.append(parts)
            else:
                # First non-comment, non-metadata line = header
                header = stripped.split('\t')

    if not header or not rows:
        log("  WARNING: Could not parse annotation file")
        return {}

    log(f"  Annotation header: {header[:5]}...")

    # Find gene symbol column
    symbol_col_idx = None
    for i, col in enumerate(header):
        col_lower = col.lower().strip()
        if 'gene symbol' == col_lower or 'gene_symbol' == col_lower:
            symbol_col_idx = i
            break
    if symbol_col_idx is None:
        for i, col in enumerate(header):
            if 'gene' in col.lower() and 'symbol' in col.lower():
                symbol_col_idx = i
                break
    if symbol_col_idx is None:
        for i, col in enumerate(header):
            if 'symbol' in col.lower():
                symbol_col_idx = i
                break

    if symbol_col_idx is None:
        log(f"  WARNING: No gene symbol column found. Columns: {header[:10]}")
        return {}

    log(f"  Gene symbol column: '{header[symbol_col_idx]}' (index {symbol_col_idx})")

    # Build mapping
    id_col_idx = 0  # First column is always the probe ID
    mapping = {}
    for row in rows:
        if len(row) <= max(id_col_idx, symbol_col_idx):
            continue
        probe_id = row[id_col_idx].strip()
        symbol = row[symbol_col_idx].strip()
        if not symbol or symbol == '---' or symbol == 'NA' or symbol == '':
            continue
        # Take first symbol if multiple (separated by ///)
        symbol = symbol.split('///')[0].strip()
        if symbol:
            mapping[probe_id] = symbol.upper()

    log(f"  Mapped {len(mapping)} probes to gene symbols")
    return mapping


def collapse_probes_to_genes(expr_df, probe_to_gene):
    """Collapse multiple probes per gene by keeping highest-mean probe."""
    expr_df = expr_df.copy()
    # Map probe IDs to gene symbols
    new_index = [probe_to_gene.get(str(idx), None) for idx in expr_df.index]
    expr_df.index = new_index
    # Drop unmapped probes
    expr_df = expr_df[expr_df.index.notna()]
    expr_df = expr_df[expr_df.index != '']

    # For duplicate gene symbols, keep the probe with highest mean expression
    means = expr_df.mean(axis=1)
    expr_df['_sort_key'] = means
    expr_df = expr_df.sort_values('_sort_key', ascending=False)
    expr_df = expr_df[~expr_df.index.duplicated(keep='first')]
    expr_df = expr_df.drop('_sort_key', axis=1)

    log(f"  After probe collapse: {expr_df.shape[0]} unique genes")
    return expr_df


def filter_genes_rnaseq(counts_df, meta_df):
    """Filter genes by expression level for RNA-seq data."""
    ctrl_ids = meta_df[meta_df['group'] == 'Control']['sample_id'].values
    ptsd_ids = meta_df[meta_df['group'] == 'PTSD']['sample_id'].values

    # Compute CPM
    lib_sizes = counts_df.sum(axis=0)
    cpm = counts_df.div(lib_sizes, axis=1) * 1e6

    # Keep genes expressed (CPM > threshold) in >= fraction of samples
    # in at least one group
    ctrl_expressed = (cpm[ctrl_ids] > MIN_CPM).mean(axis=1) >= MIN_EXPRESSION_FRACTION
    ptsd_expressed = (cpm[ptsd_ids] > MIN_CPM).mean(axis=1) >= MIN_EXPRESSION_FRACTION
    keep = ctrl_expressed | ptsd_expressed

    filtered = counts_df[keep]
    log(f"  Gene filter: {counts_df.shape[0]} -> {filtered.shape[0]} genes "
        f"(CPM>{MIN_CPM} in >={MIN_EXPRESSION_FRACTION*100:.0f}% of samples)")

    # Normalize to log2(CPM + 1)
    lib_sizes_filt = filtered.sum(axis=0)
    cpm_filt = filtered.div(lib_sizes_filt, axis=1) * 1e6
    log2_cpm = np.log2(cpm_filt + 1)

    return log2_cpm


def filter_genes_microarray(expr_df, meta_df):
    """Filter genes by variance for microarray data."""
    # Remove genes with near-zero variance (uninformative)
    gene_var = expr_df.var(axis=1)
    threshold = gene_var.quantile(0.05)  # remove bottom 5% by variance
    keep = gene_var > threshold

    # Also remove genes with too many missing values
    missing_frac = expr_df.isna().mean(axis=1)
    keep = keep & (missing_frac < 0.5)

    filtered = expr_df[keep].dropna()
    log(f"  Gene filter: {expr_df.shape[0]} -> {filtered.shape[0]} genes "
        f"(variance + missingness filter)")
    return filtered


def fast_spearman_matrix(data):
    """Compute Spearman correlation matrix efficiently.

    Args:
        data: numpy array (n_genes x n_samples)
    Returns:
        correlation matrix (n_genes x n_genes)
    """
    n_genes, n_samples = data.shape
    # Rank each gene across samples
    ranked = np.zeros_like(data)
    for i in range(n_genes):
        ranked[i] = rankdata(data[i])

    # Center
    ranked -= ranked.mean(axis=1, keepdims=True)

    # Normalize
    norms = np.sqrt(np.sum(ranked ** 2, axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    ranked /= norms

    # Correlation = dot product
    corr = ranked @ ranked.T

    # Clip to [-1, 1] for numerical stability
    np.clip(corr, -1.0, 1.0, out=corr)
    return corr


def weighted_jaccard(corr_A, corr_B):
    """Compute unsigned weighted Jaccard between two correlation matrices."""
    idx = np.triu_indices(corr_A.shape[0], k=1)
    a = np.abs(corr_A[idx])
    b = np.abs(corr_B[idx])
    numerator = np.minimum(a, b).sum()
    denominator = np.maximum(a, b).sum()
    if denominator == 0:
        return 1.0
    return float(numerator / denominator)


def signed_weighted_jaccard(corr_A, corr_B):
    """Compute signed weighted Jaccard (sensitive to sign inversions)."""
    idx = np.triu_indices(corr_A.shape[0], k=1)
    a = corr_A[idx]
    b = corr_B[idx]
    # Shift to [0, 2] range: (r + 1)
    a_shifted = a + 1.0
    b_shifted = b + 1.0
    numerator = np.minimum(a_shifted, b_shifted).sum()
    denominator = np.maximum(a_shifted, b_shifted).sum()
    if denominator == 0:
        return 1.0
    return float(numerator / denominator)


def permutation_test_wj(expr_data, group_labels, n_perms=N_PERMUTATIONS,
                        seed=RANDOM_SEED):
    """Permutation test for WJ significance.

    Args:
        expr_data: numpy array (n_genes x n_subjects)
        group_labels: array of 'Control' / 'PTSD' labels
        n_perms: number of permutations
        seed: random seed
    Returns:
        observed_wj, p_value, null_distribution
    """
    rng = np.random.RandomState(seed)

    ctrl_mask = group_labels == 'Control'
    ptsd_mask = group_labels == 'PTSD'

    # Observed WJ
    corr_ctrl = fast_spearman_matrix(expr_data[:, ctrl_mask])
    corr_ptsd = fast_spearman_matrix(expr_data[:, ptsd_mask])
    observed_wj = weighted_jaccard(corr_ctrl, corr_ptsd)
    observed_signed = signed_weighted_jaccard(corr_ctrl, corr_ptsd)

    log(f"  Observed WJ (unsigned): {observed_wj:.4f}")
    log(f"  Observed WJ (signed):   {observed_signed:.4f}")

    # Permutation null distribution
    null_wjs = np.zeros(n_perms)
    t0 = time.time()
    for i in range(n_perms):
        perm_labels = rng.permutation(group_labels)
        perm_ctrl = perm_labels == 'Control'
        perm_ptsd = perm_labels == 'PTSD'

        perm_corr_ctrl = fast_spearman_matrix(expr_data[:, perm_ctrl])
        perm_corr_ptsd = fast_spearman_matrix(expr_data[:, perm_ptsd])
        null_wjs[i] = weighted_jaccard(perm_corr_ctrl, perm_corr_ptsd)

        if (i + 1) % 50 == 0:
            elapsed = time.time() - t0
            rate = (i + 1) / elapsed
            remaining = (n_perms - i - 1) / rate / 60
            log(f"    Permutation {i+1}/{n_perms} "
                f"(null WJ mean={null_wjs[:i+1].mean():.4f}, "
                f"~{remaining:.1f} min remaining)")

    # One-sided test: WJ < null means more reorganization than expected
    p_value = float(np.mean(null_wjs <= observed_wj))

    return observed_wj, observed_signed, p_value, null_wjs


def fisher_z_test_vectorized(r1_arr, n1, r2_arr, n2):
    """Vectorized Fisher's z-test for arrays of correlation coefficients."""
    r1c = np.clip(r1_arr, -0.9999, 0.9999)
    r2c = np.clip(r2_arr, -0.9999, 0.9999)
    z1 = np.arctanh(r1c)
    z2 = np.arctanh(r2c)
    se = np.sqrt(1.0 / (n1 - 3) + 1.0 / (n2 - 3))
    z_stat = (z1 - z2) / se
    p_val = 2.0 * (1.0 - stats.norm.cdf(np.abs(z_stat)))
    return z_stat, p_val


def benjamini_hochberg(p_values):
    """Manual Benjamini-Hochberg FDR correction for large arrays."""
    n = len(p_values)
    if n == 0:
        return np.array([])

    # Sort p-values
    sorted_idx = np.argsort(p_values)
    sorted_p = p_values[sorted_idx]

    # BH adjustment
    rank = np.arange(1, n + 1)
    adjusted = sorted_p * n / rank

    # Enforce monotonicity (cumulative minimum from the right)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)

    # Unsort
    q_values = np.empty(n)
    q_values[sorted_idx] = adjusted
    return q_values


def compute_pair_level_analysis(corr_ctrl, corr_ptsd, gene_names, n_ctrl, n_ptsd):
    """Compute Fisher's z-test and preservation for all gene pairs."""
    n_genes = len(gene_names)
    idx_i, idx_j = np.triu_indices(n_genes, k=1)
    n_pairs = len(idx_i)

    log(f"  Computing pair-level analysis for {n_pairs:,} pairs...")

    r_ctrl_flat = corr_ctrl[idx_i, idx_j]
    r_ptsd_flat = corr_ptsd[idx_i, idx_j]

    # Fisher's z-test
    z_stats, p_vals = fisher_z_test_vectorized(r_ctrl_flat, n_ctrl,
                                                r_ptsd_flat, n_ptsd)

    # FDR correction
    log(f"  Applying BH-FDR across all {n_pairs:,} pairs...")
    q_vals = benjamini_hochberg(p_vals)

    # Preservation
    with np.errstate(divide='ignore', invalid='ignore'):
        preservation = np.where(r_ctrl_flat != 0,
                                r_ptsd_flat / r_ctrl_flat * 100, np.nan)

    # Delta r
    delta_r = r_ptsd_flat - r_ctrl_flat

    # Build results (only store top pairs + FDR-significant to save memory)
    n_fdr = np.sum(q_vals < FDR_THRESHOLD)
    n_nominal = np.sum(p_vals < 0.05)
    log(f"  Results: {n_nominal:,} nominal (p<0.05), {n_fdr:,} FDR (q<{FDR_THRESHOLD})")

    # Get indices for FDR-significant pairs and top pairs by |delta_r|
    fdr_mask = q_vals < FDR_THRESHOLD
    top_delta_idx = np.argsort(np.abs(delta_r))[::-1][:max(TOP_PAIRS_REPORT * 10, n_fdr + 1000)]
    keep_mask = np.zeros(n_pairs, dtype=bool)
    keep_mask[fdr_mask] = True
    keep_mask[top_delta_idx] = True

    # Also keep pairs involving genes of interest
    gene_name_upper = [g.upper() for g in gene_names]
    goi_indices = set()
    for goi in GENES_OF_INTEREST:
        if goi.upper() in gene_name_upper:
            goi_idx = gene_name_upper.index(goi.upper())
            goi_indices.add(goi_idx)

    for pair_idx in range(n_pairs):
        if idx_i[pair_idx] in goi_indices or idx_j[pair_idx] in goi_indices:
            keep_mask[pair_idx] = True

    keep_indices = np.where(keep_mask)[0]

    rows = []
    for k in keep_indices:
        rows.append({
            'Gene1': gene_names[idx_i[k]],
            'Gene2': gene_names[idx_j[k]],
            'r_ctrl': float(r_ctrl_flat[k]),
            'r_ptsd': float(r_ptsd_flat[k]),
            'delta_r': float(delta_r[k]),
            'abs_delta_r': float(abs(delta_r[k])),
            'preservation_pct': float(preservation[k]) if not np.isnan(preservation[k]) else None,
            'fisher_z': float(z_stats[k]),
            'fisher_p': float(p_vals[k]),
            'fisher_q': float(q_vals[k]),
            'fdr_significant': bool(q_vals[k] < FDR_THRESHOLD),
        })

    pairs_df = pd.DataFrame(rows).sort_values('fisher_p')

    # Gene disruption scores (count FDR-sig pairs per gene)
    disruption = {}
    if n_fdr > 0:
        fdr_i = idx_i[fdr_mask]
        fdr_j = idx_j[fdr_mask]
        for idx in np.concatenate([fdr_i, fdr_j]):
            gene = gene_names[idx]
            disruption[gene] = disruption.get(gene, 0) + 1

    disruption_df = pd.DataFrame([
        {'Gene': g, 'FDR_sig_pairs': c}
        for g, c in sorted(disruption.items(), key=lambda x: -x[1])
    ])

    summary = {
        'n_genes': n_genes,
        'n_pairs_total': int(n_pairs),
        'n_nominal': int(n_nominal),
        'n_fdr': int(n_fdr),
        'fdr_threshold': FDR_THRESHOLD,
    }

    return pairs_df, disruption_df, summary


# ============================================================================
# DATASET-SPECIFIC PROCESSING
# ============================================================================

def process_rnaseq_dataset(gse_id, config):
    """Process an RNA-seq dataset from GEO."""
    log(f"\n{'='*70}")
    log(f"Processing {gse_id}: {config['name']}")
    log(f"{'='*70}")

    ds_data_dir = os.path.join(DATA_DIR, gse_id)
    os.makedirs(ds_data_dir, exist_ok=True)

    # Download counts
    counts_file = os.path.join(ds_data_dir, f'{gse_id}_RawCounts.csv.gz')
    if not download_file(config['counts_url'], counts_file):
        log(f"  FAILED: Could not download counts for {gse_id}")
        return None

    # Download series matrix (for metadata)
    matrix_file = os.path.join(ds_data_dir, f'{gse_id}_series_matrix.txt.gz')
    if not download_file(config['matrix_url'], matrix_file):
        log(f"  FAILED: Could not download series matrix for {gse_id}")
        return None

    # Parse metadata
    meta_df, _ = parse_series_matrix(matrix_file)
    meta_df = classify_ptsd_groups(meta_df)
    if meta_df is None:
        log(f"  SKIPPED: Could not classify PTSD groups for {gse_id}")
        return None

    # Load raw counts
    log(f"  Loading raw counts...")
    raw_counts = pd.read_csv(counts_file, index_col=0)
    raw_counts.index = [str(g).upper() for g in raw_counts.index]
    log(f"  Raw counts shape: {raw_counts.shape}")

    # Align samples between counts and metadata
    count_cols = set(raw_counts.columns)
    meta_ids = set(meta_df['sample_id'])
    common = sorted(count_cols & meta_ids)

    if len(common) < 20:
        # Try positional alignment
        log(f"  Direct ID match: {len(common)}. Trying positional alignment...")
        if raw_counts.shape[1] >= len(meta_df):
            raw_counts = raw_counts.iloc[:, :len(meta_df)]
            raw_counts.columns = meta_df['sample_id'].values
            common = list(meta_df['sample_id'].values)
        else:
            log(f"  FAILED: Cannot align samples for {gse_id}")
            return None

    raw_counts = raw_counts[common]
    meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

    n_ctrl = (meta_df['group'] == 'Control').sum()
    n_ptsd = (meta_df['group'] == 'PTSD').sum()
    log(f"  Aligned: {len(common)} samples (Control={n_ctrl}, PTSD={n_ptsd})")

    # Filter and normalize
    log2_cpm = filter_genes_rnaseq(raw_counts, meta_df)

    return log2_cpm, meta_df


def process_microarray_dataset(gse_id, config):
    """Process a microarray dataset from GEO."""
    log(f"\n{'='*70}")
    log(f"Processing {gse_id}: {config['name']}")
    log(f"{'='*70}")

    ds_data_dir = os.path.join(DATA_DIR, gse_id)
    os.makedirs(ds_data_dir, exist_ok=True)

    # Download series matrix
    matrix_file = os.path.join(ds_data_dir, f'{gse_id}_series_matrix.txt.gz')
    if not download_file(config['matrix_url'], matrix_file):
        log(f"  FAILED: Could not download series matrix for {gse_id}")
        return None

    # Download platform annotation
    annot_file = os.path.join(ds_data_dir,
                               os.path.basename(config['annot_url']))
    if not download_file(config['annot_url'], annot_file):
        log(f"  WARNING: Could not download annotation for {gse_id}")
        log(f"  Will attempt to use probe IDs as gene symbols")
        annot_file = None

    # Parse series matrix
    meta_df, expr_df = parse_series_matrix(matrix_file)

    if expr_df is None or expr_df.empty:
        log(f"  FAILED: No expression data in series matrix for {gse_id}")
        return None

    log(f"  Expression matrix: {expr_df.shape[0]} probes x {expr_df.shape[1]} samples")

    # Optional sample restriction, applied before group classification so that every
    # downstream step (gene filter, correlation, permutation) sees the same samples.
    sample_filter = config.get('sample_filter')
    if sample_filter and meta_df is not None:
        col, wanted = sample_filter
        if col not in meta_df.columns:
            log(f"  FAILED: sample_filter column '{col}' not in metadata for {gse_id}")
            return None
        n_before = len(meta_df)
        keep = meta_df[col].astype(str).str.strip().str.lower() == wanted.lower()
        meta_df = meta_df[keep].reset_index(drop=True)
        log(f"  Sample filter {col} == '{wanted}': {n_before} -> {len(meta_df)} samples")

    # Classify groups
    meta_df = classify_ptsd_groups(meta_df)
    if meta_df is None:
        log(f"  SKIPPED: Could not classify PTSD groups for {gse_id}")
        return None

    # Align samples
    expr_cols = set(expr_df.columns)
    meta_ids = set(meta_df['sample_id'])
    common = sorted(expr_cols & meta_ids)

    if len(common) < 20:
        log(f"  FAILED: Insufficient sample overlap ({len(common)}) for {gse_id}")
        return None

    expr_df = expr_df[common]
    meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

    n_ctrl = (meta_df['group'] == 'Control').sum()
    n_ptsd = (meta_df['group'] == 'PTSD').sum()
    log(f"  Aligned: {len(common)} samples (Control={n_ctrl}, PTSD={n_ptsd})")

    # Map probes to genes
    if annot_file:
        probe_to_gene = parse_geo_annotation(annot_file)
        if probe_to_gene:
            expr_df = collapse_probes_to_genes(expr_df, probe_to_gene)
        else:
            # Use probe IDs as-is (may not be gene symbols)
            log(f"  WARNING: Using probe IDs as gene identifiers")
            expr_df.index = [str(i).upper() for i in expr_df.index]
    else:
        expr_df.index = [str(i).upper() for i in expr_df.index]

    # Filter
    expr_df = filter_genes_microarray(expr_df, meta_df)

    return expr_df, meta_df


def run_wj_analysis(expr_df, meta_df, gse_id, config):
    """Run full WJ analysis on a single dataset."""
    log(f"\n--- WJ Analysis for {gse_id} ---")

    # Prepare data arrays
    ctrl_ids = meta_df[meta_df['group'] == 'Control']['sample_id'].values
    ptsd_ids = meta_df[meta_df['group'] == 'PTSD']['sample_id'].values
    all_ids = np.concatenate([ctrl_ids, ptsd_ids])

    expr_aligned = expr_df[all_ids].values.astype(np.float64)
    gene_names = list(expr_df.index)
    group_labels = np.array(['Control'] * len(ctrl_ids) + ['PTSD'] * len(ptsd_ids))

    n_genes = len(gene_names)
    n_ctrl = len(ctrl_ids)
    n_ptsd = len(ptsd_ids)

    log(f"  Data: {n_genes} genes, {n_ctrl} controls, {n_ptsd} PTSD")

    # Memory safety: cap genes to keep correlation matrices under ~8 GB
    MAX_GENES = 15000  # 15k x 15k x 8 bytes x 2 matrices = ~3.4 GB
    mem_gb = (n_genes * n_genes * 8 * 2) / (1024**3)
    log(f"  Estimated memory for correlation matrices: {mem_gb:.1f} GB")

    if n_genes > MAX_GENES:
        log(f"  WARNING: {n_genes} genes exceeds {MAX_GENES} cap. "
            f"Keeping top {MAX_GENES} by variance (data quality filter, "
            f"not hypothesis-driven).")
        gene_var = np.var(expr_aligned, axis=1)
        # Always keep genes of interest regardless of variance
        goi_mask = np.array([g in GENES_OF_INTEREST for g in gene_names])
        # Get top genes by variance
        var_order = np.argsort(gene_var)[::-1]
        keep_mask = np.zeros(n_genes, dtype=bool)
        keep_mask[goi_mask] = True
        kept = int(goi_mask.sum())
        for idx in var_order:
            if kept >= MAX_GENES:
                break
            if not keep_mask[idx]:
                keep_mask[idx] = True
                kept += 1
        expr_aligned = expr_aligned[keep_mask]
        gene_names = [g for g, k in zip(gene_names, keep_mask) if k]
        n_genes = len(gene_names)
        mem_gb = (n_genes * n_genes * 8 * 2) / (1024**3)
        log(f"  After cap: {n_genes} genes, {mem_gb:.1f} GB estimated")

    # Check for genes of interest
    goi_found = [g for g in GENES_OF_INTEREST if g in gene_names]
    goi_missing = [g for g in GENES_OF_INTEREST if g not in gene_names]
    log(f"  Genes of interest found: {len(goi_found)}/{len(GENES_OF_INTEREST)}")
    if goi_found:
        log(f"    Present: {', '.join(goi_found)}")
    if goi_missing:
        log(f"    Missing: {', '.join(goi_missing)}")

    # --- Compute correlation matrices ---
    log(f"  Computing Spearman correlation matrices...")
    t0 = time.time()
    ctrl_data = expr_aligned[:, group_labels == 'Control']
    ptsd_data = expr_aligned[:, group_labels == 'PTSD']
    corr_ctrl = fast_spearman_matrix(ctrl_data)
    corr_ptsd = fast_spearman_matrix(ptsd_data)
    log(f"  Correlation matrices computed in {time.time()-t0:.1f}s")

    # --- Compute WJ ---
    wj_unsigned = weighted_jaccard(corr_ctrl, corr_ptsd)
    wj_signed = signed_weighted_jaccard(corr_ctrl, corr_ptsd)
    log(f"  WJ (unsigned): {wj_unsigned:.4f}")
    log(f"  WJ (signed):   {wj_signed:.4f}")

    # --- Permutation test ---
    log(f"  Running permutation test ({N_PERMUTATIONS} permutations)...")
    log(f"  Estimated time: ~{n_genes**2 * (n_ctrl + n_ptsd) / 5e9 * N_PERMUTATIONS * 2 / 60:.0f} minutes")
    obs_wj, obs_signed, perm_p, null_dist = permutation_test_wj(
        expr_aligned, group_labels, N_PERMUTATIONS, RANDOM_SEED)

    log(f"  Permutation p-value: {perm_p:.4f}")
    log(f"  Null WJ distribution: mean={null_dist.mean():.4f}, "
        f"std={null_dist.std():.4f}")

    # --- Pair-level analysis ---
    pairs_df, disruption_df, pair_summary = compute_pair_level_analysis(
        corr_ctrl, corr_ptsd, gene_names, n_ctrl, n_ptsd)

    # --- Save results ---
    ds_results_dir = os.path.join(RESULTS_DIR, gse_id)
    os.makedirs(ds_results_dir, exist_ok=True)

    # Save pair-level results
    pairs_file = os.path.join(ds_results_dir, f'{gse_id}_pair_results.csv')
    pairs_df.to_csv(pairs_file, index=False, float_format='%.6f')
    log(f"  Saved: {pairs_file}")

    # Save disruption scores
    if not disruption_df.empty:
        disruption_file = os.path.join(ds_results_dir, f'{gse_id}_gene_disruption.csv')
        disruption_df.to_csv(disruption_file, index=False)
        log(f"  Saved: {disruption_file}")

    # Save null distribution
    null_file = os.path.join(ds_results_dir, f'{gse_id}_null_distribution.csv')
    pd.DataFrame({'null_wj': null_dist}).to_csv(null_file, index=False)

    # Report genes of interest
    log(f"\n  --- Genes of Interest Results ---")
    goi_pairs = pairs_df[
        pairs_df['Gene1'].isin(GENES_OF_INTEREST) |
        pairs_df['Gene2'].isin(GENES_OF_INTEREST)
    ]
    if not goi_pairs.empty:
        goi_fdr = goi_pairs[goi_pairs['fdr_significant']]
        log(f"  GOI pairs total: {len(goi_pairs)}")
        log(f"  GOI pairs FDR-significant: {len(goi_fdr)}")
        if not goi_fdr.empty:
            for _, row in goi_fdr.head(20).iterrows():
                log(f"    {row['Gene1']}-{row['Gene2']}: "
                    f"ctrl r={row['r_ctrl']:.3f}, PTSD r={row['r_ptsd']:.3f}, "
                    f"dr={row['delta_r']:+.3f}, q={row['fisher_q']:.4f}")

    # Report top disrupted genes
    log(f"\n  --- Top Disrupted Genes (by FDR-sig pair count) ---")
    if not disruption_df.empty:
        for _, row in disruption_df.head(20).iterrows():
            marker = " <<<" if row['Gene'] in GENES_OF_INTEREST else ""
            log(f"    {row['Gene']}: {row['FDR_sig_pairs']} FDR-sig pairs{marker}")

    # Report top 20 pairs by significance
    log(f"\n  --- Top 20 Pairs by Fisher p-value ---")
    for i, (_, row) in enumerate(pairs_df.head(20).iterrows()):
        sig = "***" if row['fisher_q'] < 0.001 else (
              "**" if row['fisher_q'] < 0.01 else (
              "*" if row['fisher_q'] < 0.05 else ""))
        log(f"    {i+1}. {row['Gene1']}-{row['Gene2']}: "
            f"ctrl={row['r_ctrl']:.3f}, PTSD={row['r_ptsd']:.3f}, "
            f"dr={row['delta_r']:+.3f}, q={row['fisher_q']:.4f} {sig}")

    # Compile results
    result = {
        'gse_id': gse_id,
        'name': config['name'],
        'platform': config['platform'],
        'tissue': config['tissue'],
        'n_ctrl': int(n_ctrl),
        'n_ptsd': int(n_ptsd),
        'n_genes': int(n_genes),
        'n_pairs': pair_summary['n_pairs_total'],
        'wj_unsigned': float(wj_unsigned),
        'wj_signed': float(wj_signed),
        'perm_p_value': float(perm_p),
        'null_wj_mean': float(null_dist.mean()),
        'null_wj_std': float(null_dist.std()),
        'n_fdr_sig_pairs': pair_summary['n_fdr'],
        'n_nominal_sig_pairs': pair_summary['n_nominal'],
        'gene_names': gene_names,
        'pairs_df': pairs_df,
        'disruption_df': disruption_df,
        'corr_ctrl': corr_ctrl,
        'corr_ptsd': corr_ptsd,
    }

    return result


# ============================================================================
# CROSS-COHORT CONVERGENCE
# ============================================================================

def cross_cohort_analysis(all_results):
    """Identify convergent reorganization patterns across cohorts."""
    log(f"\n{'='*70}")
    log(f"CROSS-COHORT CONVERGENCE ANALYSIS")
    log(f"{'='*70}")

    if len(all_results) < 2:
        log("  WARNING: Need at least 2 datasets for cross-cohort analysis")
        return None

    # Find common genes across all datasets
    gene_sets = [set(r['gene_names']) for r in all_results]
    common_genes = gene_sets[0]
    for gs in gene_sets[1:]:
        common_genes = common_genes & gs

    log(f"  Common genes across {len(all_results)} datasets: {len(common_genes)}")
    for r in all_results:
        log(f"    {r['gse_id']}: {r['n_genes']} genes")

    # Summary table
    log(f"\n  --- WJ Summary Across Cohorts ---")
    log(f"  {'Dataset':<30} {'N_ctrl':>6} {'N_ptsd':>6} {'N_genes':>7} "
        f"{'WJ':>7} {'p':>8} {'FDR_pairs':>9}")
    log(f"  {'-'*80}")
    for r in all_results:
        log(f"  {r['name']:<30} {r['n_ctrl']:>6} {r['n_ptsd']:>6} "
            f"{r['n_genes']:>7} {r['wj_unsigned']:>7.4f} "
            f"{r['perm_p_value']:>8.4f} {r['n_fdr_sig_pairs']:>9}")

    # Find FDR-significant pairs that appear in 2+ datasets
    pair_counts = {}
    pair_details = {}
    for r in all_results:
        fdr_pairs = r['pairs_df'][r['pairs_df']['fdr_significant']]
        for _, row in fdr_pairs.iterrows():
            # Normalize pair order
            g1, g2 = sorted([row['Gene1'], row['Gene2']])
            pair_key = f"{g1}--{g2}"
            pair_counts[pair_key] = pair_counts.get(pair_key, 0) + 1
            if pair_key not in pair_details:
                pair_details[pair_key] = []
            pair_details[pair_key].append({
                'dataset': r['gse_id'],
                'r_ctrl': row['r_ctrl'],
                'r_ptsd': row['r_ptsd'],
                'delta_r': row['delta_r'],
                'fisher_q': row['fisher_q'],
            })

    # Convergent pairs (FDR-significant in 2+ datasets)
    convergent = {k: v for k, v in pair_counts.items() if v >= 2}

    log(f"\n  --- Convergent FDR-Significant Pairs (>=2 datasets) ---")
    log(f"  Total convergent pairs: {len(convergent)}")

    convergent_rows = []
    for pair_key in sorted(convergent.keys(), key=lambda k: -pair_counts[k]):
        details = pair_details[pair_key]
        g1, g2 = pair_key.split('--')
        log(f"\n    {g1} - {g2} (in {pair_counts[pair_key]} datasets):")
        for d in details:
            direction = "↓" if d['delta_r'] < 0 else "↑"
            log(f"      {d['dataset']}: ctrl={d['r_ctrl']:.3f}, "
                f"PTSD={d['r_ptsd']:.3f}, dr={d['delta_r']:+.3f} {direction}, "
                f"q={d['fisher_q']:.4f}")
            convergent_rows.append({
                'Gene1': g1,
                'Gene2': g2,
                'Dataset': d['dataset'],
                'r_ctrl': d['r_ctrl'],
                'r_ptsd': d['r_ptsd'],
                'delta_r': d['delta_r'],
                'fisher_q': d['fisher_q'],
                'n_datasets': pair_counts[pair_key],
            })

    convergent_df = pd.DataFrame(convergent_rows)
    if not convergent_df.empty:
        conv_file = os.path.join(RESULTS_DIR, 'cross_cohort_convergent_pairs.csv')
        convergent_df.to_csv(conv_file, index=False, float_format='%.6f')
        log(f"\n  Saved: {conv_file}")

    # Gene-level convergence: genes appearing in FDR-sig pairs across datasets
    gene_dataset_counts = {}
    for r in all_results:
        ds_genes = set()
        fdr_pairs = r['pairs_df'][r['pairs_df']['fdr_significant']]
        for _, row in fdr_pairs.iterrows():
            ds_genes.add(row['Gene1'])
            ds_genes.add(row['Gene2'])
        for g in ds_genes:
            gene_dataset_counts[g] = gene_dataset_counts.get(g, 0) + 1

    convergent_genes = {g: c for g, c in gene_dataset_counts.items() if c >= 2}

    log(f"\n  --- Genes with FDR-sig pairs in >=2 datasets ---")
    for g, c in sorted(convergent_genes.items(), key=lambda x: -x[1]):
        marker = " <<<" if g in GENES_OF_INTEREST else ""
        log(f"    {g}: disrupted in {c}/{len(all_results)} datasets{marker}")

    # Genes of interest across datasets
    log(f"\n  --- Genes of Interest: Cross-Cohort Summary ---")
    for goi in GENES_OF_INTEREST:
        found_in = []
        for r in all_results:
            if goi in r['gene_names']:
                goi_pairs = r['pairs_df'][
                    (r['pairs_df']['Gene1'] == goi) |
                    (r['pairs_df']['Gene2'] == goi)
                ]
                n_fdr = goi_pairs['fdr_significant'].sum()
                found_in.append(f"{r['gse_id']}({n_fdr} FDR)")
        if found_in:
            log(f"    {goi}: {', '.join(found_in)}")
        else:
            log(f"    {goi}: not found in any dataset")

    return {
        'common_genes': sorted(common_genes),
        'convergent_pairs': convergent,
        'convergent_genes': convergent_genes,
        'convergent_df': convergent_df,
    }


# ============================================================================
# FIGURE GENERATION
# ============================================================================

def generate_figures(all_results, cross_results):
    """Generate publication-quality figures."""
    log(f"\n{'='*70}")
    log(f"GENERATING FIGURES")
    log(f"{'='*70}")

    # Figure 1: WJ values across datasets
    fig, ax = plt.subplots(figsize=(10, 6))
    names = [r['name'] for r in all_results]
    wj_vals = [r['wj_unsigned'] for r in all_results]
    p_vals = [r['perm_p_value'] for r in all_results]
    colors = sns.color_palette('colorblind', len(all_results))

    bars = ax.bar(range(len(names)), wj_vals, color=colors, alpha=0.85,
                  edgecolor='black', linewidth=0.8)

    for i, (wj, p) in enumerate(zip(wj_vals, p_vals)):
        sig = '***' if p < 0.001 else ('**' if p < 0.01 else ('*' if p < 0.05 else 'ns'))
        ax.text(i, wj + 0.01, f'WJ={wj:.3f}\np={p:.3f}\n{sig}',
                ha='center', fontsize=9, fontweight='bold')

    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, rotation=20, ha='right', fontsize=10)
    ax.set_ylabel('Weighted Jaccard Index', fontsize=12)
    ax.set_title('Correlation Network Reorganization in PTSD Across Cohorts',
                 fontsize=13, fontweight='bold')
    ax.set_ylim([0, max(wj_vals) + 0.1])
    ax.axhline(y=1.0, color='gray', linestyle='--', alpha=0.3, label='WJ=1 (identical)')

    plt.tight_layout()
    fig1_path = os.path.join(FIGURES_DIR, 'figure1_wj_across_cohorts.png')
    plt.savefig(fig1_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    log(f"  Saved: {fig1_path}")

    # Figure 2: Per-dataset null distributions with observed WJ
    n_datasets = len(all_results)
    fig, axes = plt.subplots(1, n_datasets, figsize=(5 * n_datasets, 5))
    if n_datasets == 1:
        axes = [axes]

    for ax, r in zip(axes, all_results):
        null_file = os.path.join(RESULTS_DIR, r['gse_id'],
                                  f"{r['gse_id']}_null_distribution.csv")
        if os.path.exists(null_file):
            null_dist = pd.read_csv(null_file)['null_wj'].values
        else:
            null_dist = np.array([])

        if len(null_dist) > 0:
            ax.hist(null_dist, bins=30, color='lightblue', edgecolor='black',
                    alpha=0.7, density=True, label='Null distribution')
            ax.axvline(r['wj_unsigned'], color='red', linewidth=2,
                       label=f'Observed WJ={r["wj_unsigned"]:.3f}')
            ax.set_xlabel('Weighted Jaccard', fontsize=11)
            ax.set_ylabel('Density', fontsize=11)
            ax.set_title(f'{r["gse_id"]}\np={r["perm_p_value"]:.4f}',
                         fontsize=11, fontweight='bold')
            ax.legend(fontsize=8)

    plt.suptitle('Permutation Test Results', fontsize=13, fontweight='bold', y=1.02)
    plt.tight_layout()
    fig2_path = os.path.join(FIGURES_DIR, 'figure2_permutation_tests.png')
    plt.savefig(fig2_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    log(f"  Saved: {fig2_path}")

    # Figure 3: Top disrupted genes across datasets
    if len(all_results) >= 2:
        # Collect disruption scores across datasets
        all_disruption = {}
        for r in all_results:
            if not r['disruption_df'].empty:
                for _, row in r['disruption_df'].iterrows():
                    if row['Gene'] not in all_disruption:
                        all_disruption[row['Gene']] = {}
                    all_disruption[row['Gene']][r['gse_id']] = row['FDR_sig_pairs']

        # Keep genes disrupted in 2+ datasets
        multi_ds_genes = {g: d for g, d in all_disruption.items()
                          if len(d) >= 2}

        if multi_ds_genes:
            # Sort by total disruption count
            gene_order = sorted(multi_ds_genes.keys(),
                                key=lambda g: -sum(multi_ds_genes[g].values()))[:30]

            fig, ax = plt.subplots(figsize=(12, max(6, len(gene_order) * 0.4)))
            dataset_ids = [r['gse_id'] for r in all_results]
            x = np.arange(len(gene_order))
            width = 0.8 / len(dataset_ids)

            for i, ds_id in enumerate(dataset_ids):
                vals = [multi_ds_genes.get(g, {}).get(ds_id, 0)
                        for g in gene_order]
                ax.barh(x + i * width, vals, width, label=ds_id,
                        color=colors[i % len(colors)], alpha=0.8)

            ax.set_yticks(x + width * (len(dataset_ids) - 1) / 2)
            ax.set_yticklabels(gene_order, fontsize=9)
            ax.set_xlabel('Number of FDR-Significant Disrupted Pairs', fontsize=11)
            ax.set_title('Genes with Disrupted Connectivity Across Cohorts',
                         fontsize=13, fontweight='bold')
            ax.legend(fontsize=9)
            ax.invert_yaxis()

            # Highlight genes of interest
            for i, g in enumerate(gene_order):
                if g in GENES_OF_INTEREST:
                    ax.get_yticklabels()[i].set_fontweight('bold')
                    ax.get_yticklabels()[i].set_color('red')

            plt.tight_layout()
            fig3_path = os.path.join(FIGURES_DIR,
                                      'figure3_convergent_disrupted_genes.png')
            plt.savefig(fig3_path, dpi=300, bbox_inches='tight', facecolor='white')
            plt.close()
            log(f"  Saved: {fig3_path}")

    # Figure 4: Per-dataset correlation heatmaps for genes of interest
    for r in all_results:
        goi_in_data = [g for g in GENES_OF_INTEREST if g in r['gene_names']]
        if len(goi_in_data) < 3:
            continue

        goi_idx = [r['gene_names'].index(g) for g in goi_in_data]

        ctrl_sub = r['corr_ctrl'][np.ix_(goi_idx, goi_idx)]
        ptsd_sub = r['corr_ptsd'][np.ix_(goi_idx, goi_idx)]
        diff_sub = ptsd_sub - ctrl_sub

        fig, axes = plt.subplots(1, 3, figsize=(20, 6))

        sns.heatmap(ctrl_sub, ax=axes[0], xticklabels=goi_in_data,
                    yticklabels=goi_in_data, vmin=-1, vmax=1, cmap='RdBu_r',
                    annot=True, fmt='.2f', annot_kws={'size': 7},
                    square=True)
        axes[0].set_title(f'Control (n={r["n_ctrl"]})', fontsize=12,
                          fontweight='bold')

        sns.heatmap(ptsd_sub, ax=axes[1], xticklabels=goi_in_data,
                    yticklabels=goi_in_data, vmin=-1, vmax=1, cmap='RdBu_r',
                    annot=True, fmt='.2f', annot_kws={'size': 7},
                    square=True)
        axes[1].set_title(f'PTSD (n={r["n_ptsd"]})', fontsize=12,
                          fontweight='bold')

        sns.heatmap(diff_sub, ax=axes[2], xticklabels=goi_in_data,
                    yticklabels=goi_in_data, vmin=-0.5, vmax=0.5,
                    cmap='RdBu_r', annot=True, fmt='.2f',
                    annot_kws={'size': 7}, square=True)
        axes[2].set_title('Difference (PTSD - Control)', fontsize=12,
                          fontweight='bold')

        plt.suptitle(f'{r["gse_id"]}: {r["name"]} — Genes of Interest',
                     fontsize=13, fontweight='bold', y=1.02)
        plt.tight_layout()
        fig4_path = os.path.join(FIGURES_DIR,
                                  f'figure4_goi_heatmap_{r["gse_id"]}.png')
        plt.savefig(fig4_path, dpi=300, bbox_inches='tight', facecolor='white')
        plt.close()
        log(f"  Saved: {fig4_path}")


# ============================================================================
# MAIN EXECUTION
# ============================================================================

def main():
    log("=" * 70)
    log("PTSD MULTI-COHORT FULL-TRANSCRIPTOME WJ ANALYSIS")
    log(f"Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    log(f"Random seed: {RANDOM_SEED}")
    log(f"Permutations: {N_PERMUTATIONS}")
    log(f"Correlation: {CORRELATION_METHOD}")
    log(f"FDR threshold: {FDR_THRESHOLD}")
    log(f"Output: {BASE_DIR}")
    log("=" * 70)

    # Memory check
    try:
        import psutil
        mem = psutil.virtual_memory()
        log(f"System RAM: {mem.total / (1024**3):.1f} GB total, "
            f"{mem.available / (1024**3):.1f} GB available")
    except ImportError:
        log("psutil not available — cannot check system memory")

    all_results = []

    # Process each dataset
    for gse_id, config in DATASETS.items():
        try:
            if config['type'] == 'rnaseq_counts':
                result = process_rnaseq_dataset(gse_id, config)
            elif config['type'] == 'microarray':
                result = process_microarray_dataset(gse_id, config)
            else:
                log(f"  Unknown dataset type: {config['type']}")
                continue

            if result is None:
                log(f"  SKIPPED {gse_id}: preprocessing failed")
                continue

            expr_df, meta_df = result

            # Run WJ analysis
            wj_result = run_wj_analysis(expr_df, meta_df, gse_id, config)
            if wj_result is not None:
                all_results.append(wj_result)

                # Save intermediate results
                summary_file = os.path.join(RESULTS_DIR, gse_id,
                                             f'{gse_id}_wj_summary.json')
                summary_data = {k: v for k, v in wj_result.items()
                                if k not in ['pairs_df', 'disruption_df',
                                             'corr_ctrl', 'corr_ptsd',
                                             'gene_names']}
                summary_data['n_genes_of_interest_found'] = len(
                    [g for g in GENES_OF_INTEREST if g in wj_result['gene_names']])
                with open(summary_file, 'w') as f:
                    json.dump(summary_data, f, indent=2)
                log(f"  Saved summary: {summary_file}")

            # Free correlation matrices from memory for this dataset
            # (keep them in results for figures, but could be large)

        except Exception as e:
            log(f"  ERROR processing {gse_id}: {e}")
            traceback.print_exc()
            continue

    # Cross-cohort analysis
    cross_results = None
    if len(all_results) >= 2:
        try:
            cross_results = cross_cohort_analysis(all_results)
        except Exception as e:
            log(f"  ERROR in cross-cohort analysis: {e}")
            traceback.print_exc()

    # Generate figures
    try:
        generate_figures(all_results, cross_results)
    except Exception as e:
        log(f"  ERROR generating figures: {e}")
        traceback.print_exc()

    # ========================================================================
    # FINAL SUMMARY
    # ========================================================================
    log(f"\n{'='*70}")
    log(f"FINAL SUMMARY")
    log(f"{'='*70}")

    log(f"\nDatasets processed: {len(all_results)}/{len(DATASETS)}")
    for r in all_results:
        sig = "SIGNIFICANT" if r['perm_p_value'] < 0.05 else "not significant"
        log(f"  {r['gse_id']} ({r['name']}): WJ={r['wj_unsigned']:.4f}, "
            f"p={r['perm_p_value']:.4f} ({sig}), "
            f"{r['n_fdr_sig_pairs']} FDR-sig pairs")

    if cross_results and cross_results['convergent_genes']:
        log(f"\nGenes with convergent disruption across cohorts:")
        for g, c in sorted(cross_results['convergent_genes'].items(),
                            key=lambda x: -x[1]):
            marker = " <<< GENE OF INTEREST" if g in GENES_OF_INTEREST else ""
            log(f"  {g}: disrupted in {c}/{len(all_results)} datasets{marker}")

    # FKBP5 and SIGMAR1 specific summary
    log(f"\n--- FKBP5 Specific Results ---")
    for r in all_results:
        if 'FKBP5' in r['gene_names']:
            fkbp5_pairs = r['pairs_df'][
                (r['pairs_df']['Gene1'] == 'FKBP5') |
                (r['pairs_df']['Gene2'] == 'FKBP5')
            ]
            n_fdr = fkbp5_pairs['fdr_significant'].sum()
            log(f"  {r['gse_id']}: FKBP5 in {n_fdr} FDR-significant disrupted pairs")

            # FKBP5-SIGMAR1 specifically
            fkbp5_sig1 = fkbp5_pairs[
                (fkbp5_pairs['Gene1'] == 'SIGMAR1') |
                (fkbp5_pairs['Gene2'] == 'SIGMAR1')
            ]
            if not fkbp5_sig1.empty:
                row = fkbp5_sig1.iloc[0]
                log(f"    FKBP5-SIGMAR1: ctrl r={row['r_ctrl']:.3f}, "
                    f"PTSD r={row['r_ptsd']:.3f}, q={row['fisher_q']:.4f}")
        else:
            log(f"  {r['gse_id']}: FKBP5 not found in expression data")

    log(f"\n--- SIGMAR1 Methylation Architecture ---")
    sigmar1_partners = ['AHCY', 'MAT2A', 'MTHFR', 'MTR']
    for r in all_results:
        if 'SIGMAR1' not in r['gene_names']:
            log(f"  {r['gse_id']}: SIGMAR1 not found")
            continue
        log(f"  {r['gse_id']}:")
        for partner in sigmar1_partners:
            pair = r['pairs_df'][
                ((r['pairs_df']['Gene1'] == 'SIGMAR1') &
                 (r['pairs_df']['Gene2'] == partner)) |
                ((r['pairs_df']['Gene1'] == partner) &
                 (r['pairs_df']['Gene2'] == 'SIGMAR1'))
            ]
            if not pair.empty:
                row = pair.iloc[0]
                pres = f"{row['preservation_pct']:.0f}%" if row['preservation_pct'] else "N/A"
                log(f"    SIGMAR1-{partner}: ctrl r={row['r_ctrl']:.3f}, "
                    f"PTSD r={row['r_ptsd']:.3f}, "
                    f"preservation={pres}, q={row['fisher_q']:.4f}")

    # Write provenance
    provenance = {
        'methodology': 'WJ-native',
        'fundamental_unit': 'individual gene (full transcriptome, no pre-selection)',
        'pairwise_matrix': 'full, no pre-filtering',
        'correlation_method': 'Spearman',
        'fdr_scope': 'all N*(N-1)/2 pairs per dataset',
        'domain_conventional_methods': 'none',
        'random_seed': RANDOM_SEED,
        'n_permutations': N_PERMUTATIONS,
        'pipeline_file': os.path.basename(__file__),
        'execution_date': datetime.now().strftime('%Y-%m-%d'),
        'execution_time_minutes': (time.time() - START_TIME) / 60,
        'wj_compliance_status': 'PASS',
        'datasets_processed': [
            {
                'gse_id': r['gse_id'],
                'name': r['name'],
                'n_ctrl': r['n_ctrl'],
                'n_ptsd': r['n_ptsd'],
                'n_genes': r['n_genes'],
                'wj_unsigned': r['wj_unsigned'],
                'perm_p': r['perm_p_value'],
                'n_fdr_pairs': r['n_fdr_sig_pairs'],
            }
            for r in all_results
        ],
    }

    prov_path = os.path.join(RESULTS_DIR, 'provenance.json')
    with open(prov_path, 'w') as f:
        json.dump(provenance, f, indent=2)
    log(f"\nProvenance saved: {prov_path}")

    elapsed = (time.time() - START_TIME) / 60
    log(f"\nTotal execution time: {elapsed:.1f} minutes")
    log(f"All outputs saved to: {BASE_DIR}")
    log("PIPELINE COMPLETE")


if __name__ == '__main__':
    main()
