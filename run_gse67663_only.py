"""
Run GSE67663 only — GSE97356 and GSE81761 already have results.
Then rerun cross-cohort analysis with all 3 datasets.
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-03-20
"""
import os
import sys
import time
import json
import gzip
import urllib.request
import warnings
import traceback
from datetime import datetime
from io import StringIO

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings('ignore')

# Import functions from main pipeline
sys.path.insert(0, r'G:\My Drive\inner_architecture_research\PTSD_WJ_multi_cohort')
from ptsd_wj_multi_cohort_pipeline import (
    download_file, parse_series_matrix, classify_ptsd_groups,
    parse_geo_annotation, collapse_probes_to_genes,
    filter_genes_microarray, run_wj_analysis, log,
    RESULTS_DIR, FIGURES_DIR, DATA_DIR, BASE_DIR,
    GENES_OF_INTEREST, FDR_THRESHOLD, RANDOM_SEED, N_PERMUTATIONS,
    START_TIME
)

# Reimport START_TIME for this script
import ptsd_wj_multi_cohort_pipeline as pipeline
pipeline.START_TIME = time.time()

np.random.seed(RANDOM_SEED)

GSE67663_CONFIG = {
    'name': 'PTSD + Depression Comorbidity',
    'type': 'microarray',
    'matrix_url': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67663/matrix/GSE67663_series_matrix.txt.gz',
    'annot_url': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6884/annot/GPL6884.annot.gz',
    'tissue': 'blood',
    'platform': 'Illumina HumanWG-6 v3.0 (GPL6884)',
    'reference': 'Breen et al., 2015',
}

print("=" * 70)
print("RUNNING GSE67663 ONLY")
print("=" * 70)

gse_id = 'GSE67663'
config = GSE67663_CONFIG

ds_data_dir = os.path.join(DATA_DIR, gse_id)
os.makedirs(ds_data_dir, exist_ok=True)

# Download
matrix_file = os.path.join(ds_data_dir, f'{gse_id}_series_matrix.txt.gz')
download_file(config['matrix_url'], matrix_file)

annot_file = os.path.join(ds_data_dir, 'GPL6884.annot.gz')
download_file(config['annot_url'], annot_file)

# Parse
meta_df, expr_df = parse_series_matrix(matrix_file)
print(f"Expression: {expr_df.shape[0]} probes x {expr_df.shape[1]} samples")

# Classify groups
meta_df = classify_ptsd_groups(meta_df)
if meta_df is None:
    print("FAILED: Could not classify groups")
    sys.exit(1)

# Align samples
expr_cols = set(expr_df.columns)
meta_ids = set(meta_df['sample_id'])
common = sorted(expr_cols & meta_ids)
print(f"Sample overlap: {len(common)}")

expr_df = expr_df[common]
meta_df = meta_df[meta_df['sample_id'].isin(common)].reset_index(drop=True)

n_ctrl = (meta_df['group'] == 'Control').sum()
n_ptsd = (meta_df['group'] == 'PTSD').sum()
print(f"Aligned: {len(common)} samples (Control={n_ctrl}, PTSD={n_ptsd})")

# Map probes to genes
probe_to_gene = parse_geo_annotation(annot_file)
if probe_to_gene:
    expr_df = collapse_probes_to_genes(expr_df, probe_to_gene)
else:
    print("WARNING: No probe mapping, using probe IDs")
    expr_df.index = [str(i).upper() for i in expr_df.index]

# Filter
expr_df = filter_genes_microarray(expr_df, meta_df)

# Run WJ analysis
result = run_wj_analysis(expr_df, meta_df, gse_id, config)

if result is not None:
    # Save summary
    ds_results_dir = os.path.join(RESULTS_DIR, gse_id)
    os.makedirs(ds_results_dir, exist_ok=True)
    summary_data = {k: v for k, v in result.items()
                    if k not in ['pairs_df', 'disruption_df',
                                 'corr_ctrl', 'corr_ptsd', 'gene_names']}
    summary_file = os.path.join(ds_results_dir, f'{gse_id}_wj_summary.json')
    with open(summary_file, 'w') as f:
        json.dump(summary_data, f, indent=2)
    print(f"\nSaved summary: {summary_file}")
    print(f"\nGSE67663 COMPLETE: WJ={result['wj_unsigned']:.4f}, "
          f"p={result['perm_p_value']:.4f}, "
          f"FDR pairs={result['n_fdr_sig_pairs']}")
else:
    print("FAILED: WJ analysis returned None")

elapsed = (time.time() - pipeline.START_TIME) / 60
print(f"\nTotal time: {elapsed:.1f} minutes")
