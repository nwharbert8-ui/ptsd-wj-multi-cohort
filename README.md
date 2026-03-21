# PTSD Multi-Cohort Full-Transcriptome WJ Analysis

**SIGMAR1-methylation co-expression architecture is preserved across independent PTSD blood transcriptomes despite network reorganization**

Drake H. Harbert | Inner Architecture LLC | ORCID: 0009-0007-7740-3616

## Key Findings

SIGMAR1-methylation co-expression is **preserved** (103-148%) across three independent PTSD cohorts while FKBP5 disconnection does not survive transcriptome-wide FDR correction.

| Cohort | N | Platform | Genes | WJ | Perm p |
|--------|---|----------|-------|----|--------|
| WTC Responders (GSE97356) | 324 | RNA-seq | 13,980 | 0.854 | 0.250 |
| Military PTSD (GSE81761) | 109 | Affymetrix | 15,000 | 0.733 | 0.078 |
| PTSD+Depression (GSE67663) | 184 | Illumina | 8,557 | 0.544 | 0.084 |

### SIGMAR1-Methylation Preservation

| Pair | WTC | Military | PTSD+Dep |
|------|-----|----------|----------|
| SIGMAR1-AHCY | 103% | 148% | 112% |
| SIGMAR1-MAT2A | 114% | 127% | 104% |

### Sign-Inversion Partitioning

65-75% of transcriptomic reorganization reflects correlation sign inversions (active reprogramming) rather than magnitude loss (degradation).

### FKBP5 Scope-Dependence

Previous 20-gene analyses found 4 FDR-significant FKBP5 pairs across 190 tests. Full-transcriptome analysis finds 0-2 FDR-significant pairs across 36-98 million tests. The finding is scope-dependent.

## Data Sources

- **GSE97356:** WTC Responders, RNA-seq (Kuan et al., Transl Psychiatry 2017)
- **GSE81761:** Military PTSD, Affymetrix microarray
- **GSE67663:** PTSD + Depression, Illumina microarray
- All publicly available from [GEO](https://www.ncbi.nlm.nih.gov/geo/)

## Pipeline Files

| File | Description |
|------|-------------|
| `ptsd_wj_multi_cohort_pipeline.py` | Primary analysis: download, normalize, WJ, permutation testing, pair-level analysis |
| `run_gse67663_only.py` | GSE67663 standalone (run after fixing classifier for binary labels) |
| `ptsd_wj_robustness.py` | Robustness suite: Pearson comparison, preservation rank test, cell-type deconvolution, bootstrap CI |
| `ptsd_wj_fix_all_gaps.py` | Effect sizes, batch effects, sex distribution, binary Jaccard, signed/unsigned partitioning |
| `ptsd_wj_postprocess.py` | Cross-cohort convergence analysis and figure generation |

## Reproduction

```bash
pip install numpy scipy pandas matplotlib seaborn statsmodels

# Run primary analysis (downloads data automatically, ~6 hours for permutations)
python ptsd_wj_multi_cohort_pipeline.py

# Run GSE67663 separately (classifier fix for binary labels)
python run_gse67663_only.py

# Run robustness suite
python ptsd_wj_robustness.py
python ptsd_wj_fix_all_gaps.py
```

All pipelines use `RANDOM_SEED = 42` and `FORCE_RECOMPUTE = True`.

## License

MIT
