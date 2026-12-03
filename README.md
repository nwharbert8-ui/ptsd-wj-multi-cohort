# Magnitude-driven, direction-preserving blood co-expression reorganization in PTSD

Analysis code for the manuscript submitted to *Journal of Psychiatric Research*
(JPSYCHIATRRES-D-26-01063).

**Author:** Drake H. Harbert, Inner Architecture LLC, Canton, OH
**ORCID:** [0009-0007-7740-3616](https://orcid.org/0009-0007-7740-3616)

## Correction notice, 2 December 2026 (release v2.0.2)

Releases up to and including `v2.0.1` analyzed the military cohort (GSE81761) incorrectly.
That series holds **109 arrays from 67 service members**: 66 baseline samples and 43
follow-up samples taken from the same people after 4 to 8 weeks of sleep treatment
(Rusch et al., 2019). Earlier releases treated the 109 arrays as 109 independent
participants and permuted diagnostic labels array by array. Repeated samples from one
person are not independent, so that null was not valid. Earlier releases also attributed
the series to the wrong publication.

From `v2.0.2` the military cohort is analyzed on **one baseline sample per subject
(27 controls, 39 PTSD)**, and every military-cohort result was recomputed. A sensitivity
analysis uses all 109 arrays with labels permuted by subject. The World Trade Center and
comorbid cohorts hold one sample per participant and are unchanged.

What moved in the military cohort:

| Quantity | v2.0.1 (109 arrays) | v2.0.2 (66 baseline samples) |
|---|---|---|
| Weighted Jaccard index, permutation p | 0.733, p = 0.078 | 0.664, p = 0.046 |
| Sign-flip rate at min abs r of 0.2, against null | 0.87% vs 0.24%, p = 0.006 | 2.47% vs 1.08%, p = 0.008 |
| Same test under the published lineage panel | p = 0.062 | p = 0.117 |
| Same test under the study-assembled panel | p = 0.067 | p = 0.095 |
| Adjusted configurations still significant | 7 of 12 | 4 of 12 |
| Cell-type-adjusted weighted Jaccard index | 0.614 | 0.563 |

The direction of the main reading is unchanged. Do not use `v2.0.1` or earlier for the
military cohort.

## What the analysis does

Co-expression change has two modes that carry different biological meaning. **Magnitude
change** is a strengthening or weakening of a correlation without reversal. **Sign
inversion** is a reversal of correlation direction. This code separates the two across
three independent PTSD blood cohorts, measures direction directly against a
within-condition permutation null instead of a 50% chance rate, and examines how far
leukocyte composition accounts for what is found.

Headline result: the co-expression difference is predominantly magnitude change in all
three cohorts. The weighted Jaccard index does not differ from its permutation null in two
cohorts and is nominally lower in the military cohort (p = 0.046, uncorrected for three
cohorts). Among correlations with minimum absolute r of 0.2 or more, at least 97.5% keep
their sign in every cohort. Sign inversion exceeds the null only in the military cohort
(p = 0.008). That excess is not significant under two independently constructed leukocyte
panels (p = 0.065 to 0.12 across magnitude strata), and the attenuation depends on the CD4
T-cell score. It remains significant when 1, 2 or 5 principal components are removed and
disappears when 10 are. It is consistent with leukocyte composition under marker-based
adjustment and is not resolved.

## Data

Downloaded automatically from the Gene Expression Omnibus on first run.

| Accession | Cohort | n analyzed | Platform | Source publication |
|---|---|---|---|---|
| GSE97356 | World Trade Center responders | 324 | whole-blood RNA-seq | Kuan et al., 2017, 2021 |
| GSE81761 | Military service members | 66 baseline samples (of 109 arrays, 67 subjects) | Affymetrix HG-U133 Plus 2.0 | Rusch et al., 2019 |
| GSE67663 | Civilians, comorbid PTSD and depression | 184 | Illumina | Wingo et al., 2015 |

The leukocyte lineage panel used for the primary cell-type adjustment comes from the
Human Protein Atlas Blood Atlas (Uhlen et al., 2019, *Science* 366:eaax9198) and is
extracted by `extract_hpa_panel.py`, which records the source archive's md5.

## Reproducing the results

```
pip install -r requirements.txt
python ptsd_wj_multi_cohort_pipeline.py      # main analysis, all three cohorts
python extract_hpa_panel.py <proteinatlas.tsv.zip>
python run_military_baseline_reanalysis.py   # every military-cohort analysis, in order
python export_wj_permutation_summary.py      # three-cohort index summary for Table 1
python JPR_Submission/build_all_r4.py        # rebuilds every manuscript artifact
```

`run_military_baseline_reanalysis.py` runs eight steps and can be restarted; a finished
step is skipped. On a desktop machine the full sequence took roughly ten hours, most of
it in the thirteen adjustment configurations. It writes one log per step to
`~/ptsd_r4_logs/`.

`requirements.txt` pins numpy below 2, because scipy 1.11 is not compatible with numpy 2.

Every pipeline fixes `RANDOM_SEED = 42` and sets `FORCE_RECOMPUTE = True`, and writes a
provenance JSON recording the fundamental unit, correlation method, null model and
compliance status. The manuscript build scripts read every printed number from the result
JSON files through `JPR_Submission/r4_numbers.py` and refuse to build if those files do not
hold the corrected military analysis.

## Methodological notes worth reading before reuse

**Samples are not subjects.** Check the sample-to-subject mapping of any public series
before analysis. Group counts in a series matrix count samples. This repository got that
wrong for one cohort through three releases; see the correction notice above.

**The null matters more than the metric.** A 50% chance rate is the wrong comparator for
sign inversion. Strong correlations are stable between any two samples of the same tissue,
so almost none flip regardless of condition, and every dataset looks sign-preserving
against 50%. The null here permutes diagnostic labels with group sizes preserved, at the
subject level wherever a subject contributes more than one sample.

**The shifted weighted Jaccard is not sign-aware.** Mapping correlations from [-1, 1] to
[0, 2] before applying the same formula compresses weak-correlation changes, so the gap
between the shifted and unsigned indices is not a measure of sign inversion. A positive
gap is evidence *against* sign-inversion dominance. Direction is measured directly instead.

**Residualization raises the absolute flip rate.** It raises the null as well. Neither the
absolute rate nor the excess in percentage points is comparable between adjustments. The
interpretable quantity is each configuration's p-value against its own identically
adjusted null.

**Event counts, not denominators, decide whether a stratum can be tested.** A stratum can
hold tens of millions of pairs and only a handful of flipped ones. Strata with fewer than
100 flipped pairs are flagged and carry no p-value.

## Layout

```
ptsd_wj_multi_cohort_pipeline.py   loader and main analysis; GSE81761 restricted to baseline
run_military_baseline_reanalysis.py    driver for every military-cohort analysis
reanalysis_jpr_revision.py         weighted Jaccard, cell-type-adjusted index, FKBP5, SIGMAR1
military_wj_permutation_r4.py      military weighted Jaccard index with permutation p-value
reanalysis_jpr_round2.py           stratified sign-flip test against the permutation null
celltype_robustness_r4.py          12 adjustment configurations, chunked and memory-bounded
celltype_hpa_r4.py                 published HPA panel adjustment, merges into the above
extract_hpa_panel.py               builds the HPA panel with source provenance
localize_military_signal.py        per-gene localization of the directional signal
crosscohort_magnitude_replication.py   per-gene concordance across cohorts
military_repeated_measures_sensitivity_r4.py   all 109 arrays, subject-level permutation
export_wj_permutation_summary.py   collects the three-cohort index and p-values
verify_sign_flip_rate.py           direct pair-level sign-flip measurement. This script
                                   deliberately also computes the SUPERSEDED gap-derived
                                   "sign inversion percentage" and a binomial test against
                                   a 50% chance rate, both labelled as such, because the
                                   side-by-side comparison with the correct measurement is
                                   the methodological point. Do not reuse either.
JPR_Submission/                    manuscript, figure and table build scripts
results/                           small JSON files carrying the reported numbers
```

`ptsd_wj_postprocess.py`, `ptsd_wj_robustness.py`, `audit_ci_calculation.py` and
`run_gse67663_only.py` belong to the earlier submission and are kept for provenance. The
manuscript does not report their outputs.

Raw data, intermediate results and figures are gitignored. Data is re-downloaded from GEO;
results are regenerated by the pipelines above.

## Releases

`v2.0.2` reproduces the current manuscript. Use this tag.

`v2.0.0` and `v2.0.1` analyzed the military cohort on 109 arrays as if they were 109
subjects and **do not reproduce the current results**; see the correction notice.

`v1.0.0` (21 March 2026) was cut for an earlier submission to a different journal and
does not reproduce the current results either. It is kept only so the earlier
submission's citation continues to resolve.

## License

MIT. See `LICENSE`. The leukocyte lineage panel in `hpa_blood_lineage_panel.json` is
derived from the Human Protein Atlas, which releases its data under CC BY-SA 3.0; the
file records the citation, the source archive checksum and the retrieval date.
