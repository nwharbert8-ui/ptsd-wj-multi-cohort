# Magnitude-driven, direction-preserving blood co-expression reorganization in PTSD

Analysis code for the manuscript submitted to *Journal of Psychiatric Research*
(JPSYCHIATRRES-D-26-01063).

**Author:** Drake H. Harbert, Inner Architecture LLC, Canton, OH
**ORCID:** [0009-0007-7740-3616](https://orcid.org/0009-0007-7740-3616)

## What the analysis does

Co-expression change has two modes that carry different biological meaning. **Magnitude
change** is a strengthening or weakening of a correlation without reversal. **Sign
inversion** is a reversal of correlation direction. This code separates the two across
three independent PTSD blood cohorts, measures direction directly against a
within-condition permutation null rather than against a 50% chance rate, and separates
cell-intrinsic reorganization from shifts in leukocyte composition.

Headline result: the reorganization is magnitude change in all three cohorts and it is
cell-intrinsic. The single apparent directional signal, in the military cohort, attenuates
to marginal non-significance under two independently constructed leukocyte panels
(p = 0.060 to 0.075 across all testable magnitude strata, against 0.005 to 0.007
unadjusted) and localizes to the CD4 T-cell score. It is consistent with leukocyte
composition without being eliminated.

## Data

Downloaded automatically from the Gene Expression Omnibus on first run.

| Accession | Cohort | n | Platform |
|---|---|---|---|
| GSE97356 | World Trade Center responders | 324 | whole-blood RNA-seq |
| GSE81761 | Military service members | 109 | Affymetrix HG-U133 Plus 2.0 |
| GSE67663 | Civilians, comorbid PTSD and depression | 184 | Illumina |

The leukocyte lineage panel used for the primary cell-type adjustment comes from the
Human Protein Atlas Blood Atlas (Uhlen et al., 2019, *Science* 366:eaax9198) and is
extracted by `extract_hpa_panel.py`, which records the source archive's md5.

## Reproducing the results

```
pip install -r requirements.txt
python ptsd_wj_multi_cohort_pipeline.py      # main analysis, all three cohorts
python celltype_robustness_r4.py             # 12 adjustment configurations, ~5 h
                                             # (13th added by celltype_hpa_r4.py below)
python extract_hpa_panel.py <proteinatlas.tsv.zip>
python celltype_hpa_r4.py                    # published-panel adjustment, merges results
python JPR_Submission/build_all_r4.py        # rebuilds every manuscript artifact
```

Every pipeline fixes `RANDOM_SEED = 42` and sets `FORCE_RECOMPUTE = True`, and writes a
`provenance.json` recording the fundamental unit, correlation method, null model and
compliance status.

## Methodological notes worth reading before reuse

**The null matters more than the metric.** A 50% chance rate is the wrong comparator for
sign inversion. Strong correlations are stable between any two samples of the same tissue,
so almost none flip regardless of condition, and every dataset looks sign-preserving
against 50%. The null here permutes diagnostic labels with group sizes preserved.

**The shifted weighted Jaccard is not sign-aware.** Mapping correlations from [-1, 1] to
[0, 2] before applying the same formula compresses weak-correlation changes, so the gap
between the shifted and unsigned indices is not a measure of sign inversion. A positive
gap is evidence *against* sign-inversion dominance. Direction is measured directly instead.

**Residualization raises the absolute flip rate.** It raises the null by the same amount.
Only the excess of the observed rate over its own identically-adjusted null is
interpretable, never the absolute rate and never a rate from a different adjustment.

**Event counts, not denominators, decide whether a stratum can be tested.** A stratum can
hold tens of millions of pairs and only a handful of flipped ones. Strata with fewer than
100 flipped pairs are flagged and carry no p-value.

## Layout

```
ptsd_wj_multi_cohort_pipeline.py   main analysis across the three cohorts
celltype_robustness_r4.py          12 adjustment configurations, chunked and memory-bounded
celltype_hpa_r4.py                 published HPA panel adjustment, merges into the above
extract_hpa_panel.py               builds the HPA panel with source provenance
verify_sign_flip_rate.py           direct pair-level sign-flip measurement. This script
                                   deliberately also computes the SUPERSEDED gap-derived
                                   "sign inversion percentage" and a binomial test against
                                   a 50% chance rate, both labelled as such, because the
                                   side-by-side comparison with the correct measurement is
                                   the methodological point. Do not reuse either.
crosscohort_magnitude_replication.py   per-gene concordance across cohorts
localize_military_signal.py        per-gene localization of the directional signal
JPR_Submission/                    manuscript, figure and table build scripts
```

Raw data, intermediate results and figures are gitignored. Data is re-downloaded from GEO;
results are regenerated by the pipelines above.

## Releases

`v2.0.0` reproduces the current manuscript. Use this tag.

`v1.0.0` (21 March 2026) was cut for an earlier submission to a different journal and
**does not reproduce the current results.** It predates the direct sign-flip measurement
that replaced the gap-derived metric, the cell-type adjustment, the published lineage
panel, and the minimum-event rule that withholds a p-value from strata with too few
flipped pairs. It is kept only so the earlier submission's citation continues to resolve.

## License

MIT. See `LICENSE`. The leukocyte lineage panel in `hpa_blood_lineage_panel.json` is
derived from the Human Protein Atlas, which releases its data under CC BY-SA 3.0; the
file records the citation, the source archive checksum and the retrieval date.
