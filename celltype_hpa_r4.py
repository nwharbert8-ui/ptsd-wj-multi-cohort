# -*- coding: utf-8 -*-
"""
Pipeline: Cell-type adjustment using the published HPA blood lineage panel (JPR R4)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Repeats the military-cohort sign-inversion test using an independent, published
    leukocyte marker panel, so the PRIMARY cell-type adjustment rests on a citable source
    rather than on a list assembled for this study.

    The panel is the Human Protein Atlas Blood Atlas lineage-enriched classification
    (Uhlen et al., 2019, Science 366:eaax9198), extracted by extract_hpa_panel.py. It
    partitions blood genes into six lineages: granulocytes, T-cells, B-cells, dendritic
    cells, monocytes and NK-cells. That partition deliberately differs from the
    study-assembled panel, which splits T cells into CD4 and CD8 and has no dendritic
    cell population, because an independent partition is a stronger check than a
    near-copy.

    Also runs leave-one-lineage-out variants when requested, so the published panel gets
    the same scrutiny as the study-assembled one.

    Results are MERGED into celltype_robustness_r4.json, which must already exist, so the
    supplementary table and the manuscript read one file. Run this after
    celltype_robustness_r4.py has completed.

Dependencies: numpy, scipy
Input:  hpa_blood_lineage_panel.json, results/jpr_round2/celltype_robustness_r4.json
Output: merged into results/jpr_round2/celltype_robustness_r4.json
        results/jpr_round2/celltype_hpa_r4_provenance.json
"""
import os
import sys
import json
import time
import gc
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import celltype_robustness_r4 as base
import ptsd_wj_multi_cohort_pipeline as pl

PANEL_FILE = os.path.join(HERE, "hpa_blood_lineage_panel.json")
OUT_JSON = base.OUT_JSON
PROV = os.path.join(base.OUT_DIR, "celltype_hpa_r4_provenance.json")

N_PERM = int(os.environ.get("N_PERM", str(base.N_PERM)))
RUN_LOO = os.environ.get("HPA_LOO", "0") == "1"
MIN_MARKERS = 2


def panel_scores(expr, genes, panel, lineages):
    """Per-lineage score: mean of per-marker z-scored expression. Label-blind."""
    idx = {g: i for i, g in enumerate(genes)}
    scores, used = [], {}
    for ln in lineages:
        present = [m for m in panel[ln] if m in idx]
        used[ln] = present
        if len(present) < MIN_MARKERS:
            continue
        me = expr[[idx[m] for m in present]].astype(np.float64)
        sd = me.std(axis=1, keepdims=True)
        sd[sd == 0] = 1.0
        z = (me - me.mean(axis=1, keepdims=True)) / sd
        scores.append(z.mean(axis=0))
    return (np.column_stack(scores) if scores else None), used


def main():
    if not os.path.exists(PANEL_FILE):
        sys.exit("hpa_blood_lineage_panel.json not found; run extract_hpa_panel.py first")
    if not os.path.exists(OUT_JSON):
        sys.exit("celltype_robustness_r4.json not found; run celltype_robustness_r4.py "
                 "to completion first, since this script merges into it")

    pj = json.load(open(PANEL_FILE))
    panel = pj["panel"]
    lineages = sorted(panel)
    existing = json.load(open(OUT_JSON))
    if existing.get("n_perm") != N_PERM:
        print(f"NOTE: main run used N_PERM={existing.get('n_perm')}, this run uses "
              f"{N_PERM}. Keep them equal for comparability.")

    np.random.seed(base.RANDOM_SEED)
    t0 = time.time()

    cfg = pl.DATASETS[base.GSE]
    e, m = pl.process_microarray_dataset(base.GSE, cfg)
    ctrl = m[m["group"] == "Control"]["sample_id"].values
    ptsd = m[m["group"] == "PTSD"]["sample_id"].values
    X = e[np.concatenate([ctrl, ptsd])].values.astype(np.float64)
    genes = list(e.index)
    X, genes = base.cap_genes(X, genes, base.GENE_CAP)
    n_ctrl = len(ctrl)
    print(f"\n{base.GSE}: {len(genes)} genes, {n_ctrl} control, "
          f"{X.shape[1] - n_ctrl} PTSD, N_PERM={N_PERM}")

    _, used = panel_scores(X, genes, panel, lineages)
    coverage = {ln: {"n_in_panel": len(panel[ln]), "n_on_platform": len(used[ln])}
                for ln in lineages}
    print("\nHPA lineage coverage on this platform:")
    for ln in lineages:
        c = coverage[ln]
        print(f"   {ln:<18} {c['n_on_platform']:>4} of {c['n_in_panel']:>4} genes present")

    usable = [ln for ln in lineages if len(used[ln]) >= MIN_MARKERS]
    if len(usable) < len(lineages):
        print(f"   dropped (fewer than {MIN_MARKERS} markers present): "
              f"{[ln for ln in lineages if ln not in usable]}")

    configs = [("hpa_lineage", usable)]
    if RUN_LOO:
        for ln in usable:
            key = "hpa_loo_" + ln.replace(" ", "_").replace("-", "_")
            configs.append((key, [x for x in usable if x != ln]))

    results, meta = {}, {}
    for label, lns in configs:
        print(f"\n  [{label}]  ({len(lns)} lineages)")
        cov, _ = panel_scores(X, genes, panel, lns)
        Xa = base.residualize(X, cov)
        rng = np.random.RandomState(base.RANDOM_SEED)
        results[label] = base.run_configuration(label, Xa, n_ctrl, N_PERM, rng)
        meta[label] = {"kind": "published_panel_marker_scores",
                       "panel": pj["panel_name"], "lineages": lns,
                       "n_covariates": 0 if cov is None else int(cov.shape[1])}
        del Xa
        gc.collect()

    existing["results"].update(results)
    existing.setdefault("configurations", {}).update(meta)
    existing["hpa_panel"] = {
        "panel_name": pj["panel_name"], "citation": pj["citation"],
        "source_md5": pj["source_md5"], "retrieved": pj["retrieved"],
        "selection_rule": pj["selection_rule"], "counts": pj["counts"],
        "coverage_on_platform": coverage,
    }
    existing["hpa_merged_at"] = time.strftime("%Y-%m-%d %H:%M")
    with open(OUT_JSON, "w") as fh:
        json.dump(existing, fh, indent=2)

    with open(PROV, "w") as fh:
        json.dump({
            "methodology": "WJ-native",
            "fundamental_unit": "individual gene (probe-collapsed gene symbol)",
            "correlation_method": "Spearman",
            "random_seed": base.RANDOM_SEED,
            "pipeline_file": os.path.basename(__file__),
            "execution_date": time.strftime("%Y-%m-%d"),
            "panel_source": pj["citation"],
            "panel_md5": pj["source_md5"],
            "null_model": "label permutation, group sizes preserved, label-blind "
                          "adjustment applied before permutation",
            "note": "Published-panel cell-type adjustment, so the primary adjustment does "
                    "not rest on a list assembled for this study.",
        }, fh, indent=2)

    print(f"\nmerged {len(results)} configuration(s) into {os.path.basename(OUT_JSON)}")
    for k in results:
        c = results[k]["0.2"]
        print(f"   {k}: at min|r|>=0.2  obs {c['obs_pct']}%  null {c['null_mean_pct']}%  "
              f"excess {c['excess_pct_points']} pp  p {c['p_obs_ge_null']}")
    print(f"total runtime {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
