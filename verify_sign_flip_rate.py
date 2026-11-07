"""
Verification: direct pair-level sign-flip rate for the PTSD multi-cohort WJ analysis.

Purpose
-------
The submitted manuscript reports that "correlation sign inversions account for
49-75% of blood transcriptomic reorganization", a number derived as
    (wj_signed - wj_unsigned) / (1 - wj_unsigned) * 100
from the +1-shift signed WJ. Under that convention a POSITIVE gap (wj_signed >
wj_unsigned) -- which is what all three cohorts show -- is produced by magnitude
changes among weak correlations, not by sign inversions (sign inversions push the
gap NEGATIVE). This script measures sign inversion directly: for each cohort it
recomputes the control and PTSD Spearman correlation matrices (reusing the
pipeline's own functions) and reports, for the full set of gene pairs and for
pairs stratified by min(|r_ctrl|, |r_ptsd|):
    - n pairs in the stratum
    - fraction of those pairs with sign(r_ctrl) != sign(r_ptsd)  ("sign-flip rate")
    - binomial test of that fraction vs the 50% chance rate
It also re-derives wj_unsigned / wj_signed / the (fixed) implementation_divergence
and checks they match the values the pipeline saved (sanity check on replication).

Interpretation
--------------
- Sign-flip rate ~= 50% at all magnitude thresholds  -> sign flips are noise; the
  "49-75% sign inversion" headline is an artifact of the gap formula and needs reframing.
- Sign-flip rate well above 50% (binom p < 0.05) at meaningful thresholds (e.g.
  min|r| >= 0.2-0.3), and tracking the cohort gradient -> the headline survives;
  re-derive the supporting math from this direct measure instead of the gap formula.

Run: python verify_sign_flip_rate.py
"""
import json
import os
import sys
import numpy as np

# Reuse the pipeline's own preprocessing + correlation functions so the gene set,
# group assignment, and correlation method are byte-identical to what was published.
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ptsd_wj_multi_cohort_pipeline as pl  # noqa: E402

RANDOM_SEED = getattr(pl, "RANDOM_SEED", 42)
np.random.seed(RANDOM_SEED)
MAX_GENES = 15000  # matches run_wj_analysis cap
THRESHOLDS = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5]
OUT_DIR = os.path.join(HERE, "results", "sign_flip_verification")
os.makedirs(OUT_DIR, exist_ok=True)


def binom_two_sided_p(k, n, p=0.5):
    """Two-sided binomial test p-value (k successes in n trials vs prob p)."""
    if n == 0:
        return float("nan")
    try:
        from scipy.stats import binomtest
        return float(binomtest(k, n, p, alternative="two-sided").pvalue)
    except Exception:
        from scipy.stats import binom_test  # older scipy
        return float(binom_test(k, n, p))


def cap_genes_by_variance(expr_aligned, gene_names):
    """Replicate run_wj_analysis's 15k-gene variance cap (keeps genes of interest)."""
    n_genes = len(gene_names)
    if n_genes <= MAX_GENES:
        return expr_aligned, gene_names
    goi = set(getattr(pl, "GENES_OF_INTEREST", []))
    gene_var = np.var(expr_aligned, axis=1)
    goi_mask = np.array([g in goi for g in gene_names])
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
    return expr_aligned[keep_mask], [g for g, k in zip(gene_names, keep_mask) if k]


def load_corr_matrices(gse_id, config):
    """Return (corr_ctrl, corr_ptsd, n_genes, n_ctrl, n_ptsd) using pipeline funcs."""
    if config["type"] == "rnaseq_counts":
        expr_df, meta_df = pl.process_rnaseq_dataset(gse_id, config)
    else:
        expr_df, meta_df = pl.process_microarray_dataset(gse_id, config)

    ctrl_ids = meta_df[meta_df["group"] == "Control"]["sample_id"].values
    ptsd_ids = meta_df[meta_df["group"] == "PTSD"]["sample_id"].values
    all_ids = np.concatenate([ctrl_ids, ptsd_ids])
    expr_aligned = expr_df[all_ids].values.astype(np.float64)
    gene_names = list(expr_df.index)
    expr_aligned, gene_names = cap_genes_by_variance(expr_aligned, gene_names)

    n_ctrl, n_ptsd = len(ctrl_ids), len(ptsd_ids)
    ctrl_data = expr_aligned[:, :n_ctrl]
    ptsd_data = expr_aligned[:, n_ctrl:n_ctrl + n_ptsd]
    corr_ctrl = pl.fast_spearman_matrix(ctrl_data)
    corr_ptsd = pl.fast_spearman_matrix(ptsd_data)
    return corr_ctrl, corr_ptsd, len(gene_names), n_ctrl, n_ptsd


def analyze(gse_id, config, published):
    print("\n" + "=" * 78)
    print(f"{gse_id} -- {config['name']}")
    print("=" * 78)
    corr_ctrl, corr_ptsd, n_genes, n_ctrl, n_ptsd = load_corr_matrices(gse_id, config)
    print(f"  recomputed: {n_genes} genes, {n_ctrl} controls, {n_ptsd} PTSD")

    iu = np.triu_indices(n_genes, k=1)
    r_c = corr_ctrl[iu]
    r_p = corr_ptsd[iu]
    del corr_ctrl, corr_ptsd

    # --- replication sanity check: WJ + fixed implementation_divergence ---
    a_abs, b_abs = np.abs(r_c), np.abs(r_p)
    wj_u = float(np.minimum(a_abs, b_abs).sum() / np.maximum(a_abs, b_abs).sum())
    a_sh, b_sh = r_c + 1.0, r_p + 1.0
    wj_s = float(np.minimum(a_sh, b_sh).sum() / np.maximum(a_sh, b_sh).sum())
    gap = wj_s - wj_u
    mag_dis = max(0.0, 1.0 - wj_u)
    sign_dis = max(0.0, -gap)
    tot = mag_dis + sign_dis
    sign_pct_fixed = 100.0 * sign_dis / tot if tot > 1e-12 else 0.0
    sign_pct_oldbug = (gap / (1.0 - wj_u) * 100.0) if (1.0 - wj_u) > 0 else 0.0

    print(f"  recomputed wj_unsigned = {wj_u:.4f}   (published: {published.get('wj_unsigned')})")
    print(f"  recomputed wj_signed   = {wj_s:.4f}   (published: {published.get('wj_signed')})")
    print(f"  gap (signed - unsigned) = {gap:+.4f}  -> {'POSITIVE: gap is NOT a sign-inversion signature' if gap >= 0 else 'negative: consistent with sign inversions'}")
    print(f"  sign_inversion_pct  (old/buggy formula, published) = {sign_pct_oldbug:.1f}%   (published: {published.get('sign_inversion_pct')})")
    print(f"  sign_inversion_pct  (fixed implementation_divergence) = {sign_pct_fixed:.1f}%")

    # --- direct pair-level sign-flip rate, stratified by min(|r_ctrl|, |r_ptsd|) ---
    sign_flip = np.sign(r_c) != np.sign(r_p)
    min_abs = np.minimum(a_abs, b_abs)
    n_total = len(r_c)
    rows = []
    print(f"\n  {'min|r| >=':>10} {'n pairs':>14} {'% of all':>9} {'sign-flip %':>12} {'chance':>7} {'binom p':>12}  signif")
    for thr in THRESHOLDS:
        mask = min_abs >= thr
        n = int(mask.sum())
        if n == 0:
            continue
        k = int(sign_flip[mask].sum())
        rate = k / n
        p = binom_two_sided_p(k, n, 0.5)
        sig = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "ns"))
        direction = "above" if rate > 0.5 else ("below" if rate < 0.5 else "==")
        rows.append({
            "gse_id": gse_id, "min_abs_r": thr, "n_pairs": n,
            "pct_of_all": round(100.0 * n / n_total, 4),
            "n_sign_flips": k, "sign_flip_rate": round(rate, 6),
            "sign_flip_pct": round(100.0 * rate, 3), "chance_pct": 50.0,
            "binom_p": p, "direction_vs_chance": direction, "significance": sig,
        })
        print(f"  {thr:>10.2f} {n:>14,} {100.0*n/n_total:>8.2f}% {100.0*rate:>11.2f}% {'50.0%':>7} {p:>12.2e}  {sig}")

    summary = {
        "gse_id": gse_id, "name": config["name"],
        "n_genes": n_genes, "n_ctrl": n_ctrl, "n_ptsd": n_ptsd, "n_pairs": n_total,
        "wj_unsigned_recomputed": round(wj_u, 6),
        "wj_signed_recomputed": round(wj_s, 6),
        "gap_signed_minus_unsigned": round(gap, 6),
        "sign_inversion_pct_old_buggy_formula": round(sign_pct_oldbug, 3),
        "sign_inversion_pct_fixed": round(sign_pct_fixed, 3),
        "published_wj_unsigned": published.get("wj_unsigned"),
        "published_wj_signed": published.get("wj_signed"),
        "published_sign_inversion_pct": published.get("sign_inversion_pct"),
        "sign_flip_rate_all_pairs_pct": round(100.0 * sign_flip.mean(), 3),
        "strata": rows,
    }
    return summary


def main():
    # Published values (from results/comprehensive_summary.json)
    summ_path = os.path.join(HERE, "results", "comprehensive_summary.json")
    published = {}
    if os.path.exists(summ_path):
        with open(summ_path) as f:
            published = json.load(f)

    all_summaries = []
    for gse_id, config in pl.DATASETS.items():
        pub = published.get(gse_id, {})
        try:
            s = analyze(gse_id, config, pub)
            all_summaries.append(s)
        except Exception as e:
            print(f"\n  !! {gse_id} FAILED: {type(e).__name__}: {e}")
            import traceback
            traceback.print_exc()

    out_json = os.path.join(OUT_DIR, "sign_flip_verification.json")
    with open(out_json, "w") as f:
        json.dump(all_summaries, f, indent=2)
    # flat CSV of strata
    import csv
    out_csv = os.path.join(OUT_DIR, "sign_flip_strata.csv")
    fieldnames = ["gse_id", "min_abs_r", "n_pairs", "pct_of_all", "n_sign_flips",
                  "sign_flip_rate", "sign_flip_pct", "chance_pct", "binom_p",
                  "direction_vs_chance", "significance"]
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for s in all_summaries:
            for row in s["strata"]:
                w.writerow(row)

    print("\n" + "=" * 78)
    print("BOTTOM LINE")
    print("=" * 78)
    for s in all_summaries:
        # rate at min|r| >= 0.2 if available, else all-pairs
        strata = {round(r["min_abs_r"], 2): r for r in s["strata"]}
        key = 0.2 if 0.2 in strata else 0.0
        r = strata.get(key) or strata.get(0.0)
        print(f"  {s['gse_id']:>10} ({s['name']}): "
              f"all-pairs sign-flip = {s['sign_flip_rate_all_pairs_pct']:.1f}%, "
              f"at min|r|>={key}: {r['sign_flip_pct']:.1f}% (binom p={r['binom_p']:.1e}, {r['significance']}); "
              f"published 'sign inversion %' = {s['published_sign_inversion_pct']}")
    print(f"\n  Detailed output: {out_json}")
    print(f"                   {out_csv}")
    print("\n  Read it like this: if the sign-flip % is ~50% across thresholds, the")
    print("  published 49-75% figure is an artifact of the gap formula, not a real")
    print("  sign-inversion signal. If it is well above 50% (and rises with the cohort")
    print("  gradient), the headline survives -- re-derive the math from this direct rate.")


if __name__ == "__main__":
    main()
