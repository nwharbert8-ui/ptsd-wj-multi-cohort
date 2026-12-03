# -*- coding: utf-8 -*-
"""
Pipeline: Figure 1 (revised for R4), sign inversion against the within-condition null
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Observed PTSD-versus-control correlation sign-flip rate against the label-permutation
    null, per magnitude stratum, per cohort. Colorblind-safe, 300 DPI, PNG and PDF.

    Changes relative to the R3 figure:
      - Strata containing fewer than 100 flipped pairs are drawn as open markers outside
        the solid trace and are never marked significant. Previously these points sat on
        the solid line at an artificial log-axis floor, so the military stratum at minimum
        absolute r of 0.5, which holds 34,311,015 pairs and 9 flipped pairs for a rate of
        0.000026%, was drawn at 0.0008% and read as roughly thirty times its real value.
        Strata with zero flipped pairs were drawn at the same floor, implying a nonzero rate.
      - The floor is drawn explicitly and labelled, so a point at the floor is identifiable
        as censored rather than measured.
      - Per-stratum flipped-pair counts are annotated on the underpowered points.

Dependencies: numpy, matplotlib
Input:  ../results/jpr_round2/round2_results_full.json
Output: Main_Figures/Figure1_signflip_vs_null.png and .pdf
"""
import os
import sys
import json

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)

SRC = None
for fn in ["round2_results_full.json", "round2_results.json"]:
    p = os.path.join(BASE, "results", "jpr_round2", fn)
    if os.path.exists(p) and os.path.getsize(p) > 10:
        SRC = p
        break
if SRC is None:
    sys.exit("no results JSON found")
d = json.load(open(SRC))
SRCTAG = ("full gene set, 1,000 permutations" if "full" in SRC
          else "validation pass (4,000 genes, 200 permutations)")

NAMES = {"GSE97356": "WTC responders (n = 324)",
         "GSE81761": "Military service members (n = 66)",
         "GSE67663": "PTSD + depression (n = 184)"}
ORDER = ["GSE97356", "GSE81761", "GSE67663"]

MIN_FLIP_EVENTS = 100
FLOOR = 0.0008          # log-axis floor for censored points
MAX_INTERP_R = 0.3      # interpretation ceiling
OBS_C = "#0072B2"
NULL_C = "#999999"

fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), sharey=True)
n_censored = 0

for ax, gse in zip(axes, ORDER):
    if gse not in d:
        continue
    S = d[gse]["sign_flip_within_condition"]

    solid = [s for s in S if s.get("n_flip", 0) >= MIN_FLIP_EVENTS]
    weak = [s for s in S if s.get("n_flip", 0) < MIN_FLIP_EVENTS]
    n_censored += len(weak)

    # null band across every stratum, floored for the log axis
    xn = [s["min_abs_r"] for s in S]
    nm = np.array([max(s.get("label_null_mean_pct", np.nan), FLOOR) for s in S])
    sd = np.array([s.get("label_null_sd_pct", 0.0) for s in S])
    ax.fill_between(xn, np.clip(nm - sd, FLOOR, None), nm + sd, color=NULL_C, alpha=0.30,
                    label="permutation null (mean +/- SD)", zorder=1)
    ax.plot(xn, nm, "o--", color=NULL_C, lw=1.6, ms=5, zorder=2)

    # observed, only where the stratum can support a rate
    if solid:
        ax.plot([s["min_abs_r"] for s in solid],
                [s["obs_pvc_pct"] for s in solid],
                "o-", color=OBS_C, lw=2.2, ms=6,
                label="observed PTSD vs control", zorder=4)

    # underpowered strata: open markers, annotated with the flip count, never starred
    if weak:
        ax.plot([s["min_abs_r"] for s in weak],
                [max(s["obs_pvc_pct"], FLOOR) for s in weak],
                "o", mfc="white", mec=OBS_C, mew=1.6, ms=7, ls="none",
                label=f"fewer than {MIN_FLIP_EVENTS} flipped pairs", zorder=5)
        for s in weak:
            ax.annotate(f"{s.get('n_flip', 0)} flips",
                        (s["min_abs_r"], max(s["obs_pvc_pct"], FLOOR)),
                        textcoords="offset points", xytext=(0, -14), ha="center",
                        fontsize=7, color="#555555")

    # significance only where the stratum is interpretable
    for s in solid:
        pv = s.get("p_obs_ge_null", 1.0)
        if pv is not None and pv < 0.05 and s["min_abs_r"] <= MAX_INTERP_R:
            ax.annotate("*", (s["min_abs_r"], s["obs_pvc_pct"]),
                        textcoords="offset points", xytext=(0, 7), ha="center",
                        fontsize=15, color=OBS_C, fontweight="bold")

    ax.axhline(FLOOR, color="#BBBBBB", lw=0.8, ls=":", zorder=0)
    ax.axvspan(MAX_INTERP_R, 0.55, color="#000000", alpha=0.045, zorder=0)
    ax.set_yscale("log")
    ax.set_xlabel("minimum |r| threshold", fontsize=11)
    ax.set_title(NAMES.get(gse, gse), fontsize=12)
    ax.grid(True, which="both", alpha=0.25)
    ax.set_xticks([0, 0.1, 0.2, 0.3, 0.5])
    ax.set_xlim(-0.03, 0.55)

axes[0].set_ylabel("correlation sign-flip rate (%)", fontsize=11)

fig.suptitle("Sign inversion against the within-condition null. Asterisk: observed above "
             "null at p < 0.05. Open markers: strata with fewer than 100 flipped pairs, "
             "plotted at the axis floor (dotted) and not tested.",
             fontsize=9.5, y=1.04)
handles, labels = axes[1].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9,
           frameon=False, bbox_to_anchor=(0.5, -0.07))
fig.text(0.5, -0.13,
         f"Source: {SRCTAG}. Shaded band at right: beyond the interpretation range; "
         f"interpretation is restricted to minimum |r| of 0.3 and below. "
         f"See Supplementary Tables S1 and S5 for pair and flip counts.",
         ha="center", fontsize=8, color="#555555")
fig.tight_layout()

outdir = os.path.join(HERE, "Main_Figures")
os.makedirs(outdir, exist_ok=True)
for ext in ["png", "pdf"]:
    fig.savefig(os.path.join(outdir, f"Figure1_signflip_vs_null.{ext}"),
                dpi=300, bbox_inches="tight")
print("WROTE Figure1_signflip_vs_null.png and .pdf  source:", os.path.basename(SRC))
print(f"strata drawn as censored (fewer than {MIN_FLIP_EVENTS} flipped pairs): {n_censored}")
