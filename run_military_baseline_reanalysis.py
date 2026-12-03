# -*- coding: utf-8 -*-
"""
Pipeline: Driver for the military-cohort baseline reanalysis (JPR second revision)
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-12-02

Description:
    GSE81761 was previously analyzed as 109 independent subjects. It is 109 arrays from 67
    subjects (66 baseline, 43 follow-up). The loader now restricts the cohort to one
    baseline sample per subject, so every analysis that touches the military cohort has to
    be recomputed. This driver runs them in order, stops at the first failure, and can be
    restarted: a step that finished leaves a marker file and is skipped next time.

    The World Trade Center and comorbid cohorts are not recomputed. Their existing records
    are kept; only the military record is removed from the shared result files so the
    cohort-resumable scripts recompute that cohort alone.

Dependencies: numpy, scipy, pandas (use the interpreter this driver is started with)
Output: results/jpr_revision/*.json, results/jpr_round2/*.json,
        ~/ptsd_r4_logs/baseline_rerun_*.log (one log per step, in the user's home folder)
"""
import os
import sys
import json
import time
import subprocess

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
DONE_DIR = os.path.join(HERE, "results", "_baseline_rerun_done")
LOG_DIR = os.path.join(os.path.expanduser("~"), "ptsd_r4_logs")  # local disk: a Drive-synced log made a finished step exit 120 on its final flush
os.makedirs(DONE_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)
GSE = "GSE81761"
# This driver computes nothing itself. The constants record the settings every step runs
# with: each child script fixes its own seed at 42 and recomputes from the raw data.
RANDOM_SEED = 42
FORCE_RECOMPUTE = True


def drop_military_revision():
    p = os.path.join(HERE, "results", "jpr_revision", "jpr_revision_results.json")
    d = json.load(open(p))
    kept = [r for r in d if not (r.get("gse_id") == GSE and r.get("n_ctrl") != 27)]
    if len(kept) != len(d):
        json.dump(kept, open(p, "w"), indent=2)
        print("  removed the 109-array military record from jpr_revision_results.json")


def drop_military_round2():
    p = os.path.join(HERE, "results", "jpr_round2", "round2_results_full.json")
    d = json.load(open(p))
    if GSE in d and d[GSE].get("n_ctrl") != 27:
        del d[GSE]
        json.dump(d, open(p, "w"), indent=2)
        print("  removed the 109-array military record from round2_results_full.json")


STEPS = [
    ("01_wj_adjusted_fkbp5",   "reanalysis_jpr_revision.py",                  {}, drop_military_revision),
    ("02_wj_permutation",      "military_wj_permutation_r4.py",               {"N_PERM": "1000"}, None),
    ("03_signflip_primary",    "reanalysis_jpr_round2.py",                    {}, drop_military_round2),
    ("04_celltype_robustness", "celltype_robustness_r4.py",                   {"N_PERM": "400"}, None),
    ("05_celltype_hpa",        "celltype_hpa_r4.py",                          {"N_PERM": "400"}, None),
    ("06_localization",        "localize_military_signal.py",                 {"N_PERM": "1000"}, None),
    ("07_crosscohort",         "crosscohort_magnitude_replication.py",        {}, None),
    ("08_repeated_measures",   "military_repeated_measures_sensitivity_r4.py", {"N_PERM": "400"}, None),
]


def main():
    only = sys.argv[1:]
    for name, script, env_add, pre in STEPS:
        if only and name not in only:
            continue
        marker = os.path.join(DONE_DIR, name + ".ok")
        if os.path.exists(marker):
            print(f"SKIP {name} (already complete)", flush=True)
            continue
        print(f"\n=== {name}: {script}  [{time.strftime('%Y-%m-%d %H:%M')}] ===", flush=True)
        if pre:
            pre()
        env = dict(os.environ)
        env.update(env_add)
        env["PYTHONIOENCODING"] = "utf-8"
        log_path = os.path.join(LOG_DIR, f"baseline_rerun_{name}.log")
        t0 = time.time()
        with open(log_path, "w", encoding="utf-8") as log:
            rc = subprocess.call([sys.executable, os.path.join(HERE, script)],
                                 cwd=HERE, env=env, stdout=log, stderr=subprocess.STDOUT)
        mins = (time.time() - t0) / 60
        if rc != 0:
            print(f"FAILED {name} (exit {rc}) after {mins:.1f} min. See {log_path}", flush=True)
            tail = open(log_path, encoding="utf-8", errors="replace").read()[-2500:]
            print(tail, flush=True)
            return 1
        open(marker, "w").write(time.strftime("%Y-%m-%d %H:%M"))
        print(f"DONE {name} in {mins:.1f} min", flush=True)
    print("\nALL STEPS COMPLETE", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
