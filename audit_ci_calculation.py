#!/usr/bin/env python3
"""
Quick CI calculation for manuscript audit
"""
import pandas as pd
import numpy as np

# Calculate 95% CI for each cohort
cohorts = ['GSE97356', 'GSE81761', 'GSE67663']
names = ['WTC', 'Military', 'PTSD+Dep']

for cohort, name in zip(cohorts, names):
    df = pd.read_csv(f'results/robustness/{cohort}_bootstrap_ci.csv')
    ci_low = np.percentile(df['bootstrap_wj'], 2.5)
    ci_high = np.percentile(df['bootstrap_wj'], 97.5)
    mean_val = np.mean(df['bootstrap_wj'])
    print(f'{name} ({cohort}): 95% CI = [{ci_low:.3f}, {ci_high:.3f}], mean = {mean_val:.3f}')