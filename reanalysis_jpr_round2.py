# -*- coding: utf-8 -*-
"""
JPR round-2 corrections (cross-instance review). Three analyses:
  1. WITHIN-CONDITION BASELINE (keystone). The 50% chance rate is a strawman for
     strong correlations. Compare the PTSD-vs-control per-stratum sign-flip rate to
     within-condition baselines (control-vs-control and PTSD-vs-PTSD random half
     splits). If PTSD-vs-control flip rate does not exceed the within-condition
     baseline at meaningful magnitude, the reorganization is magnitude-not-direction.
  2. PER-PAIR SIGMAR1 PERMUTATION for SIGMAR1-AHCY/MAT2A/MTHFR/MTR (substantiates or
     softens the SIGMAR1 highlight).
  3. JACKKNIFE CI on unsigned WJ (answers Reviewer Issue 3 properly; no with-
     replacement duplication bias).  FULL only.
seed=42. Author: Drake H. Harbert, Inner Architecture LLC.
"""
import os, sys, json, time, gc
import numpy as np
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ptsd_wj_multi_cohort_pipeline as pl

FAST = False
GENE_CAP = 4000 if FAST else 15000
N_SPLIT = 8 if FAST else 25
N_PERM_LABEL = 200 if FAST else 1000
N_PERM_PAIR = 300 if FAST else 1000
DO_JACKKNIFE = False
SEED = 42
THRESH = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5]
SIG_PAIRS = [("SIGMAR1","AHCY"),("SIGMAR1","MAT2A"),("SIGMAR1","MTHFR"),("SIGMAR1","MTR")]
GOI = set(getattr(pl,"GENES_OF_INTEREST",[])) | {g for pr in SIG_PAIRS for g in pr}
OUT_DIR = os.path.join(HERE,"results","jpr_round2"); os.makedirs(OUT_DIR, exist_ok=True)
OUT = os.path.join(OUT_DIR, "round2_results.json" if FAST else "round2_results_full.json")

def upper(m):
    iu = np.triu_indices(m.shape[0], k=1); return m[iu]

def cap(expr, genes, n):
    if len(genes)<=n: return expr, genes
    var=np.var(expr,axis=1); keep=np.zeros(len(genes),bool)
    keep[np.array([g in GOI for g in genes])]=True
    for idx in np.argsort(var)[::-1]:
        if keep.sum()>=n: break
        keep[idx]=True
    return expr[keep], [g for g,k in zip(genes,keep) if k]

def load(gse,cfg):
    if cfg["type"]=="rnaseq_counts": e,m=pl.process_rnaseq_dataset(gse,cfg)
    else: e,m=pl.process_microarray_dataset(gse,cfg)
    c=m[m["group"]=="Control"]["sample_id"].values; p=m[m["group"]=="PTSD"]["sample_id"].values
    ids=np.concatenate([c,p]); X=e[ids].values.astype(np.float64); g=list(e.index)
    X,g=cap(X,g,GENE_CAP); return X,g,len(c),len(p)

def wj_u(rc,rp):
    a,b=np.abs(rc),np.abs(rp); return float(np.minimum(a,b).sum()/np.maximum(a,b).sum())

def strat_flip(rc, rp):
    """per-stratum sign-flip rate, rc/rp upper-tri vectors."""
    flip = np.sign(rc)!=np.sign(rp); mn=np.minimum(np.abs(rc),np.abs(rp))
    out={}
    for t in THRESH:
        msk=mn>=t; n=int(msk.sum())
        out[t]= (n, int(flip[msk].sum()), float(flip[msk].mean()) if n else float("nan"))
    return out

def split_baseline(data, n_split, rng):
    """mean per-stratum flip rate across random half-splits of a single group."""
    n=data.shape[1]; acc={t:[] for t in THRESH}
    for _ in range(n_split):
        idx=rng.permutation(n); h=n//2
        ra=upper(pl.fast_spearman_matrix(data[:,idx[:h]]))
        rb=upper(pl.fast_spearman_matrix(data[:,idx[h:2*h]]))
        s=strat_flip(ra,rb)
        for t in THRESH: acc[t].append(s[t][2])
    return {t:(float(np.nanmean(acc[t])), float(np.nanstd(acc[t]))) for t in THRESH}

def label_perm_baseline(ctrl, ptsd, n_perm, rng, obs):
    """Label-permutation null: shuffle PTSD/control labels keeping group sizes,
    recompute per-stratum flip rate. Tests whether the true PTSD-vs-control flip
    rate EXCEEDS chance at each magnitude (excess => directional reorganization)."""
    pooled = np.concatenate([ctrl, ptsd], axis=1); nc = ctrl.shape[1]; n = pooled.shape[1]
    null = {t: [] for t in THRESH}
    for _ in range(n_perm):
        idx = rng.permutation(n)
        ra = upper(pl.fast_spearman_matrix(pooled[:, idx[:nc]]))
        rb = upper(pl.fast_spearman_matrix(pooled[:, idx[nc:]]))
        s = strat_flip(ra, rb)
        for t in THRESH: null[t].append(s[t][2])
    out = {}
    for t in THRESH:
        arr = np.array(null[t]); o = obs[t][2]
        out[t] = {"obs_pct": round(100*o, 4),
                  "null_mean_pct": round(100*float(np.nanmean(arr)), 4),
                  "null_sd_pct": round(100*float(np.nanstd(arr)), 4),
                  "p_obs_ge_null": round(float((np.sum(arr >= o)+1)/(n_perm+1)), 4)}
    return out

def pair_perm(X,g,a,b,nc,n_perm,rng):
    from scipy.stats import spearmanr
    if a not in g or b not in g: return {"pair":f"{a}-{b}","note":"gene absent"}
    x=X[g.index(a)]; y=X[g.index(b)]
    rc=spearmanr(x[:nc],y[:nc]).correlation; rp=spearmanr(x[nc:],y[nc:]).correlation
    obs=abs(rp-rc); n=X.shape[1]; null=np.empty(n_perm)
    for k in range(n_perm):
        pm=rng.permutation(n)
        rck=spearmanr(x[pm[:nc]],y[pm[:nc]]).correlation
        rpk=spearmanr(x[pm[nc:]],y[pm[nc:]]).correlation
        null[k]=abs(rpk-rck)
    p=float((np.sum(null>=obs)+1)/(n_perm+1))
    pres=float(abs(rp)/abs(rc)*100) if abs(rc)>1e-6 else float("nan")
    return {"pair":f"{a}-{b}","r_ctrl":round(float(rc),3),"r_ptsd":round(float(rp),3),
            "preservation_pct":round(pres,1),"abs_delta_r":round(obs,3),"perm_p":round(p,4),"n_perm":n_perm}

def jackknife_ci(ctrl,ptsd):
    nc,npt=ctrl.shape[1],ptsd.shape[1]
    obs=wj_u(upper(pl.fast_spearman_matrix(ctrl)),upper(pl.fast_spearman_matrix(ptsd)))
    th=[]
    rp_full=upper(pl.fast_spearman_matrix(ptsd))
    for j in range(nc):
        keep=[k for k in range(nc) if k!=j]
        th.append(wj_u(upper(pl.fast_spearman_matrix(ctrl[:,keep])),rp_full))
    rc_full=upper(pl.fast_spearman_matrix(ctrl))
    for j in range(npt):
        keep=[k for k in range(npt) if k!=j]
        th.append(wj_u(rc_full,upper(pl.fast_spearman_matrix(ptsd[:,keep]))))
    th=np.array(th); n=len(th); m=th.mean()
    se=np.sqrt((n-1)/n*np.sum((th-m)**2))
    return {"wj":round(obs,4),"jackknife_se":round(float(se),4),
            "ci95":[round(float(obs-1.96*se),4),round(float(obs+1.96*se),4)],"n_subj":n}

def main():
    results={}
    if os.path.exists(OUT):
        try: results=json.load(open(OUT))
        except Exception: results={}
    print(f"FAST={FAST} GENE_CAP={GENE_CAP} N_SPLIT={N_SPLIT} N_PERM_PAIR={N_PERM_PAIR} JACK={DO_JACKKNIFE}\n")
    for gse,cfg in pl.DATASETS.items():
        if gse in results and results[gse].get("_done"):
            print(f"SKIP {gse}\n"); continue
        print("="*66); print(gse, cfg["name"]); print("="*66)
        rng=np.random.RandomState(SEED)
        X,g,nc,npt=load(gse,cfg)
        print(f"  {len(g)} genes, {nc} ctrl, {npt} PTSD")
        ctrl=X[:,:nc]; ptsd=X[:,nc:]
        rc=upper(pl.fast_spearman_matrix(ctrl)); rp=upper(pl.fast_spearman_matrix(ptsd))
        obs=strat_flip(rc,rp)
        cbase=split_baseline(ctrl,N_SPLIT,rng)
        pbase=split_baseline(ptsd,N_SPLIT,rng)
        print(f"  {'min|r|':>7} {'obs PvC%':>9} {'ctrl-split%':>12} {'ptsd-split%':>12} {'excess%':>9}")
        strata=[]
        for t in THRESH:
            n,nf,r=obs[t]; cb=cbase[t][0]; pb=pbase[t][0]; base=np.nanmean([cb,pb]); exc=r-base
            print(f"  {t:>7.2f} {100*r:>8.3f} {100*cb:>11.3f} {100*pb:>11.3f} {100*exc:>8.3f}")
            strata.append({"min_abs_r":t,"n_pairs":n,"n_flip":nf,"obs_pvc_pct":round(100*r,4),
                           "ctrl_split_pct":round(100*cb,4),"ptsd_split_pct":round(100*pb,4),
                           "within_cond_pct":round(100*base,4),"excess_pct":round(100*exc,4)})
        lperm=label_perm_baseline(ctrl,ptsd,N_PERM_LABEL,rng,obs)
        print(f"  --- label-permutation null (the real test): is obs flip rate ABOVE chance? ---")
        print(f"  {'min|r|':>7} {'obs%':>8} {'null%':>8} {'nullSD':>7} {'p(obs>=null)':>13}")
        for s in strata:
            t=s['min_abs_r']; lp=lperm[t]
            s['label_null_mean_pct']=lp['null_mean_pct']; s['label_null_sd_pct']=lp['null_sd_pct']; s['p_obs_ge_null']=lp['p_obs_ge_null']
            print(f"  {t:>7.2f} {lp['obs_pct']:>8.3f} {lp['null_mean_pct']:>8.3f} {lp['null_sd_pct']:>7.3f} {lp['p_obs_ge_null']:>13.4f}")
        pairs=[pair_perm(X,g,a,b,nc,N_PERM_PAIR,rng) for a,b in SIG_PAIRS]
        for pr in pairs: print(f"  {pr.get('pair')}: ctrl={pr.get('r_ctrl')} ptsd={pr.get('r_ptsd')} pres={pr.get('preservation_pct')}% p={pr.get('perm_p')}")
        rec={"name":cfg["name"],"n_genes":len(g),"n_ctrl":nc,"n_ptsd":npt,
             "sign_flip_within_condition":strata,"sigmar1_pair_perm":pairs,"_done":True}
        if DO_JACKKNIFE:
            jk=jackknife_ci(ctrl,ptsd); rec["jackknife_wj_ci"]=jk
            print(f"  jackknife WJ={jk['wj']} SE={jk['jackknife_se']} CI={jk['ci95']}")
        results[gse]=rec
        json.dump(results,open(OUT,"w"),indent=2); print(f"  [saved -> {OUT}]\n")
        del X,ctrl,ptsd,rc,rp; gc.collect()
    print("="*66); print("DONE ->",OUT)

if __name__=="__main__": main()
