# -*- coding: utf-8 -*-
"""
Decisive test: does the military-cohort (GSE81761) directional sign-flip excess
survive cell-type adjustment? We compute the per-magnitude sign-flip rate and its
label-permutation null on (a) raw expression and (b) expression residualized on six
leukocyte marker scores, with the identical pipeline, and compare. If the excess
(observed above null) vanishes after adjustment, the directional signal is cell-type
driven. seed=42. Author: Drake H. Harbert, Inner Architecture LLC.
"""
import os, sys, json, time, gc
import numpy as np
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import ptsd_wj_multi_cohort_pipeline as pl

GSE="GSE81761"; CFG=pl.DATASETS[GSE]
GENE_CAP=15000; N_PERM=400; SEED=42; THRESH=[0.0,0.05,0.1,0.2,0.3,0.5]
np.random.seed(SEED)
OUT=os.path.join(HERE,"results","jpr_round2"); os.makedirs(OUT,exist_ok=True)
GOI=set(getattr(pl,"GENES_OF_INTEREST",[])) | {"FKBP5","SIGMAR1"}
CELL_MARKERS={
 'CD4_T':['CD4','IL7R','TCF7','LEF1','CCR7','MAL','LDHB'],
 'CD8_T':['CD8A','CD8B','GZMK','GZMB','PRF1','NKG7','CCL5'],
 'B':['CD19','MS4A1','CD79A','CD79B','PAX5','BANK1','BLK'],
 'NK':['NCAM1','KLRD1','KLRF1','GNLY','FCGR3A','TYROBP'],
 'Mono':['CD14','LYZ','S100A8','S100A9','VCAN','FCN1'],
 'Neut':['CSF3R','CXCR2','S100A12','MMP9','CEACAM8'],
}
def upper(m): iu=np.triu_indices(m.shape[0],k=1); return m[iu]
def cap(expr,genes,n):
    if len(genes)<=n: return expr,genes
    var=np.var(expr,axis=1); keep=np.zeros(len(genes),bool)
    keep[np.array([g in GOI for g in genes])]=True
    for idx in np.argsort(var)[::-1]:
        if keep.sum()>=n: break
        keep[idx]=True
    return expr[keep],[g for g,k in zip(genes,keep) if k]
def strat(rc,rp):
    flip=np.sign(rc)!=np.sign(rp); mn=np.minimum(np.abs(rc),np.abs(rp)); out={}
    for t in THRESH:
        msk=mn>=t; nn=int(msk.sum()); out[t]=(nn,int(flip[msk].sum()),float(flip[msk].mean()) if nn else float('nan'))
    return out
def residualize(expr,genes):
    idx={g:i for i,g in enumerate(genes)}; scores=[]
    for ct,mk in CELL_MARKERS.items():
        pr=[m for m in mk if m in idx]
        if len(pr)<2: continue
        me=expr[[idx[m] for m in pr]]; z=np.zeros_like(me)
        for k in range(me.shape[0]):
            mu,sd=me[k].mean(),me[k].std()
            if sd>0: z[k]=(me[k]-mu)/sd
        scores.append(z.mean(axis=0))
    Cm=np.column_stack(scores); X=np.column_stack([np.ones(expr.shape[1]),Cm])
    beta,_,_,_=np.linalg.lstsq(X,expr.T,rcond=None)
    return expr-(X@beta).T
def label_null(ctrl,ptsd,n_perm,rng,obs):
    pooled=np.concatenate([ctrl,ptsd],axis=1); nc=ctrl.shape[1]; n=pooled.shape[1]; null={t:[] for t in THRESH}
    for _ in range(n_perm):
        i=rng.permutation(n)
        s=strat(upper(pl.fast_spearman_matrix(pooled[:,i[:nc]])),upper(pl.fast_spearman_matrix(pooled[:,i[nc:]])))
        for t in THRESH: null[t].append(s[t][2])
    o={}
    for t in THRESH:
        a=np.array(null[t]); ov=obs[t][2]
        o[t]={"obs_pct":round(100*ov,4),"null_mean_pct":round(100*float(np.nanmean(a)),4),
              "null_sd_pct":round(100*float(np.nanstd(a)),4),"p_obs_ge_null":round(float((np.sum(a>=ov)+1)/(n_perm+1)),4)}
    return o
def run(label,ctrl,ptsd,rng):
    obs=strat(upper(pl.fast_spearman_matrix(ctrl)),upper(pl.fast_spearman_matrix(ptsd)))
    res=label_null(ctrl,ptsd,N_PERM,rng,obs)
    print(f"\n  {label}:  min|r|  obs%    null%   p(obs>=null)")
    for t in THRESH:
        r=res[t]; print(f"    {t:>5.2f}  {r['obs_pct']:>7.4f} {r['null_mean_pct']:>7.4f}   {r['p_obs_ge_null']:>.4f}")
    return res

def main():
    e,m=pl.process_microarray_dataset(GSE,CFG)
    c=m[m["group"]=="Control"]["sample_id"].values; p=m[m["group"]=="PTSD"]["sample_id"].values
    ids=np.concatenate([c,p]); X=e[ids].values.astype(np.float64); genes=list(e.index)
    X,genes=cap(X,genes,GENE_CAP); nc=len(c)
    print(f"{GSE}: {len(genes)} genes, {nc} ctrl, {X.shape[1]-nc} PTSD; N_PERM={N_PERM}")
    rng=np.random.RandomState(SEED)
    raw=run("RAW",X[:,:nc],X[:,nc:],rng)
    print("\n  residualizing on 6 leukocyte marker scores...")
    Xr=residualize(X,genes); gc.collect()
    adj=run("CELL-TYPE ADJUSTED",Xr[:,:nc],Xr[:,nc:],rng)
    json.dump({"gse":GSE,"n_genes":len(genes),"n_perm":N_PERM,"raw":{str(k):v for k,v in raw.items()},
               "celltype_adjusted":{str(k):v for k,v in adj.items()}},
              open(os.path.join(OUT,"military_celltype_test.json"),"w"),indent=2)
    print("\n-> results/jpr_round2/military_celltype_test.json")

if __name__=="__main__": main()
