# -*- coding: utf-8 -*-
"""
Does the magnitude reorganization REPLICATE across the three cohorts at the per-gene
level? On the common gene set, per gene we compute the mean absolute change in
correlation magnitude with all partners (||r_ctrl| - |r_PTSD||), then rank-correlate
those per-gene reorganization profiles across cohorts (Spearman), with a gene-label
permutation null. Repeated on cell-type-residualized expression to test whether any
reproducible signature is cell-intrinsic. If concordance is high and significant, the
reproducibly reorganized genes are reported for enrichment. seed=42.
Author: Drake H. Harbert, Inner Architecture LLC.
"""
import os, sys, json, time, gc
import numpy as np
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import ptsd_wj_multi_cohort_pipeline as pl
from scipy.stats import spearmanr, rankdata
SEED=42; np.random.seed(SEED)
OUT=os.path.join(HERE,"results","jpr_round2"); os.makedirs(OUT,exist_ok=True)
CELL_MARKERS={'CD4_T':['CD4','IL7R','TCF7','LEF1','CCR7','MAL','LDHB'],'CD8_T':['CD8A','CD8B','GZMK','GZMB','PRF1','NKG7','CCL5'],
 'B':['CD19','MS4A1','CD79A','CD79B','PAX5','BANK1','BLK'],'NK':['NCAM1','KLRD1','KLRF1','GNLY','FCGR3A','TYROBP'],
 'Mono':['CD14','LYZ','S100A8','S100A9','VCAN','FCN1'],'Neut':['CSF3R','CXCR2','S100A12','MMP9','CEACAM8']}

def load(gse,cfg):
    if cfg["type"]=="rnaseq_counts": e,m=pl.process_rnaseq_dataset(gse,cfg)
    else: e,m=pl.process_microarray_dataset(gse,cfg)
    c=m[m["group"]=="Control"]["sample_id"].values; p=m[m["group"]=="PTSD"]["sample_id"].values
    return e, np.concatenate([c,p]), len(c)

def residualize(expr,genes):
    idx={g:i for i,g in enumerate(genes)}; sc=[]
    for ct,mk in CELL_MARKERS.items():
        pr=[m for m in mk if m in idx]
        if len(pr)<2: continue
        me=expr[[idx[m] for m in pr]]; z=np.zeros_like(me)
        for k in range(me.shape[0]):
            mu,sd=me[k].mean(),me[k].std()
            if sd>0: z[k]=(me[k]-mu)/sd
        sc.append(z.mean(axis=0))
    X=np.column_stack([np.ones(expr.shape[1])]+sc); beta,_,_,_=np.linalg.lstsq(X,expr.T,rcond=None)
    return expr-(X@beta).T

def per_gene_reorg(expr,nc):
    rc=pl.fast_spearman_matrix(expr[:,:nc]); rp=pl.fast_spearman_matrix(expr[:,nc:])
    d=np.abs(np.abs(rc)-np.abs(rp)); np.fill_diagonal(d,np.nan)
    out=np.nanmean(d,axis=1); del rc,rp,d; gc.collect(); return out

def concordance(vecs,labels,tag,rng):
    print(f"\n  === {tag}: cross-cohort concordance of per-gene magnitude reorganization ===")
    res={}
    pairs=[(0,1),(0,2),(1,2)]
    for a,b in pairs:
        rho,_=spearmanr(vecs[a],vecs[b])
        # gene-label permutation null
        null=np.empty(500); vb=vecs[b]
        for k in range(500):
            null[k]=spearmanr(vecs[a],rng.permutation(vb)).correlation
        p=float((np.sum(np.abs(null)>=abs(rho))+1)/501)
        res[f"{labels[a]}_vs_{labels[b]}"]={"spearman":round(float(rho),3),"perm_p":round(p,4)}
        print(f"    {labels[a]:>9} vs {labels[b]:<9}  rho={rho:+.3f}  perm_p={p:.4f}")
    return res

def main():
    cohorts=[("GSE97356","WTC"),("GSE81761","Military"),("GSE67663","Comorbid")]
    loaded=[]
    for gse,nm in cohorts:
        e,ids,nc=load(gse,pl.DATASETS[gse]); loaded.append((nm,e,ids,nc))
        print(f"  {nm}: {e.shape[0]} genes, {nc} ctrl, {len(ids)-nc} PTSD")
    common=set(loaded[0][1].index)
    for _,e,_,_ in loaded[1:]: common &= set(e.index)
    common=sorted(common); print(f"\n  common genes across 3 cohorts: {len(common)}")
    raw_vecs=[]; adj_vecs=[]
    for nm,e,ids,nc in loaded:
        X=e.loc[common,ids].values.astype(np.float64)
        raw_vecs.append(per_gene_reorg(X,nc))
        Xr=residualize(X,common); adj_vecs.append(per_gene_reorg(Xr,nc))
        del X,Xr; gc.collect(); print(f"    {nm} per-gene reorganization computed")
    rng=np.random.RandomState(SEED)
    raw_res=concordance(raw_vecs,["WTC","Military","Comorbid"],"RAW",rng)
    adj_res=concordance(adj_vecs,["WTC","Military","Comorbid"],"CELL-TYPE ADJUSTED",rng)
    # reproducibly reorganized genes: high mean rank across all 3 (raw)
    R=np.vstack([rankdata(v) for v in raw_vecs])/len(common)   # 0..1 high=more reorg
    meanrank=R.mean(axis=0); minrank=R.min(axis=0)
    order=np.argsort(meanrank)[::-1]
    top=[{"gene":common[i],"mean_pct_rank":round(float(meanrank[i]),3),"min_pct_rank":round(float(minrank[i]),3)} for i in order[:60]]
    out={"n_common":len(common),"raw_concordance":raw_res,"celltype_adjusted_concordance":adj_res,
         "top60_reproducibly_reorganized":top}
    json.dump(out,open(os.path.join(OUT,"crosscohort_magnitude.json"),"w"),indent=2)
    print(f"\n  Top reproducibly reorganized genes (high in all 3 cohorts):")
    strong=[t for t in top if t["min_pct_rank"]>=0.8]
    print("   ", ", ".join(t["gene"] for t in strong[:40]) if strong else "(none with min rank >= 0.8)")
    print(f"\n  -> results/jpr_round2/crosscohort_magnitude.json")

if __name__=="__main__": main()
