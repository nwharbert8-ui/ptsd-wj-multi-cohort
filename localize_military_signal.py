# -*- coding: utf-8 -*-
"""
Localize the military-cohort directional signal (GSE81761). Which genes carry the
above-null sign-flipping at minimum |r| >= 0.2? For each gene we count how many of
its >=0.2-magnitude partners flip correlation sign between control and PTSD, compare
that count to a label-permutation null (preserving group sizes), and FDR-correct
across genes. Output: genes with significantly more sign-flipped partners than chance,
for functional inspection. seed=42. Author: Drake H. Harbert, Inner Architecture LLC.
"""
import os, sys, json, time, gc
import numpy as np
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import ptsd_wj_multi_cohort_pipeline as pl

GSE="GSE81761"; CFG=pl.DATASETS[GSE]
GENE_CAP=8000; N_PERM=200; THR=0.2; SEED=42
np.random.seed(SEED)
OUT=os.path.join(HERE,"results","jpr_round2"); os.makedirs(OUT,exist_ok=True)
GOI=set(getattr(pl,"GENES_OF_INTEREST",[])) | {"FKBP5","SIGMAR1","AHCY","MAT2A","MTHFR","MTR","NR3C1","NR3C2","BDNF"}

def cap(expr,genes,n):
    if len(genes)<=n: return expr,genes
    var=np.var(expr,axis=1); keep=np.zeros(len(genes),bool)
    keep[np.array([g in GOI for g in genes])]=True
    for idx in np.argsort(var)[::-1]:
        if keep.sum()>=n: break
        keep[idx]=True
    return expr[keep],[g for g,k in zip(genes,keep) if k]

def per_gene_flip(ctrl,ptsd,thr):
    rc=pl.fast_spearman_matrix(ctrl); rp=pl.fast_spearman_matrix(ptsd)
    minabs=np.minimum(np.abs(rc),np.abs(rp))
    flip=(np.sign(rc)!=np.sign(rp))
    mask=minabs>=thr
    npart=mask.sum(axis=1)-1                      # exclude self
    fcount=(flip&mask).sum(axis=1).astype(np.int64)
    del rc,rp,minabs,flip,mask
    return fcount, npart

def main():
    e,m=pl.process_microarray_dataset(GSE,CFG)
    c=m[m["group"]=="Control"]["sample_id"].values; p=m[m["group"]=="PTSD"]["sample_id"].values
    ids=np.concatenate([c,p]); X=e[ids].values.astype(np.float64); genes=list(e.index)
    X,genes=cap(X,genes,GENE_CAP); nc=len(c)
    ctrl=X[:,:nc]; ptsd=X[:,nc:]
    print(f"{GSE}: {len(genes)} genes, {nc} ctrl, {X.shape[1]-nc} PTSD; N_PERM={N_PERM}, thr={THR}")
    obs,npart=per_gene_flip(ctrl,ptsd,THR)
    print("computing null..."); t0=time.time()
    pooled=X; n=X.shape[1]; rng=np.random.RandomState(SEED)
    null_ge=np.zeros(len(genes),dtype=np.int64)   # count of perms with null>=obs
    for b in range(N_PERM):
        idx=rng.permutation(n)
        fc,_=per_gene_flip(pooled[:,idx[:nc]],pooled[:,idx[nc:]],THR)
        null_ge += (fc>=obs)
        if (b+1)%25==0:
            el=time.time()-t0; print(f"  perm {b+1}/{N_PERM} (~{el/(b+1)*(N_PERM-b-1)/60:.1f}m left)")
        del fc; gc.collect()
    pval=(null_ge+1)/(N_PERM+1)
    # BH FDR
    order=np.argsort(pval); ranks=np.empty_like(order); ranks[order]=np.arange(1,len(pval)+1)
    fdr=pval*len(pval)/ranks
    # enforce monotonicity
    fdr_sorted=fdr[order]; fdr_sorted=np.minimum.accumulate(fdr_sorted[::-1])[::-1]
    fdr_final=np.empty_like(fdr); fdr_final[order]=np.clip(fdr_sorted,0,1)
    rows=[]
    for i,g in enumerate(genes):
        rows.append({"gene":g,"flip_partners":int(obs[i]),"n_partners_ge_thr":int(npart[i]),
                     "perm_p":round(float(pval[i]),5),"fdr":round(float(fdr_final[i]),5)})
    rows.sort(key=lambda r:(r["fdr"],-r["flip_partners"]))
    sig=[r for r in rows if r["fdr"]<0.05 and r["flip_partners"]>0]
    out={"gse":GSE,"n_genes":len(genes),"thr":THR,"n_perm":N_PERM,
         "n_fdr_sig_genes":len(sig),"top50":rows[:50],"all_sig":sig}
    json.dump(out,open(os.path.join(OUT,"military_localization.json"),"w"),indent=2)
    import csv
    with open(os.path.join(OUT,"military_localization.csv"),"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["gene","flip_partners","n_partners_ge_thr","perm_p","fdr"]); w.writeheader()
        for r in rows: w.writerow(r)
    print(f"\nFDR-significant genes (excess sign-flipping partners): {len(sig)}")
    for r in sig[:40]:
        print(f"  {r['gene']:>12}  flips={r['flip_partners']:>4}  partners={r['n_partners_ge_thr']:>6}  p={r['perm_p']}  fdr={r['fdr']}")
    print(f"\n-> results/jpr_round2/military_localization.json + .csv")

if __name__=="__main__": main()
