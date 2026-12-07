"""Metrics describe known experimental evidence, never true negative status."""
import math,numpy as np
from sklearn.metrics import average_precision_score

def ranking_metrics(labels,scores,ids,q=.05,groups=None):
    y=np.asarray(labels,dtype=int); s=np.asarray(scores,dtype=float); ids=np.asarray(ids,dtype=str)
    n=len(y); m=int(y.sum())
    if len(s)!=n or len(ids)!=n: raise ValueError('Mismatched evaluation panel')
    if n==0: return {'status':'EMPTY_PANEL','N':0,'M':0,'q':q,'K':0}
    if not np.all(np.isfinite(s)): return {'status':'INCOMPLETE','N':n,'M':m,'q':q,'K':max(1,math.ceil(q*n)),'technical_failures':int((~np.isfinite(s)).sum())}
    if not m: return {'status':'NO_KNOWN_POSITIVES','N':n,'M':0,'q':q,'K':max(1,math.ceil(q*n))}
    order=np.lexsort((ids,-s)); k=max(1,math.ceil(q*n)); top=order[:k]; t=int(y[top].sum())
    rank=np.empty(n,dtype=int); rank[order]=np.arange(1,n+1)
    result={'status':'COMPLETE','N':n,'M':m,'K':k,'q':q,'T_K':t,'Recall_known':t/m,'EF_known':(t/k)/(m/n),'Coverage_known':t/k,'AP_observed':float(average_precision_score(y,s)),'positive_median_rank_percentile':float(np.median(rank[y==1]/n)),'technical_failures':0}
    if groups is not None:
        groups=np.asarray(groups); vals=[]
        mask=np.zeros(n,dtype=bool); mask[top]=True
        for g in np.unique(groups[y==1]): vals.append(float(mask[(groups==g)&(y==1)].mean()))
        result['family_equal_Recall_known']=float(np.mean(vals))
    return result

def grouped_bootstrap(labels,scores,ids,groups,q=.05,replicates=2000,seed=42):
    y=np.asarray(labels,dtype=int); s=np.asarray(scores,dtype=float); ids=np.asarray(ids); groups=np.asarray(groups)
    if not np.isfinite(s).all(): raise ValueError('Incomplete panel cannot receive complete ranking intervals')
    unique,codes=np.unique(groups,return_inverse=True); rng=np.random.default_rng(seed); order=np.lexsort((ids,-s)); ys=y[order]; sorted_codes=codes[order]; values=[]
    for _ in range(replicates):
        # Exactly equivalent to expanding resampled clusters, without Python lists
        # or recomputing a fixed score/hash order for every bootstrap replicate.
        multiplicity=np.bincount(rng.integers(0,len(unique),size=len(unique)),minlength=len(unique)); weights=multiplicity[sorted_codes]; n=int(weights.sum()); m=int(np.dot(weights,ys))
        if not n or not m: continue
        k=max(1,math.ceil(q*n)); cumulative=np.cumsum(weights); boundary=int(np.searchsorted(cumulative,k,side='left')); before=int(cumulative[boundary-1]) if boundary else 0; positives_before=int(np.dot(weights[:boundary],ys[:boundary])); t=positives_before+(k-before)*int(ys[boundary]); values.append([t/m,(t/k)/(m/n),t/k])
    a=np.asarray(values)
    return {'unit':'homology_group','groups':len(unique),'replicates_requested':replicates,'replicates_valid':len(values),'unstable_few_groups':len(unique)<10,'intervals':{k:[float(v) for v in np.percentile(a[:,i],[2.5,97.5])] for i,k in enumerate(['Recall_known','EF_known','Coverage_known'])} if len(values) else {}}

def paired_panel_bootstrap(first,second,replicates=2000,seed=42):
    a=np.asarray(first,dtype=float); b=np.asarray(second,dtype=float)
    if len(a)!=len(b) or not len(a): raise ValueError('Paired fixed panels required')
    d=a-b; rng=np.random.default_rng(seed); boot=np.array([np.mean(d[rng.integers(0,len(d),len(d))]) for _ in range(replicates)])
    return {'difference':float(d.mean()),'ci95':[float(x) for x in np.percentile(boot,[2.5,97.5])] if len(d)>=2 else None,'independent_panels':len(d),'unstable_few_panels':len(d)<10,'raw_paired_differences':d.tolist()}
