import numpy as np,pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import average_precision_score,roc_auc_score
SEED=20261209;NBOOT=2000;FRACS=[.05,.1]

def holm(ps):
 p=np.array(ps,dtype=float);order=np.argsort(p,kind='stable');adj=np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p))));out=np.empty(len(p));out[order]=np.minimum(adj,1);return out

def rank(s,ids):return np.lexsort((np.asarray(ids,dtype=str),-np.asarray(s)))

def metric(y,s,ids):
 y=np.asarray(y,dtype=int);s=np.asarray(s,dtype=float);N=len(y);P=int(y.sum());r=rank(s,ids)
 z=dict(N=N,P=P,prevalence=P/N,AP=float(average_precision_score(y,s)) if P else None,ROC_AUC=float(roc_auc_score(y,s)) if 0<P<N else None)
 for q in FRACS:
  k=max(1,int(np.ceil(q*N)));hits=int(y[r[:k]].sum());lp=float(hypergeom.logsf(hits-1,N,P,k)) if P else 0.;pv=float(hypergeom.sf(hits-1,N,P,k)) if P else 1.
  z['top'+str(int(q*100))]=dict(k=k,hits=hits,support_rate=hits/k,recall=hits/P if P else None,EF=(hits/k)/(P/N) if P else None,p_vs_random=pv,log10_p_vs_random=lp/np.log(10),cutoff_score=float(s[r[k-1]]),tied_at_cutoff=int(np.sum(s==s[r[k-1]])))
 return z

def boot_metrics(y,scores,ids,groups):
 """Paired sampling of sequence-homology families; multiplicities expand each family."""
 y=np.asarray(y,dtype=int);codes,unique=pd.factorize(np.asarray(groups),sort=True);G=len(unique);rng=np.random.default_rng(SEED);orders={m:rank(s,ids) for m,s in scores.items()};out={m:np.full((NBOOT,2,2),np.nan) for m in scores};valid=0
 for b in range(NBOOT):
  counts=np.bincount(rng.integers(0,G,size=G),minlength=G);w=counts[codes];N=int(w.sum());P=int(w@y)
  if N==0 or P==0:continue
  valid+=1
  for m,r in orders.items():
   wr=w[r];cum=np.cumsum(wr)
   for j,q in enumerate(FRACS):
    k=max(1,int(np.ceil(q*N)));take=np.minimum(wr,np.maximum(0,k-(cum-wr)));hits=float(take@y[r]);rate=hits/k;out[m][b,j]=[rate,rate/(P/N)]
 return out,dict(draws=NBOOT,valid_draws=valid,seed=SEED,homology_families=G,cluster='MMseqs2 connected components,30%identity and80%bidirectional coverage,two composition-bias searches',method='Paired family bootstrap with replacement;all models share family multiplicities;topK recalculated including multiplicities',interpretation='Sequence-family sampling uncertainty;not biological-replicate uncertainty')
