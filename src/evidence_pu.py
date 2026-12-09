"""Confidence-weighted public evidence PU heads. Zero denotes unlabelled background."""
from __future__ import annotations
import hashlib,os
import numpy as np,pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from concurrent.futures import ProcessPoolExecutor
import multiprocessing,atexit
_EXECUTORS={}
def _executor(workers):
    if workers not in _EXECUTORS: _EXECUTORS[workers]=ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn'))
    return _EXECUTORS[workers]
def _shutdown_executors():
    for pool in _EXECUTORS.values(): pool.shutdown(wait=True,cancel_futures=True)
atexit.register(_shutdown_executors)
from threadpoolctl import threadpool_limits

def _fit_head(Z,y,weights,indices,kind,C,seed):
    with threadpool_limits(limits=1):
        head=LogisticRegression(C=C,solver='liblinear',max_iter=1000,random_state=seed) if kind=='linear' else HistGradientBoostingClassifier(max_iter=80,max_leaf_nodes=15,max_depth=4,learning_rate=.08,l2_regularization=1.0,early_stopping=False,random_state=seed)
        head.fit(Z[indices],y[indices],sample_weight=weights[indices])
    return head

class ConfidencePUEnsemble:
    def __init__(self,kind='linear',C=1.0,bags=10,ratio=5,seeds=(17,42,2026),balanced=True,columns=None,workers=1,quality_column=None):
        self.kind=kind; self.C=C; self.bags=bags; self.ratio=ratio; self.seeds=tuple(seeds); self.balanced=balanced; self.columns=columns; self.workers=workers; self.quality_column=quality_column
    def fit(self,X,labels,metadata,ids):
        X=np.asarray(X); labels=np.asarray(labels); self.excluded_training_ids_=[]
        if self.quality_column is not None:
            eligible=np.isfinite(X[:,self.quality_column]) & (X[:,self.quality_column]<=.01)
            self.excluded_training_ids_=[h for h,ok in zip(ids,eligible) if not ok]; ids=[h for h,ok in zip(ids,eligible) if ok]; X=X[eligible]; labels=labels[eligible]; metadata=metadata.loc[eligible].reset_index(drop=True)
        self.columns_=np.asarray(self.columns if self.columns is not None else np.arange(X.shape[1]),dtype=int)
        self.preprocessor_=Pipeline([('imputer',SimpleImputer(strategy='median',keep_empty_features=True,add_indicator=True)),('scaler',StandardScaler())])
        Z=self.preprocessor_.fit_transform(X[:,self.columns_]); y=np.asarray(labels,dtype=int); positive=np.flatnonzero(y==1); unlabeled=np.flatnonzero(y==0)
        if not len(positive) or not len(unlabeled): raise ValueError('Both qualified positives and corresponding unlabeled background required')
        self.samples_=[]; self.training_ids_=list(ids); self.positive_ids_=[ids[i] for i in positive]
        meta=metadata.reset_index(drop=True); refs=meta.reference_id.astype(str).to_numpy(); weights=np.ones(len(y))
        if self.balanced:
            for column in ['study_group','homology_group']:
                values=meta[column].astype(str); counts=values.value_counts(); weights*=1/np.sqrt(values.map(counts).to_numpy(dtype=float))
            weights/=weights.mean(); weights=np.clip(weights,weights.max()/10,weights.max())
        confidence=pd.to_numeric(meta['positive_evidence_weight'],errors='raise').to_numpy(dtype=float)
        if not np.isfinite(confidence).all() or np.any(confidence<=0) or np.any(confidence>1):raise ValueError('Confidence weights must be in (0,1]')
        weights[y==1]*=confidence[y==1]
        self.evidence_weight_summary_={'minimum_positive_weight':float(confidence[y==1].min()),'maximum_positive_weight':float(confidence[y==1].max()),'positive_weight_counts':{str(k):int(v) for k,v in pd.Series(confidence[y==1]).value_counts().items()},'private_labels_used':False}
        study_values=meta.study_group.astype(str).tolist();family_values=meta.homology_group.astype(str).tolist()
        strata=sorted(set(refs[positive])); planned=[]
        for ref in strata:
            pnum=int(np.sum(refs[positive]==ref)); pool=unlabeled[refs[unlabeled]==ref]
            if not len(pool): pool=unlabeled
            planned.append((ref,pnum*int(self.ratio),pool))
        jobs=[]
        for b in range(self.bags):
            seed=int(self.seeds[b%len(self.seeds)]+1009*b); rng=np.random.default_rng(seed); selections=[]
            for ref,count,pool in planned:
                draw=rng.choice(pool,size=count,replace=True); selections.extend(draw)
                probability=1/len(pool); inclusion=1-(1-probability)**count
                self.samples_.extend({'bag':b,'seed':seed,'sequence_sha256':ids[int(i)],'working_label':0,'stratum':ref,'draw_probability':probability,'inclusion_probability':inclusion,'with_replacement':True,'effective_weight':float(weights[int(i)]),'study_group':study_values[int(i)],'homology_group':family_values[int(i)]} for i in draw)
            ix=np.concatenate([positive,np.asarray(selections,dtype=int)])
            self.samples_.extend({'bag':b,'seed':seed,'sequence_sha256':ids[int(i)],'working_label':1,'stratum':refs[i],'draw_probability':1.0,'inclusion_probability':1.0,'with_replacement':False,'effective_weight':float(weights[int(i)]),'study_group':study_values[int(i)],'homology_group':family_values[int(i)]} for i in positive)
            jobs.append((ix,seed))
        workers=max(1,min(int(self.workers),len(jobs)))
        if workers==1: self.heads_=[_fit_head(Z,y,weights,ix,self.kind,self.C,seed) for ix,seed in jobs]
        else:
            pool=_executor(workers)
            futures=[pool.submit(_fit_head,Z,y,weights,ix,self.kind,self.C,seed) for ix,seed in jobs]
            self.heads_=[f.result() for f in futures]
        self.effective_weight_ratio_=float(weights.max()/weights.min()); self.applicability_distance_threshold_=float(np.quantile(np.sqrt(np.mean(Z**2,axis=1)),.995)); self.training_length_range_=[float(v) for v in np.quantile(X[:,0],[.001,.999])]
        train_members=np.array([h.predict_proba(Z)[:,1] for h in self.heads_]); self.disagreement_threshold_=float(np.quantile(train_members.std(0),.99)); self.score_semantics_='Support for observed public OMV association, not calibrated biological packaging probability'
        return self
    def predict(self,X,return_members=False):
        Z=self.preprocessor_.transform(np.asarray(X)[:,self.columns_]); members=np.array([h.predict_proba(Z)[:,1] for h in self.heads_]); mean=members.mean(0); sd=members.std(0)
        return (mean,sd,members) if return_members else (mean,sd)

def deterministic_random(ids,seed=42):
    return np.array([int(hashlib.sha256((str(seed)+':'+str(i)).encode()).hexdigest()[:13],16)/float(16**13-1) for i in ids])

def homology_scores(ids,training_positive_ids,hits):
    if not len(ids): return np.array([],dtype=float)
    wanted=set(ids); positives=set(training_positive_ids); h=hits.loc[hits['query'].isin(wanted)&hits['target'].isin(positives)].copy(); h['similarity']=h['fident']*np.minimum(h.qcov,h.tcov); best=h.groupby('query').similarity.max().to_dict()
    return np.array([best.get(x,0.0) for x in ids],dtype=float)
