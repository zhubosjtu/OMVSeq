"""Predeclared matched-background sensitivity, never used for model selection."""
import hashlib,json,pathlib
import numpy as np,pandas as pd
from ..features.pipeline import load_features
from ..storage import atomic_json,sha256
from ..tables import write
from .metrics import ranking_metrics

def register_backgrounds(c):
    root=pathlib.Path(c['_root']); path=root/'preregistration/bias_analysis_lock.json'
    if (root/'runs/outer_unsealed.json').exists():
        if path.exists(): return json.loads(path.read_text())
        raise RuntimeError('Cannot define bias-control backgrounds after outer unsealing')
    X,index,names=load_features(root); definitions={'length':[('log_length',10)],'localization_proxy':[('proxy_N30_hydropathy',4),('proxy_tm19_max_hydropathy',4)],'physicochemical':[('pI',4),('gravy',4)]}; membership=[]; bins=[]
    from ..models.pipeline import benchmarks
    for benchmark in benchmarks(root):
        data=pd.read_parquet(root/f'splits/{benchmark}/outer.parquet')
        for fold,part in data.groupby('outer_fold'):
            tr=part.loc[part.role.eq('train')]; test=part.loc[part.role.eq('test')]; ix=np.array([index[h] for h in tr.sequence_sha256],dtype=int); ix=ix[X[ix,names.index('ambiguous_fraction')]<=.01]
            for kind,definition in definitions.items():
                thresholds=[]
                for column,count in definition:
                    values=X[ix,names.index(column)]; finite=values[np.isfinite(values)]; edges=np.unique(np.quantile(finite,np.linspace(0,1,count+1)[1:-1])) if len(finite) else np.array([]); thresholds.append((column,edges)); bins.append(dict(benchmark=benchmark,fold=str(fold),kind=kind,column=column,train_quantile_edges=edges.tolist()))
                for ref,panel in test.groupby('reference_id'):
                    p=panel.copy(); strata=[]
                    for h in p.sequence_sha256:
                        parts=[]
                        for column,edges in thresholds:
                            value=X[index[h],names.index(column)]; parts.append(str(int(np.searchsorted(edges,value,side='right'))) if np.isfinite(value) else 'MISSING')
                        strata.append(':'.join(parts))
                    p['_stratum']=strata; label='observed_omv_A' if p.observed_omv_A.sum() else 'observed_omv_AB'; selected=set(p.loc[p[label].eq(1),'sequence_sha256']); seed=int(hashlib.sha256(f'42:{benchmark}:{fold}:{ref}:{kind}'.encode()).hexdigest()[:8],16); rng=np.random.default_rng(seed)
                    for stratum,group in p.groupby('_stratum'):
                        n=int(group[label].sum()); pool=group.loc[group[label].eq(0),'sequence_sha256'].to_numpy(); count=min(len(pool),5*n)
                        if count: selected.update(rng.choice(pool,size=count,replace=False).tolist())
                    membership.extend({'benchmark':benchmark,'outer_fold':str(fold),'reference_id':ref,'matched_kind':kind,'sequence_sha256':h,'evidence_scope':'A_primary' if label=='observed_omv_A' else 'AB_exploratory'} for h in sorted(selected))
    file=write(pd.DataFrame(membership),root/'splits/matched_backgrounds.parquet'); policy={'registered_before_outer_unsealing':True,'scope':'auxiliary bias control, never model selection or replacement for primary complete backgrounds','seed':42,'unlabeled_per_positive_maximum':5,'sampling':'all known P retained; U sampled without replacement within train-defined covariate bins; sparse unmatched strata retained and visible','q':[.01,.05,.10],'definitions':definitions,'training_only_thresholds':bins,'membership_sha256':sha256(file),'membership_path':str(file.relative_to(root))}; atomic_json(path,policy); return policy

def evaluate_backgrounds(root,predictions):
    root=pathlib.Path(root); lock=json.loads((root/'preregistration/bias_analysis_lock.json').read_text()); file=root/lock['membership_path']
    if sha256(file)!=lock['membership_sha256']: raise RuntimeError('Matched-background lock checksum mismatch')
    selected=pd.read_parquet(file); results=[]
    predictions=predictions.copy(); predictions['outer_fold']=predictions.outer_fold.astype(str); selected['outer_fold']=selected.outer_fold.astype(str)
    joined=predictions.merge(selected,on=['benchmark','outer_fold','reference_id','sequence_sha256'],how='inner',suffixes=('','_matched'))
    for (bench,fold,ref,kind,model),panel in joined.groupby(['benchmark','outer_fold','reference_id','matched_kind','model']):
        for q in [.01,.05,.10]: results.append(dict(benchmark=bench,outer_fold=str(fold),reference_id=ref,matched_kind=kind,model=model,scope='AUXILIARY_MATCHED_BACKGROUND',**ranking_metrics(panel.observed_label,panel.score,panel.sequence_sha256,q,panel.homology_group)))
    return write(pd.DataFrame(results),root/'reports/bias_matched_background_metrics.parquet')
