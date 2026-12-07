from __future__ import annotations
import argparse,hashlib,json,pathlib,time
import joblib,numpy as np,pandas as pd
from ..storage import Storage,atomic_json,sha256
from ..stages import stage
from ..tables import write
from ..features.pipeline import load_features,feature_manifest
from ..evaluation.metrics import ranking_metrics
from .pu import PUEnsemble,deterministic_random,homology_scores

PLM_MODELS=['M1_PLM_global_linear','M2_PLM_terminal_physchem_PU']

def benchmarks(root):
    return ['H','S','G']+(['H50'] if (pathlib.Path(root)/'splits/H50/outer.parquet').exists() else [])

def model_names(c):return CPU_MODELS+PLM_MODELS if c['project']['version']=='0.2.0' else CPU_MODELS

CPU_MODELS=['B0_random','B1_physchem_linear','B2_physchem_tree','B3_homology','B4_localization_proxy']

def get_hits(root):
    cols=['query','target','fident','qcov','tcov','alnlen','evalue','bits']
    return pd.concat([pd.read_csv(pathlib.Path(root)/f'features/indexes/hits_{x}.tsv',sep='\t',names=cols) for x in ['primary','independent_audit']],ignore_index=True).drop_duplicates()

def candidate_config(name,C,feature_names,c):
    proxy=[i for i,x in enumerate(feature_names) if x.startswith('proxy_')]
    phys=[i for i,x in enumerate(feature_names) if not x.startswith('esm_')]
    global_plm=[i for i,x in enumerate(feature_names) if x.startswith('esm_global_')]
    if name in PLM_MODELS and len(global_plm)!=640:raise RuntimeError('Frozen global/terminal feature cache required')
    columns=proxy if name=='B4_localization_proxy' else global_plm if name=='M1_PLM_global_linear' else None if name=='M2_PLM_terminal_physchem_PU' else phys
    return dict(workers=c['compute']['cpu_threads'],quality_column=feature_names.index('ambiguous_fraction'),kind='tree' if name=='B2_physchem_tree' else 'linear',C=C,bags=c['training']['pu_bags'],ratio=c['training']['unlabeled_per_positive'],seeds=c['training']['seeds'],balanced=True,columns=columns)

def take(X,index,frame): return X[[index[x] for x in frame.sequence_sha256]]

def score_inner(frame,scores,label_col):
    vals=[]
    for _,panel in frame.assign(_score=scores).groupby('reference_id'):
        r=ranking_metrics(panel[label_col],panel._score,panel.sequence_sha256,.05,panel.homology_group)
        if r['status']=='COMPLETE': vals.append(r['EF_known'])
        elif r['status']=='INCOMPLETE': return None
    return float(np.mean(vals)) if vals else None

def fit_candidate(name,C,tr,X,index,names,c,label_col):
    if name in ['B0_random','B3_homology']: return {'name':name,'training_positive_ids':tr.loc[tr[label_col].eq(1),'sequence_sha256'].tolist()}
    model=PUEnsemble(**candidate_config(name,C,names,c)); model.fit(take(X,index,tr),tr[label_col].to_numpy(),tr,tr.sequence_sha256.tolist()); return model

def predict_candidate(model,name,frame,X,index,hits):
    if name=='B0_random': return deterministic_random(frame.sequence_sha256),np.zeros(len(frame))
    if name=='B3_homology': return homology_scores(frame.sequence_sha256,model['training_positive_ids'],hits),np.zeros(len(frame))
    return model.predict(take(X,index,frame))

def train(c,a):
    root=pathlib.Path(c['_root']); bench=a.benchmark; split=root/f'splits/{bench}/outer.parquet'; folder=root/'runs/development'/bench; folder.mkdir(parents=True,exist_ok=True)
    audit=json.loads((root/'reports/data_audit.json').read_text()); primary=bool(audit['initial_scientific_gate_passed']); label_col='observed_omv_A' if primary else 'observed_omv_AB'; evidence_scope='A_primary' if primary else 'AB_exploratory_only'
    if c['project']['version']=='0.2.0' and feature_manifest(root).parent.name!='joint':raise RuntimeError('P5 complete frozen pooled cache required before 0.2 training')
    if (root/'runs/outer_unsealed.json').exists(): raise RuntimeError('Outer test already unsealed; selection cannot be modified')
    with stage(c,'P6_'+bench,f'omvseq train --config configs/project.yaml --benchmark {bench}',inputs=[split,feature_manifest(root),root/'data/curated/snapshot.json',root/'preregistration/evaluation_policy.json',root/'preregistration/split_lock.json']) as result:
        X,index,names=load_features(root); hits=get_hits(root); data=pd.read_parquet(split); selections=[]; start=time.monotonic(); s=Storage(root)
        context=hashlib.sha256(json.dumps({'split_lock':sha256(root/'preregistration/split_lock.json'),'snapshot':sha256(root/'data/curated/snapshot.json'),'features':sha256(feature_manifest(root)),'policy':sha256(root/'preregistration/evaluation_policy.json'),'training':c['training'],'implementation':sha256(pathlib.Path(__file__)),'pu':sha256(pathlib.Path(__file__).with_name('pu.py'))},sort_keys=True).encode()).hexdigest()
        with s.reserve('P6-CPU-selection',2_000_000_000,[folder]):
            for fold,part in data.groupby('outer_fold',sort=True):
                tr=part.loc[part.role.eq('train')].reset_index(drop=True); outerdir=folder/str(fold); outerdir.mkdir(exist_ok=True)
                existing=outerdir/'selection.json'
                if existing.exists():
                    previous=json.loads(existing.read_text())
                    if previous.get('selection_context_sha256')==context and all((root/m['model_path']).is_file() and sha256(root/m['model_path'])==m['model_sha256'] for m in previous.get('models',[])):
                        selections.append(previous); print(f'{bench} fold={fold} resumed from verified locked models',flush=True); continue
                label_counts=tr[label_col].value_counts().to_dict()
                if not len(tr) or tr[label_col].sum()==0 or tr[label_col].sum()==len(tr):
                    rec={'benchmark':bench,'fold':str(fold),'status':'INSUFFICIENT_TRAINING_GROUPS','evidence_scope':evidence_scope,'training_counts':label_counts,'reason':'Strict isolation leaves insufficient positive/unlabeled training support; no random fallback'}; atomic_json(outerdir/'selection.json',rec); selections.append(rec); continue
                innerpath=root/f'splits/{bench}/inner_{fold}.parquet'; inner=pd.read_parquet(innerpath) if innerpath.exists() else pd.DataFrame(); innerfolds=sorted(inner.inner_fold.unique()) if not inner.empty else []; inner_valid=len(innerfolds)>=2
                fold_rec={'benchmark':bench,'fold':str(fold),'status':'MODELS_LOCKED_NOT_TESTED','evidence_scope':evidence_scope,'label_column':label_col,'inner_folds':len(innerfolds),'selection_mode':'inner_grouped_CV' if inner_valid else 'registered_fixed_parameters','models':[],'outer_test_used_for_selection':False,'selection_context_sha256':context,'snapshot_sha256':sha256(root/'data/curated/snapshot.json'),'feature_manifest_sha256':sha256(feature_manifest(root))}
                for name in model_names(c):
                    candidates=c['training']['logistic_C'] if inner_valid and name in ['B1_physchem_linear','B4_localization_proxy']+PLM_MODELS else [1.0]; trials=[]
                    for C in candidates:
                        checkpoint=outerdir/'inner_trials'/(name+'_C'+str(C)+'.json'); checkpoint.parent.mkdir(exist_ok=True)
                        completed={}
                        if checkpoint.exists():
                            cached=json.loads(checkpoint.read_text())
                            if cached.get('context')==context: completed=cached.get('fold_scores',{})
                        scores=[]
                        if inner_valid:
                            for inner_fold in innerfolds:
                                if str(inner_fold) in completed:
                                    metric=completed[str(inner_fold)]
                                    if metric is not None: scores.append(metric)
                                    continue
                                z=inner.loc[inner.inner_fold.eq(inner_fold)]; it=z.loc[z.role.eq('train')].reset_index(drop=True); iv=z.loc[z.role.eq('validation')].reset_index(drop=True)
                                if it[label_col].sum()==0 or it[label_col].sum()==len(it): continue
                                m=fit_candidate(name,C,it,X,index,names,c,label_col); p,_=predict_candidate(m,name,iv,X,index,hits); metric=score_inner(iv,p,label_col)
                                if metric is not None: scores.append(metric)
                                completed[str(inner_fold)]=metric; atomic_json(checkpoint,{'context':context,'model':name,'C':float(C),'fold_scores':completed})
                                print(f'{bench} outer={fold} model={name} C={C} inner={inner_fold} complete; outer test sealed',flush=True)
                        trials.append({'C':float(C),'inner_EF_known_mean':float(np.mean(scores)) if scores else None,'inner_scores':scores,'inner_complete_folds':len(scores)})
                    valid=[t for t in trials if t['inner_EF_known_mean'] is not None and t['inner_complete_folds']==len(innerfolds)]
                    best_score=max((t['inner_EF_known_mean'] for t in valid),default=None)
                    chosen=min([t for t in valid if t['inner_EF_known_mean']>=best_score-.02],key=lambda t:t['C']) if valid else {'C':1.0,'inner_EF_known_mean':None,'inner_scores':[],'inner_complete_folds':0}
                    model=fit_candidate(name,chosen['C'],tr,X,index,names,c,label_col); path=outerdir/(name+'.joblib'); joblib.dump(model,path,compress=3)
                    rec={'model':name,'C':chosen['C'],'selection_metric':chosen['inner_EF_known_mean'],'inner_scores':chosen['inner_scores'],'trials':trials,'model_path':str(path.relative_to(root)),'model_sha256':sha256(path),'training_sequence_sha256':hashlib.sha256('\n'.join(sorted(tr.sequence_sha256)).encode()).hexdigest(),'training_rows':len(model.training_ids_) if isinstance(model,PUEnsemble) else len(tr),'excluded_high_ambiguity_training_rows':len(model.excluded_training_ids_) if isinstance(model,PUEnsemble) else 0,'training_positives':int(tr[label_col].sum()),'feature_input':'sequence-only','label_semantics':'positive/unlabeled'}
                    if isinstance(model,PUEnsemble):
                        sample=write(pd.DataFrame(model.samples_),outerdir/(name+'_samples.parquet'),tsv=False); rec.update(sampling_manifest=str(sample.relative_to(root)),sampling_manifest_sha256=sha256(sample),effective_weight_ratio=model.effective_weight_ratio_)
                    fold_rec['models'].append(rec)
                    print(f'{bench} fold={fold} model={name} locked C={chosen["C"]}; no outer predictions generated',flush=True)
                fold_rec['unavailable_candidates']=[{'model':name,'status':'SKIPPED_WITH_REASON','reason':'No eligible frozen PLM extraction on current snapshot; see P5 feasibility report'} for name in PLM_MODELS if name not in model_names(c)]
                # Locked train-side ablations; outer predictions remain sealed.
                base_name='M2_PLM_terminal_physchem_PU' if PLM_MODELS[1] in model_names(c) else 'B1_physchem_linear'
                base=next(x for x in fold_rec['models'] if x['model']==base_name)
                for suffix,changes in [('unweighted',{'balanced':False}),('U_ratio_1',{'ratio':1}),('U_ratio_10',{'ratio':10})]:
                    params=candidate_config(base_name,base['C'],names,c); params.update(changes); model=PUEnsemble(**params).fit(take(X,index,tr),tr[label_col].to_numpy(),tr,tr.sequence_sha256.tolist()); name='Ablation_'+suffix; path=outerdir/(name+'.joblib'); joblib.dump(model,path,compress=3); sample=write(pd.DataFrame(model.samples_),outerdir/(name+'_samples.parquet'),tsv=False)
                    fold_rec['models'].append({'model':name,'C':base['C'],'model_path':str(path.relative_to(root)),'model_sha256':sha256(path),'sampling_manifest':str(sample.relative_to(root)),'sampling_manifest_sha256':sha256(sample),'ablation_only_not_selection_candidate':True})
                for suffix,column in [('remove_largest_study','study_group'),('remove_largest_family','homology_group')]:
                    dominant=tr.loc[tr[label_col].eq(1),column].value_counts().index[0]; reduced=tr.loc[~tr[column].eq(dominant)].reset_index(drop=True)
                    if reduced.empty or reduced[label_col].sum()==0 or reduced[label_col].sum()==len(reduced):
                        fold_rec.setdefault('unavailable_ablations',[]).append({'ablation':suffix,'reason':'Removal leaves insufficient P/U training support','removed_group':dominant}); continue
                    params=candidate_config(base_name,base['C'],names,c); model=PUEnsemble(**params).fit(take(X,index,reduced),reduced[label_col].to_numpy(),reduced,reduced.sequence_sha256.tolist()); name='Ablation_'+suffix; path=outerdir/(name+'.joblib'); joblib.dump(model,path,compress=3); sample=write(pd.DataFrame(model.samples_),outerdir/(name+'_samples.parquet'),tsv=False)
                    fold_rec['models'].append({'model':name,'C':base['C'],'model_path':str(path.relative_to(root)),'model_sha256':sha256(path),'sampling_manifest':str(sample.relative_to(root)),'sampling_manifest_sha256':sha256(sample),'ablation_only_not_selection_candidate':True,'removed_group':dominant})
                if base_name=='M2_PLM_terminal_physchem_PU':
                    for suffix,columns in [('terminals_only',[i for i,n in enumerate(names) if n.startswith(('esm_N128_','esm_C128_'))]),('no_global',[i for i,n in enumerate(names) if not n.startswith('esm_global_')]),('no_physchem',[i for i,n in enumerate(names) if n.startswith('esm_')]),('no_terminals',[i for i,n in enumerate(names) if not n.startswith(('esm_N128_','esm_C128_'))]),('global_only',[i for i,n in enumerate(names) if n.startswith('esm_global_')])]:
                        params=candidate_config(base_name,base['C'],names,c);params['columns']=columns;model=PUEnsemble(**params).fit(take(X,index,tr),tr[label_col].to_numpy(),tr,tr.sequence_sha256.tolist());name='Ablation_M2_'+suffix;path=outerdir/(name+'.joblib');joblib.dump(model,path,compress=3)
                        fold_rec['models'].append(dict(model=name,C=base['C'],model_path=str(path.relative_to(root)),model_sha256=sha256(path),ablation_only_not_selection_candidate=True))
                    expanded=extended_training(root,bench,fold,part)
                    params=candidate_config(base_name,base['C'],names,c);model=PUEnsemble(**params).fit(take(X,index,expanded),expanded.observed_omv_AB.to_numpy(),expanded,expanded.sequence_sha256.tolist());name='Ablation_A_plus_B';path=outerdir/(name+'.joblib');joblib.dump(model,path,compress=3);sample=write(pd.DataFrame(model.samples_),outerdir/(name+'_samples.parquet'),tsv=False)
                    fold_rec['models'].append(dict(model=name,C=base['C'],model_path=str(path.relative_to(root)),model_sha256=sha256(path),sampling_manifest=str(sample.relative_to(root)),sampling_manifest_sha256=sha256(sample),ablation_only_not_selection_candidate=True,training_rows=len(expanded),training_AB_positives=int(expanded.observed_omv_AB.sum()),test_denominator='unchanged primary A background',exact_test_sequence_overlap=0))
                atomic_json(outerdir/'selection.json',fold_rec); selections.append(fold_rec)
        summary={'benchmark':bench,'evidence_scope':evidence_scope,'folds':selections,'outer_used_for_selection':False,'elapsed_seconds':time.monotonic()-start,'status':'ASSESSMENT_COMPLETE','primary_data_gate':primary}; atomic_json(folder/'summary.json',summary)
        all_complete=all((root/f'runs/development/{b}/summary.json').exists() for b in benchmarks(root)); outputs=list(folder.rglob('*.json'))+list(folder.rglob('*.joblib'))+list(folder.rglob('*samples.parquet'))
        result.update(status='SUCCEEDED',summary=f'{bench} train-side selection assessed; scope={evidence_scope}; outer tests remain sealed; H/S/G complete={all_complete}',outputs=outputs,metrics={'benchmark':bench,'evidence_scope':evidence_scope,'fold_count':len(selections),'all_benchmarks_assessed':all_complete})
    return {'benchmark':bench,'evidence_scope':evidence_scope,'folds':len(selections),'all_benchmarks_assessed':all_complete}


def extended_training(root,bench,fold,part):
    """A+B sensitivity labels are rebuilt from training sources only."""
    from ..splits.pipeline import aggregate
    root=pathlib.Path(root);obs=pd.read_parquet(root/'data/curated/observations_extended.parquet');groups=pd.read_parquet(root/'data/curated/homology_groups.parquet');column='homology_group_50' if bench=='H50' else 'homology_group';mapping=groups.set_index('sequence_sha256')[column].to_dict();obs['homology_group']=obs.sequence_sha256.map(mapping);test=part.loc[part.role.eq('test')]
    if bench in ['H','H50']:obs=obs.loc[~obs.homology_group.isin(test.homology_group)]
    else:
        key='study_group' if bench=='S' else 'genus';heldout={x for value in test[key] for x in value.split(';')};obs=obs.loc[~obs[key].isin(heldout)]
    obs=obs.loc[~obs.sequence_sha256.isin(test.sequence_sha256)];tr=aggregate(obs)
    if set(tr.sequence_sha256)&set(test.sequence_sha256):raise RuntimeError('A+B exact sequence leakage')
    if bench in ['H','H50'] and set(tr.homology_group)&set(test.homology_group):raise RuntimeError('A+B homology leakage')
    return tr
