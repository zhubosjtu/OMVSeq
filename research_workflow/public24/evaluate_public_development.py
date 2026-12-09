from pathlib import Path
import os,sys,json,time,gc,hashlib,argparse
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,joblib
from sklearn.metrics import average_precision_score,roc_auc_score
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
U=Path(__file__).resolve().parents[1];sys.path.insert(0,str(U/'source'));from evidence_pu import ConfidencePUEnsemble
P=U/'protocol/public_training_private_evaluation_v1.json'
def fingerprint(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def aggregate(frame):
 out=frame.groupby('sequence_sha256').agg(observed_omv_A=('observed_omv_A','max'),observed_omv_AB=('observed_omv_AB','max'),study_group=('study_group',lambda x:';'.join(sorted(set(x)))),reference_id=('reference_id',lambda x:';'.join(sorted(set(x)))),genus=('genus',lambda x:';'.join(sorted(set(x)))),source_studies=('study_id',lambda x:';'.join(sorted(set(x)))),homology_group=('homology_group','first')).reset_index();return out
CONFIGS=[dict(name='AB_B025',scope='AB',B=.25,features='global'),dict(name='AB_B050',scope='AB',B=.5,features='global'),dict(name='AB_B100',scope='AB',B=1.,features='global'),dict(name='AB_FUSION050',scope='AB',B=.5,features='fusion'),dict(name='A12_clean',scope='A',B=1.,features='global'),dict(name='AB_PC050',scope='AB',B=.5,features='physicochemical')]
def training_frame(obs,cfg):
 z=obs.loc[obs.study_is_A_reference] if cfg['scope']=='A' else obs
 z=aggregate(z).reset_index(drop=True);z['training_positive']=z.observed_omv_A if cfg['scope']=='A' else z.observed_omv_AB;z['positive_evidence_weight']=np.where(z.observed_omv_A.eq(1),1.,cfg['B']);return z

def fit_cell(folder,tr,X,index,names,cfg,context):
 folder.mkdir(parents=True,exist_ok=True);train_digest=fingerprint(tr.to_dict('list'));key=fingerprint(dict(context=context,train=train_digest,config=cfg,implementation=sha256(U/'source/evidence_pu.py')));recpath=folder/'fit.json'
 if recpath.exists():
  r=json.loads(recpath.read_text());assert r['key']==key and sha256(folder/'model.joblib')==r['model_sha256'];print('REUSED',folder,flush=True);return r
 globalcols=[i for i,n in enumerate(names) if n.startswith('esm_global_')];columns=globalcols if cfg['features']=='global' else list(range(486))+globalcols if cfg['features']=='fusion' else list(range(486));params=dict(kind='linear',C=.01,bags=10,ratio=5,seeds=[17,42,2026],balanced=True,columns=columns,workers=8,quality_column=names.index('ambiguous_fraction'));start=time.monotonic();tr.to_parquet(folder/'train.parquet',index=False)
 model=ConfidencePUEnsemble(**params).fit(X[[index[h] for h in tr.sequence_sha256]],tr.training_positive.to_numpy(dtype=int),tr,tr.sequence_sha256.tolist());samples=pd.DataFrame(model.samples_);samples.to_parquet(folder/'sampling.parquet',index=False);del model.samples_;joblib.dump(model,folder/'model.joblib',compress=3);r=dict(status='FIT_PUBLIC_ONLY',key=key,model_sha256=sha256(folder/'model.joblib'),training_frame_sha256=sha256(folder/'train.parquet'),sampling_sha256=sha256(folder/'sampling.parquet'),training_rows=len(model.training_ids_),positive_rows=len(model.positive_ids_),excluded_ambiguous_rows=len(model.excluded_training_ids_),effective_weight_ratio=model.effective_weight_ratio_,evidence_weights=model.evidence_weight_summary_,config=cfg,elapsed_seconds=time.monotonic()-start,private_data_used=False);atomic_json(recpath,r);del model,samples;gc.collect();print('FIT_DONE',folder.name,r['training_rows'],r['positive_rows'],round(r['elapsed_seconds'],1),flush=True);return r

def metrics(y,s,ids):
 y=np.asarray(y,dtype=int);s=np.asarray(s);order=np.lexsort((np.asarray(ids,dtype=str),-s));N=len(y);M=int(y.sum());out=dict(N=N,P=M,AP=float(average_precision_score(y,s)),ROC_AUC=float(roc_auc_score(y,s)) if 0<M<N else None)
 for q in [.05,.1]:
  k=max(1,int(np.ceil(q*N)));hits=int(y[order[:k]].sum());out['top'+str(int(q*100))]=dict(k=k,hits=hits,support_rate=hits/k,recall=hits/M if M else None,EF=(hits/k)/(M/N) if M else None)
 return out

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--fold');args=parser.parse_args()
 feature_manifest=json.loads((U/'features/dataset_manifest.json').read_text());assert sha256(U/'features/features.npy')==feature_manifest['feature_matrix_sha256'];assert sha256(U/'features/feature_index.parquet')==feature_manifest['feature_index_sha256'];hm=json.loads((U/'homology/manifest.json').read_text());assert sha256(U/'data/homology_groups.parquet')==hm['groups_sha256'];policy=json.loads(P.read_text());obs=pd.read_parquet(U/'data/observations.parquet').merge(pd.read_parquet(U/'data/homology_groups.parquet')[['sequence_sha256','homology_group']],on='sequence_sha256',validate='many_to_one');names=json.loads((U/'features/feature_spec.json').read_text())['names'];X=np.load(U/'features/features.npy',mmap_mode='r');idx={h:i for i,h in enumerate(pd.read_parquet(U/'features/feature_index.parquet').sequence_sha256)};context=fingerprint(dict(protocol=sha256(P),features=sha256(U/'features/dataset_manifest.json'),homology=sha256(U/'homology/manifest.json'),observations=sha256(U/'data/observations.parquet'),driver=sha256(Path(__file__))));records=[];audits=[]
 with Storage(R).reserve('public24-genus-homology-blocked-development-CV',12_000_000_000,[U/'evaluation',U/'models']):
  genera=sorted(obs.loc[obs.study_is_A_reference,'genus'].unique());genera=[g for g in genera if args.fold is None or g==args.fold];assert genera
  for genus in genera:
   test=aggregate(obs.loc[obs.study_is_A_reference & obs.genus.eq(genus)]);testgroups=set(test.homology_group);nA=int(test.observed_omv_A.sum());ng=int(test.loc[test.observed_omv_A.eq(1),'homology_group'].nunique());eligible=nA>=30 and ng>=10;trainobs=obs.loc[~obs.genus.eq(genus)&~obs.homology_group.isin(testgroups)].copy();audit=dict(genus=genus,test_rows=len(test),test_A=nA,test_positive_families=ng,primary_eligible=eligible,excluded_test_family_count=len(testgroups),train_sources=trainobs.study_id.nunique(),train_genera=trainobs.genus.nunique());audits.append(audit);O=U/'evaluation/public_development'/genus;O.mkdir(parents=True,exist_ok=True);test.to_parquet(O/'test_labels.parquet',index=False);atomic_json(O/'fold_audit.json',audit);scores=test[['sequence_sha256','observed_omv_A','observed_omv_AB','homology_group']].copy()
   for cfg in CONFIGS:
    folder=O/cfg['name'];tr=training_frame(trainobs,cfg);assert not set(tr.sequence_sha256)&set(test.sequence_sha256);assert not set(tr.homology_group)&testgroups;assert not tr.genus.str.split(';').map(lambda x:genus in x).any();fit=fit_cell(folder,tr,X,idx,names,cfg,context);model=joblib.load(folder/'model.joblib');s,sd=model.predict(X[[idx[h] for h in test.sequence_sha256]]);scores[cfg['name']]=s;pd.DataFrame(dict(sequence_sha256=test.sequence_sha256,score=s,ensemble_sd=sd)).to_parquet(folder/'scores.parquet',index=False);r=dict(genus=genus,candidate=cfg['name'],primary_eligible=eligible,A=metrics(test.observed_omv_A,s,test.sequence_sha256),AB=metrics(test.observed_omv_AB,s,test.sequence_sha256),fit=fit);records.append(r);atomic_json(folder/'metrics.json',r);del model;gc.collect();print('FOLD_METRIC',genus,cfg['name'],'AP',round(r['A']['AP'],4),'EF5',round(r['A']['top5']['EF'],4),flush=True)
   scores.to_parquet(O/'all_candidate_scores.parquet',index=False);atomic_json(O/'fold_complete.json',dict(status='PASS',genus=genus,context=context,audit=audit,metrics_sha256={c['name']:sha256(O/c['name']/'metrics.json') for c in CONFIGS},driver_sha256=sha256(Path(__file__))))
   if args.fold is None:
    atomic_json(U/'evaluation/public_development_progress.json',dict(completed_genus_folds=len(audits),total_genus_folds=int(obs.loc[obs.study_is_A_reference,'genus'].nunique()),completed_cells=len(records)));atomic_json(U/'evaluation/public_development_records.partial.json',records)
  if args.fold is not None:
   print('FOLD_COMPLETE',args.fold,flush=True);return
  summary=[]
  for cfg in CONFIGS:
   rows=[r for r in records if r['candidate']==cfg['name'] and r['primary_eligible']];assert len(rows)>=5;summary.append(dict(candidate=cfg['name'],eligible_genera=len(rows),macro_AP=float(np.mean([r['A']['AP'] for r in rows])),macro_EF5=float(np.mean([r['A']['top5']['EF'] for r in rows])),macro_EF10=float(np.mean([r['A']['top10']['EF'] for r in rows])),macro_support_rate5=float(np.mean([r['A']['top5']['support_rate'] for r in rows]))))
  order={'AB_B050':0,'AB_FUSION050':1,'AB_B025':2,'AB_B100':3};eligible=[r for r in summary if r['candidate'] in order];best=sorted(eligible,key=lambda r:(-r['macro_AP'],-r['macro_EF5'],order[r['candidate']]))[0];selection=dict(status='PUBLIC_ONLY_MODEL_SELECTION_LOCKED_BEFORE_NEW_PRIVATE_PREDICTIONS',selected_candidate=best['candidate'],selected_config=next(c for c in CONFIGS if c['name']==best['candidate']),selection_metrics=best,all_public_development_summaries=summary,protocol_sha256=sha256(P),context=context,private_outcomes_used=False,private_predictions_seen_for_this_version=False,public_development_is_not_independent_confirmatory_test=True);atomic_json(U/'models/public_selection_lock.json',selection);atomic_json(U/'evaluation/public_development_summary.json',dict(status='COMPLETE',records=records,summary=summary,fold_audits=audits,selection=selection));print('PUBLIC_SELECTION_LOCKED',json.dumps(selection),flush=True)
if __name__=='__main__':main()
