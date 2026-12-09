from pathlib import Path
import sys,json,hashlib,csv,collections
import pandas as pd
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
from omvseq.curation.sequence import normalize
U=Path(__file__).resolve().parents[1];D=R/'extensions/public_source_expansion_20261208';N=R/'extensions/omv_data_retrieval_round2_20261208';F=N/'followup_PXD036928_20261209';C=D/'snapshots/core9';inputs={};seqframes=[];obsframes=[];members=[]
ledger=list(csv.DictReader((F/'reports/current_28_source_ledger.tsv').open(),delimiter='\t'));ld={r['study_id']:r for r in ledger};a_ids=['S01','S02','S04','S07','S08','S09','S13','S16','S23','S24','S26','S27'];usable=set(a_ids+['S03','S05','S06','S10','S12','S14','S15','S18','S21','S22','S25','S28']);assert len(usable)==24
for sid in sorted(usable):assert sid in ld

def remember(p):
 assert p.is_file();assert 'external_private' not in p.parts and '自己的数据' not in p.parts;inputs[str(p.relative_to(R))]=sha256(p)
def add(folder,alias=None):
 for f in ['sequences.parquet','observations.parquet']:remember(folder/f)
 seqframes.append(pd.read_parquet(folder/'sequences.parquet'));obs=pd.read_parquet(folder/'observations.parquet')
 if alias:obs['study_id']=alias
 obs=obs.loc[obs.study_id.isin(usable)].copy();obsframes.append(obs)
 p=folder/'memberships.parquet'
 if p.exists():remember(p);members.append(pd.read_parquet(p))
add(C)
for sid in ['S03','S05','S12','S14','S15','S18','S21','S22','S25']:add(D/'curated'/sid)
for child in ['S24_Sf2GMMA','S24_Ss2GMMA']:add(D/'curated'/child,'S24')
for acc,sid in [('PXD033489','S26'),('PXD013074','S27')]:add(N/'curated'/acc,sid)
# No invented background for Vibrio; only its161 independently supported positives enter.
remember(F/'curated/sequences.parquet');remember(F/'curated/dataset_manifest.json');b=pd.read_parquet(F/'curated/sequences.parquet');seqframes.append(b);obsframes.append(pd.DataFrame(dict(sequence_sha256=b.sequence_sha256,reference_id='S28_observed_positive_only',study_id='S28',study_group=ld['S28']['doi'],genus='Vibrio',observed_omv_A=0,observed_omv_AB=1,fraction='OMV')))
obs=pd.concat(obsframes,ignore_index=True);keep=['sequence_sha256','reference_id','study_id','genus','observed_omv_A','observed_omv_AB','fraction'];obs=obs[keep].copy();obs['study_group']=obs.study_id.map(lambda s:ld[s]['doi'].lower());obs['study_is_A_reference']=obs.study_id.isin(a_ids);obs['evidence_grade']=obs.apply(lambda r:'A' if r.observed_omv_A==1 else 'B' if r.observed_omv_AB==1 else 'U',axis=1);obs['background_scope']=obs.study_id.map(lambda s:'positive_only_no_full_reference' if s=='S28' else 'full_original_search_reference' if s in a_ids else 'full_reconstructed_reference')
assert not obs.duplicated(['study_id','reference_id','sequence_sha256']).any();assert set(obs.study_id)==usable;assert (obs.observed_omv_AB>=obs.observed_omv_A).all()
seq=pd.concat(seqframes,ignore_index=True);seq=seq.drop_duplicates('sequence_sha256').loc[lambda z:z.sequence_sha256.isin(set(obs.sequence_sha256))].sort_values('sequence_sha256').reset_index(drop=True);normalized=[]
for row in seq.itertuples(index=False):
 z=normalize(str(row.normalized_sequence));assert z['valid'] and z['sequence_sha256']==row.sequence_sha256;normalized.append(z)
seq=pd.DataFrame(normalized);assert set(obs.sequence_sha256)<=set(seq.sequence_sha256);assert obs.loc[obs.study_id=='S28','observed_omv_AB'].sum()==161
A=set(obs.loc[obs.observed_omv_A.eq(1),'sequence_sha256']);AB=set(obs.loc[obs.observed_omv_AB.eq(1),'sequence_sha256']);assert A<=AB
full=obs.groupby('sequence_sha256').agg(observed_omv_A=('observed_omv_A','max'),observed_omv_AB=('observed_omv_AB','max'),study_group=('study_group',lambda x:';'.join(sorted(set(x)))),reference_id=('reference_id',lambda x:';'.join(sorted(set(x)))),genus=('genus',lambda x:';'.join(sorted(set(x)))),source_studies=('study_id',lambda x:';'.join(sorted(set(x))))).reset_index();full['evidence_grade']=full.apply(lambda r:'A' if r.observed_omv_A else 'B' if r.observed_omv_AB else 'U',axis=1)
summary=obs.groupby('study_id').agg(reference_rows=('sequence_sha256','size'),A=('observed_omv_A','sum'),AB=('observed_omv_AB','sum'),genera=('genus',lambda x:';'.join(sorted(set(x))))).reset_index();summary['doi']=summary.study_id.map(lambda s:ld[s]['doi']);summary['scope']=summary.study_id.map(lambda s:'A12_STRICT_AND_AB24_EXPANDED' if s in a_ids else 'AB24_EXPANDED');summary['model_training_source']=True
lock=U/'data/source_input_lock.json'
if lock.exists():assert json.loads(lock.read_text())==inputs
else:atomic_json(lock,inputs)
with Storage(R).reserve('public24-sequence-label-training-corpus',2_000_000_000,[U/'data',U/'reports']):
 seq.to_parquet(U/'data/sequences.parquet',index=False);obs.to_parquet(U/'data/observations.parquet',index=False);full.to_parquet(U/'data/aggregated_labels.parquet',index=False);summary.to_csv(U/'data/training_source_ledger.tsv',sep='\t',index=False)
 with (U/'data/all.faa').open('w') as f:
  for row in seq.itertuples(index=False):f.write('>'+row.sequence_sha256+'\n'+row.normalized_sequence+'\n')
 excluded=[r for r in ledger if r['study_id'] not in usable];atomic_json(U/'data/excluded_curated_sources.json',excluded)
 report=dict(status='PUBLIC24_TRAINING_CORPUS_BUILT',studies=24,A_reference_studies=12,B_only_studies=12,positive_genera=obs.loc[obs.observed_omv_AB.eq(1),'genus'].nunique(),A_positive_genera=obs.loc[obs.observed_omv_A.eq(1),'genus'].nunique(),unique_sequences=len(seq),source_observations=len(obs),A_positive_unique=len(A),AB_positive_unique=len(AB),B_additional_unique=len(AB-A),P_U_unlabelled_unique=len(seq)-len(AB),A_studies=a_ids,public24_studies=sorted(usable),per_source=summary.to_dict('records'),excluded_sources=[dict(study_id=r['study_id'],reason=r['reason'],status=r['status']) for r in excluded],private_training_inputs=False,methods_not_training_features=True,source_input_lock_sha256=sha256(lock),files={p.name:sha256(p) for p in [U/'data/sequences.parquet',U/'data/observations.parquet',U/'data/aggregated_labels.parquet',U/'data/training_source_ledger.tsv',U/'data/all.faa']})
 atomic_json(U/'data/sequence_snapshot.json',report);print('PUBLIC24_CORPUS',json.dumps({k:v for k,v in report.items() if k not in ['per_source','files','excluded_sources']},ensure_ascii=False),flush=True)
