from pathlib import Path
import sys,json,collections
import numpy as np,pandas as pd
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
U=Path(__file__).resolve().parents[1];D=R/'extensions/public_source_expansion_20261208';C=D/'snapshots/core9';pinsha=sha256(R/'locks/esm2_150m_native.json');adsha=sha256(R/'src/omvseq/features/native_esm.py');seq=pd.read_parquet(U/'data/sequences.parquet');wanted=set(seq.sequence_sha256);cache={};verified={};sources=[]
# Already verified public-only full feature matrix.
m=json.loads((C/'dataset_manifest.json').read_text())
for f in ['features.npy','feature_index.parquet','feature_spec.json']:assert sha256(C/f)==m['files'][f];verified[str((C/f).relative_to(R))]=m['files'][f]
names=json.loads((C/'feature_spec.json').read_text())['names'];pcdim=next(i for i,n in enumerate(names) if n.startswith('esm_global_'));assert pcdim==486
for i,h in enumerate(pd.read_parquet(C/'feature_index.parquet').sequence_sha256):
 if h in wanted:cache[h]=dict(sequence_sha256=h,path=str((C/'features.npy').relative_to(R)),row=i,kind='full2406')
# Root public encoder cache and expansion caches; no private-cache input used.
base=R/'features/embeddings/esm2_150m_native';bm=json.loads((base/'manifest.json').read_text());assert bm['context']['encoder_pin_sha256']==pinsha and bm['context']['adapter_sha256']==adsha;assert sha256(base/'index.parquet')==bm['index_sha256']
for r in pd.read_parquet(base/'index.parquet').itertuples(index=False):
 if r.sequence_sha256 in wanted and r.sequence_sha256 not in cache:cache[r.sequence_sha256]=dict(sequence_sha256=r.sequence_sha256,path=str((base/r.shard).relative_to(R)),row=int(r.row),kind='pooled3x640')
for p in sorted((D/'features').glob('*/manifest.json')):
 m=json.loads(p.read_text());context=m.get('context',{})
 if m.get('status')!='PASS' or context.get('encoder_pin_sha256')!=pinsha or context.get('adapter_sha256')!=adsha:continue
 assert isinstance(m['shards'],list)
 for sh in m['shards']:
  path=p.parent/sh['path'];assert sha256(path)==sh['sha256'];verified[str(path.relative_to(R))]=sh['sha256']
  for row,h in enumerate(sh['ids']):
   if h in wanted and h not in cache:cache[h]=dict(sequence_sha256=h,path=str(path.relative_to(R)),row=row,kind='pooled3x640')
 sources.append(dict(manifest=str(p.relative_to(R)),sha256=sha256(p)))
for rel in sorted({r['path'] for r in cache.values()}):
 if rel not in verified:verified[rel]=sha256(R/rel)
missing=seq.loc[~seq.sequence_sha256.isin(cache)].sort_values('sequence_sha256').reset_index(drop=True)
pd.DataFrame(list(cache.values())).to_parquet(U/'features/public_cache_index.parquet',index=False);missing.to_parquet(U/'features/missing_sequences.parquet',index=False);atomic_json(U/'features/feature_spec.json',dict(names=names));atomic_json(U/'features/cache_manifest.json',dict(status='PUBLIC_ONLY_CACHE_INDEX_LOCKED',total_sequences=len(seq),cached_sequences=len(cache),missing_sequences=len(missing),encoder_pin_sha256=pinsha,adapter_sha256=adsha,cache_files_sha256=verified,cache_index_sha256=sha256(U/'features/public_cache_index.parquet'),missing_sequences_sha256=sha256(U/'features/missing_sequences.parquet'),source_manifests=sources,private_inputs=False,labels_used_to_encode=False));print('PUBLIC_FEATURE_CACHE',len(seq),len(cache),len(missing),flush=True)
