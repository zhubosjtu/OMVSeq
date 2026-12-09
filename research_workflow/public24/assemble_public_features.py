from pathlib import Path
import sys,json
import numpy as np,pandas as pd
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
from omvseq.features.physicochemical import matrix
U=Path(__file__).resolve().parents[1];F=U/'features';cache_manifest=json.loads((F/'cache_manifest.json').read_text());new_manifest=json.loads((F/'new_native/manifest.json').read_text());assert new_manifest['status']=='PASS';seq=pd.read_parquet(U/'data/sequences.parquet');idx={h:i for i,h in enumerate(seq.sequence_sha256)};cache=pd.read_parquet(F/'public_cache_index.parquet');names=json.loads((F/'feature_spec.json').read_text())['names'];pcdim=486;assert len(names)==2406;done=F/'dataset_manifest.json'
if done.exists():
 m=json.loads(done.read_text());assert sha256(F/'features.npy')==m['feature_matrix_sha256'];print('FEATURE_MATRIX_REUSED');raise SystemExit(0)
with Storage(R).reserve('public24-complete-feature-matrix',2_000_000_000,[F]):
 X=np.lib.format.open_memmap(F/'features.npy.partial',mode='w+',dtype='float32',shape=(len(seq),2406));filled=set();pc_needed=[]
 for rel,part in cache.groupby('path',sort=True):
  assert sha256(R/rel)==cache_manifest['cache_files_sha256'][rel];array=np.load(R/rel,mmap_mode='r');outrows=[idx[h] for h in part.sequence_sha256];inrows=part.row.astype(int).tolist();kind=part.kind.iloc[0];assert part.kind.nunique()==1
  if kind=='full2406':X[outrows]=array[inrows]
  else:X[outrows,pcdim:]=np.asarray(array[inrows]).reshape(len(inrows),-1).astype(np.float32);pc_needed.extend(outrows)
  filled.update(part.sequence_sha256)
 for sh in new_manifest['shards']:
  p=F/'new_native'/sh['path'];assert sha256(p)==sh['sha256'];arr=np.load(p,allow_pickle=False);assert arr.shape==(len(sh['ids']),3,640);outrows=[idx[h] for h in sh['ids']];X[outrows,pcdim:]=arr.reshape(len(outrows),-1).astype(np.float32);pc_needed.extend(outrows);filled.update(sh['ids'])
 assert filled==set(seq.sequence_sha256)
 pc_needed=sorted(set(pc_needed))
 for start in range(0,len(pc_needed),2048):
  rows=pc_needed[start:start+2048];v,pcnames=matrix(seq.iloc[rows].normalized_sequence.tolist());assert names[:pcdim]==pcnames;X[rows,:pcdim]=v
 X.flush();del X;(F/'features.npy.partial').replace(F/'features.npy');seq[['sequence_sha256']].to_parquet(F/'feature_index.parquet',index=False);a=np.load(F/'features.npy',mmap_mode='r');assert np.isfinite(a[:,pcdim:]).all();atomic_json(done,dict(status='PASS',rows=len(seq),columns=2406,feature_matrix_sha256=sha256(F/'features.npy'),feature_index_sha256=sha256(F/'feature_index.parquet'),feature_spec_sha256=sha256(F/'feature_spec.json'),source_sequence_snapshot_sha256=sha256(U/'data/sequence_snapshot.json'),cache_manifest_sha256=sha256(F/'cache_manifest.json'),new_native_manifest_sha256=sha256(F/'new_native/manifest.json'),private_training_inputs=False));print('PUBLIC_FEATURES_ASSEMBLED',a.shape,flush=True)
