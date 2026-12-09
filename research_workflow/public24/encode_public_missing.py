from pathlib import Path
import os,sys,json,hashlib,time,multiprocessing
os.environ.update(OMP_NUM_THREADS='6',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
import numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor,as_completed
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'))
from omvseq.storage import Storage,atomic_json,sha256
D=Path(__file__).resolve().parents[1];F=D/'features/new_native';F.mkdir(parents=True,exist_ok=True)
PIN=json.loads((R/'locks/esm2_150m_native.json').read_text())
def init():
 global encoder
 from omvseq.features.native_esm import NativeESM
 encoder=NativeESM(R,PIN,threads=6)
def work(task):
 i,ids,seqs=task;arr=encoder.encode(seqs,batch_size=4,token_budget=4096,window_size=1000,overlap=128,terminal=128).astype(np.float16)
 if not np.isfinite(arr).all():raise ValueError('Non-finite representations')
 path=F/f'shard_{i:04d}.npy';part=path.with_suffix('.npy.partial')
 with part.open('wb') as f:np.save(f,arr,allow_pickle=False)
 part.replace(path)
 rec={'ids':ids,'path':path.name,'sha256':sha256(path),'shape':list(arr.shape),'dtype':'float16','input_digest':hashlib.sha256('\n'.join(ids).encode()).hexdigest()};atomic_json(path.with_suffix('.json'),rec)
 return rec
if __name__=='__main__':
 s=Storage(R);seq=pd.read_parquet(D/'features/missing_sequences.parquet').sort_values('sequence_sha256');old=pd.read_parquet(R/'features/embeddings/esm2_150m_native/index.parquet')
 oldids=set(old.sequence_sha256);seq=seq.loc[~seq.sequence_sha256.isin(oldids)].reset_index(drop=True)
 tasks=[];done=[]
 for i,start in enumerate(range(0,len(seq),64)):
  chunk=seq.iloc[start:start+64];ids=chunk.sequence_sha256.tolist();p=F/f'shard_{i:04d}.json'
  if p.exists():
   rec=json.loads(p.read_text());assert rec['ids']==ids and sha256(F/rec['path'])==rec['sha256'];done.append(rec)
  else:tasks.append((i,ids,chunk.normalized_sequence.tolist()))
 context={'encoder_pin_sha256':sha256(R/'locks/esm2_150m_native.json'),'adapter_sha256':sha256(R/'src/omvseq/features/native_esm.py'),'source_sequences_sha256':sha256(D/'features/missing_sequences.parquet'),'missing_sequences':len(seq),'cached_sequence_overlap':len(oldids.intersection(set(pd.read_parquet(D/'features/missing_sequences.parquet').sequence_sha256))),'workers':8,'threads_per_worker':6,'labels_accessed':False,'global_N128_C128':True,'window':1000,'overlap':128,'dtype':'float16'}
 cp=F/'context.json'
 if cp.exists():assert json.loads(cp.read_text())==context
 else:atomic_json(cp,context)
 print('ENCODING',context,'pending_chunks',len(tasks),flush=True)
 started=time.time()
 with s.reserve('public-source-expansion-ESM',1_000_000_000,[F]) as job:
  with ProcessPoolExecutor(max_workers=8,mp_context=multiprocessing.get_context('spawn'),initializer=init) as pool:
   fs=[pool.submit(work,t) for t in tasks]
   for future in as_completed(fs):
    done.append(future.result());s.heartbeat(job);atomic_json(F/'progress.json',{'completed_chunks':len(done),'total_chunks':(len(seq)+63)//64,'completed_sequences':sum(len(x['ids']) for x in done),'elapsed_seconds':time.time()-started});print('DONE',len(done),'sequences',sum(len(x['ids']) for x in done),flush=True)
 atomic_json(F/'manifest.json',{'status':'PASS','context':context,'shards':sorted(done,key=lambda z:z['path']),'rows':len(seq),'elapsed_seconds':time.time()-started})
 print('COMPLETE',len(seq),flush=True)
