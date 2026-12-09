"""Portable public24 inference; outputs rank identical sequences together."""
from pathlib import Path
import argparse,json,os,sys,importlib.metadata
os.environ.setdefault('PYTHONDONTWRITEBYTECODE','1')
import numpy as np,pandas as pd,joblib
from Bio import SeqIO
from omvseq.curation.sequence import normalize
from omvseq.features.physicochemical import matrix
from omvseq.features.native_esm import NativeESM
from omvseq.storage import sha256,atomic_json

def verify(bundle):
 freeze=json.loads((bundle/'FREEZE.json').read_text())
 for name,h in freeze['files'].items():
  p=(bundle/name).resolve()
  if not p.is_relative_to(bundle) or not p.is_file() or sha256(p)!=h:raise RuntimeError('Bundle integrity mismatch: '+name)
 return freeze

def main():
 p=argparse.ArgumentParser(description='OMVSeq public24:rank proteins for OMV proteomic support')
 p.add_argument('--bundle',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--fasta',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--threads',type=int,default=8);p.add_argument('--batch-size',type=int,default=8)
 a=p.parse_args();bundle=a.bundle.resolve();out=a.out.resolve()
 if out.is_relative_to(bundle):raise ValueError('Write predictions outside the frozen bundle')
 if a.threads<1 or a.batch_size<1:raise ValueError('Thread and batch sizes must be positive')
 info=verify(bundle);pinned=json.loads((bundle/'software_versions.json').read_text())
 for name,version in pinned.items():
  if importlib.metadata.version(name)!=version:raise RuntimeError('Pinned runtime mismatch: '+name)
 spec=json.loads((bundle/'feature_spec.json').read_text());pin=json.loads((bundle/'encoder/pin.json').read_text());encoder=NativeESM(bundle,pin,threads=a.threads);model=joblib.load(bundle/'classifier/model.joblib');rows=[];seq={}
 for r in SeqIO.parse(a.fasta,'fasta'):
  n=normalize(str(r.seq));rows.append(dict(protein_id=r.id,description=r.description,sequence_sha256=n['sequence_sha256'],length=n['length'],quality_flags=n['quality_flags'],status='PENDING' if n['valid'] else 'INVALID_SEQUENCE'))
  if n['valid']:seq[n['sequence_sha256']]=n['normalized_sequence']
 if not rows:raise ValueError('No FASTA records found')
 scores={};ids=sorted(seq);train=set(model.training_ids_);positive=set(model.positive_ids_)
 for start in range(0,len(ids),a.batch_size):
  hs=ids[start:start+a.batch_size];pc,names=matrix([seq[h] for h in hs]);esm=encoder.encode([seq[h] for h in hs],batch_size=1,token_budget=4096).astype(np.float16).astype(np.float32).reshape(len(hs),-1);x=np.concatenate([pc,esm],axis=1);names += [f'esm_{part}_{i:04d}' for part in ['global','N128','C128'] for i in range(640)]
  if names!=spec['names']:raise RuntimeError('Feature definitions differ from training')
  s,sd=model.predict(x);z=model.preprocessor_.transform(x[:,model.columns_]);distance=np.sqrt(np.mean(z*z,axis=1))
  for j,h in enumerate(hs):scores[h]=(float(s[j]),float(sd[j]),float(distance[j]))
  print(f'Encoded {min(start+a.batch_size,len(ids))}/{len(ids)} unique sequences',flush=True)
 ranked=sorted(scores,key=lambda h:(-scores[h][0],h));ranks={h:i+1 for i,h in enumerate(ranked)};k5=int(np.ceil(.05*len(ranked)));k10=int(np.ceil(.1*len(ranked)))
 for row in rows:
  h=row['sequence_sha256'];row.update(seen_in_public_training=h in train,known_public_positive=h in positive)
  if h not in scores:continue
  s,sd,d=scores[h];flags=[]
  if sum(c not in 'ACDEFGHIKLMNPQRSTVWY' for c in seq[h])/len(seq[h])>.01:flags.append('LOW_SEQUENCE_QUALITY')
  if not model.training_length_range_[0]<=row['length']<=model.training_length_range_[1]:flags.append('EXTREME_LENGTH')
  if d>model.applicability_distance_threshold_:flags.append('DISTANT_FROM_TRAINING')
  if sd>model.disagreement_threshold_:flags.append('ENSEMBLE_DISAGREEMENT')
  row.update(association_score=s,ensemble_sd=sd,rank=ranks[h],top5percent=ranks[h]<=k5,top10percent=ranks[h]<=k10,applicability_flags=';'.join(flags),status='OK')
 frame=pd.DataFrame(rows).sort_values(['rank','sequence_sha256','protein_id'],na_position='last',kind='stable') if scores else pd.DataFrame(rows)
 out.parent.mkdir(parents=True,exist_ok=True);part=out.with_suffix(out.suffix+'.partial');frame.to_csv(part,sep='\t',index=False);part.replace(out)
 for fraction in [5,10]:
  target=out.with_name(out.stem+'_top'+str(fraction)+out.suffix);sub=frame.loc[frame.status.eq('OK') & frame['top'+str(fraction)+'percent'].fillna(False)] if scores else frame.iloc[:0];sub.to_csv(target,sep='\t',index=False)
 atomic_json(out.with_suffix(out.suffix+'.json'),dict(model_version=info['version'],input_sha256=sha256(a.fasta),bundle_freeze_sha256=sha256(bundle/'FREEZE.json'),records=len(rows),unique_valid_sequences=len(seq),invalid_records=int(frame.status.eq('INVALID_SEQUENCE').sum()),ranking_scope='unique valid amino-acid sequences in supplied FASTA',score='OMV proteomic support ranking score',top5_unique_sequences=k5,top10_unique_sequences=k10,offline_encoder=True))
if __name__=='__main__':main()
