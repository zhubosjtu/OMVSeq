#!/usr/bin/env python3
"""OMVSeq research screening: proteome FASTA -> ranked candidates and top5/top10 lists."""
from pathlib import Path
from argparse import ArgumentParser,Namespace
import csv,json,hashlib,math,os,sys

def digest(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
 return h.hexdigest()

def write_json(path,obj):
 temp=path.with_name(path.name+'.partial');temp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n');temp.replace(path)

def select_unique(rows):
 unique={};invalid=[]
 for row in rows:
  try:score=float(row['association_score'])
  except (ValueError,TypeError):score=math.nan
  if row['status']!='OK' or not math.isfinite(score):invalid.append(row);continue
  h=row['sequence_sha256']
  if h not in unique:unique[h]=dict(row,protein_ids=set(),_score=score)
  if abs(unique[h]['_score']-score)>1e-12:raise ValueError('One sequence has inconsistent source scores')
  unique[h]['protein_ids'].add(row['protein_id'])
 ordered=sorted(unique.values(),key=lambda r:(-r['_score'],r['sequence_sha256']))
 for rank,row in enumerate(ordered,1):
  row['protein_id']=min(row['protein_ids']);row['protein_ids']=';'.join(sorted(row['protein_ids']));row['rank']=rank;row['selected_fraction']=rank/len(ordered);del row['_score']
 return ordered,invalid

def export(predictions,out,bundle,metadata,context):
 with predictions.open(newline='') as f:reader=csv.DictReader(f,delimiter='\t');fields=list(reader.fieldnames or []);rows=list(reader)
 required={'protein_id','sequence_sha256','association_score','status'}
 if not required.issubset(fields):raise ValueError('Input must be the standard frozen OMVSeq prediction TSV')
 ordered,invalid=select_unique(rows);n=len(ordered);fields=['rank','protein_ids','selected_fraction']+[x for x in fields if x not in ['rank','protein_ids','selected_fraction']]
 outputs={}
 def save(name,items):
  path=out/name;temp=path.with_name(path.name+'.partial')
  with temp.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(items)
  temp.replace(path);outputs[name]=digest(path)
 save('ranking_all.tsv',ordered)
 for q,name in [(.05,'candidates_top5.tsv'),(.10,'candidates_top10.tsv')]:save(name,ordered[:max(1,math.ceil(q*n))] if n else [])
 if invalid:save('unscored_inputs.tsv',invalid)
 summary=dict(status='COMPLETE',model_version=metadata['model_version'],input_records=len(rows),unique_scored_sequences=n,unscored_records=len(invalid),top5_count=max(1,math.ceil(.05*n)) if n else 0,top10_count=max(1,math.ceil(.10*n)) if n else 0,ranking_scope='Unique scorable protein sequences in the supplied proteome',recommendation='Use top5 for priority experiments; top10 for broader candidate discovery',source_prediction_sha256=digest(predictions),bundle_marker_sha256=digest(bundle/'FREEZE.json'),context=context,outputs=outputs)
 write_json(out/'screening_summary.json',summary)
 print(f'OMVSeq {summary["model_version"]}: {n} unique protein sequences ranked. Top5: {summary["top5_count"]}; top10: {summary["top10_count"]}. Output: {out}',flush=True)
 return summary

def main():
 p=ArgumentParser(description='Rank a complete bacterial proteome and export top5/top10 OMV candidates.')
 source=p.add_mutually_exclusive_group(required=True);source.add_argument('--proteome',type=Path,help='Complete protein FASTA');source.add_argument('--predictions',type=Path,help='Existing frozen OMVSeq prediction TSV with its metadata JSON')
 p.add_argument('--bundle',type=Path,required=True,help='Frozen model directory containing FREEZE.json');p.add_argument('--out-dir',type=Path,required=True);p.add_argument('--threads',type=int,default=8);p.add_argument('--resume',action='store_true');a=p.parse_args()
 bundle=a.bundle.resolve();out=a.out_dir.resolve();marker=json.loads((bundle/'FREEZE.json').read_text());assert marker['status']=='FROZEN_RESEARCH_MODEL'
 if out.is_relative_to(bundle):raise ValueError('Choose a results directory outside the model directory')
 source_path=(a.proteome or a.predictions).resolve();source_hash=digest(source_path);context=dict(source_sha256=source_hash,source_type='proteome' if a.proteome else 'predictions',bundle_marker_sha256=digest(bundle/'FREEZE.json'),screening_implementation_sha256=digest(Path(__file__)))
 out.mkdir(parents=True,exist_ok=True);done=out/'screening_summary.json'
 if done.exists():
  old=json.loads(done.read_text())
  if a.resume and old['context']==context and all((out/name).is_file() and digest(out/name)==h for name,h in old['outputs'].items()):print('Verified completed OMVSeq screening; no new inference.',flush=True);return
  raise FileExistsError('Results already exist; use --resume for the same inputs or choose another output directory')
 if a.proteome:
  predictions=out/'source_predictions.tsv';meta_path=predictions.with_suffix('.tsv.metadata.json');reuse=False
  if a.resume and predictions.exists() and meta_path.exists():
   old=json.loads(meta_path.read_text());reuse=old.get('input_sha256')==source_hash and old.get('bundle_marker_sha256')==context['bundle_marker_sha256']
  if not reuse:
   from omvseq.inference.pipeline import predict
   predict({},Namespace(bundle=str(bundle),fasta=str(source_path),out=str(predictions),batch_size=8,threads=a.threads))
 else:predictions=source_path;meta_path=source_path.with_suffix(source_path.suffix+'.metadata.json')
 metadata=json.loads(meta_path.read_text())
 if metadata['bundle_marker_sha256']!=context['bundle_marker_sha256']:raise ValueError('Predictions belong to a different frozen model')
 export(predictions,out,bundle,metadata,context)
if __name__=='__main__':main()
