from pathlib import Path
import sys,json,time,subprocess,collections
import numpy as np,pandas as pd
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import atomic_json,sha256
U=Path(__file__).resolve().parents[1];sys.path.insert(0,str(U/'source'));from evaluate_public_development import CONFIGS
obs=pd.read_parquet(U/'data/observations.parquet');genera=sorted(obs.loc[obs.study_is_A_reference,'genus'].unique());pending=[];complete=[];active={};driver=U/'source/evaluate_public_development.py';driverhash=sha256(driver)
for genus in genera:
 p=U/'evaluation/public_development'/genus/'fold_complete.json'
 if p.exists():
  m=json.loads(p.read_text());assert m['driver_sha256']==driverhash
  for name,h in m['metrics_sha256'].items():assert sha256(p.parent/name/'metrics.json')==h
  complete.append(genus)
 else:pending.append(genus)
print('PUBLIC_CV_PARALLEL_START','folds',len(genera),'resumed',len(complete),'concurrency',5,flush=True)
while pending or active:
 while pending and len(active)<5:
  genus=pending.pop(0);folder=U/'evaluation/public_development'/genus;folder.mkdir(parents=True,exist_ok=True);log=open(folder/'driver.log','ab');proc=subprocess.Popen([sys.executable,'-B',str(driver),'--fold',genus],cwd=R,stdout=log,stderr=subprocess.STDOUT,start_new_session=True);active[genus]=(proc,log);print('FOLD_STARTED',genus,proc.pid,flush=True)
 for genus,(proc,log) in list(active.items()):
  if proc.poll() is None:continue
  log.close();assert proc.returncode==0,(genus,proc.returncode);p=U/'evaluation/public_development'/genus/'fold_complete.json';m=json.loads(p.read_text());assert m['driver_sha256']==driverhash;complete.append(genus);del active[genus];print('FOLD_DONE',genus,len(complete),'/',len(genera),flush=True)
 atomic_json(U/'evaluation/public_development_progress.json',dict(completed_genus_folds=len(complete),total_genus_folds=len(genera),active_genera=list(active),pending_genera=pending,completed_cells=len(complete)*len(CONFIGS)))
 if active:time.sleep(5)
records=[];audits=[]
for genus in genera:
 folder=U/'evaluation/public_development'/genus;m=json.loads((folder/'fold_complete.json').read_text());audits.append(m['audit'])
 for cfg in CONFIGS:
  p=folder/cfg['name']/'metrics.json';assert sha256(p)==m['metrics_sha256'][cfg['name']];records.append(json.loads(p.read_text()))
summary=[]
for cfg in CONFIGS:
 rows=[r for r in records if r['candidate']==cfg['name'] and r['primary_eligible']];assert len(rows)>=5;summary.append(dict(candidate=cfg['name'],eligible_genera=len(rows),macro_AP=float(np.mean([r['A']['AP'] for r in rows])),macro_EF5=float(np.mean([r['A']['top5']['EF'] for r in rows])),macro_EF10=float(np.mean([r['A']['top10']['EF'] for r in rows])),macro_support_rate5=float(np.mean([r['A']['top5']['support_rate'] for r in rows]))))
order={'AB_B050':0,'AB_FUSION050':1,'AB_B025':2,'AB_B100':3};eligible=[r for r in summary if r['candidate'] in order];best=sorted(eligible,key=lambda r:(-r['macro_AP'],-r['macro_EF5'],order[r['candidate']]))[0];selection=dict(status='PUBLIC_ONLY_MODEL_SELECTION_LOCKED_BEFORE_NEW_PRIVATE_PREDICTIONS',selected_candidate=best['candidate'],selected_config=next(c for c in CONFIGS if c['name']==best['candidate']),selection_metrics=best,all_public_development_summaries=summary,protocol_sha256=sha256(U/'protocol/public_training_private_evaluation_v1.json'),driver_sha256=driverhash,parallel_wrapper_sha256=sha256(Path(__file__)),private_outcomes_used=False,private_predictions_seen_for_this_version=False,public_development_is_not_independent_confirmatory_test=True);atomic_json(U/'models/public_selection_lock.json',selection);atomic_json(U/'evaluation/public_development_summary.json',dict(status='COMPLETE',records=records,summary=summary,fold_audits=audits,selection=selection));pd.DataFrame(summary).to_csv(U/'evaluation/public_development_summary.tsv',sep='\t',index=False);print('PUBLIC_SELECTION_LOCKED',json.dumps(selection),flush=True)
