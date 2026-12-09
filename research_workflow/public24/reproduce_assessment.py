from pathlib import Path
import sys,json,argparse
import numpy as np,pandas as pd
from metrics import metric,boot_metrics,holm

def main():
 p=argparse.ArgumentParser();p.add_argument('--package',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--out',type=Path,required=True);a=p.parse_args();root=a.package.resolve();out=a.out.resolve()
 if out.is_relative_to(root):raise ValueError('Write results outside the frozen validation package')
 import hashlib
 lock=json.loads((root/'VALIDATION_FREEZE.json').read_text())
 for name,h in lock['files'].items():
  f=root/name
  if hashlib.sha256(f.read_bytes()).hexdigest()!=h:raise RuntimeError('Checksum mismatch:'+name)
 labels=pd.read_parquet(root/'data/panels.parquet');scores=pd.read_parquet(root/'data/all_model_scores.parquet');hom=pd.read_parquet(root/'data/homology_baseline.parquet');groups=pd.read_parquet(root/'data/target_homology_groups.parquet');frame=labels.loc[labels.reference.eq('RefSeq')].merge(scores,on='sequence_sha256',validate='one_to_one').merge(hom,on='sequence_sha256',validate='one_to_one').merge(groups,on='sequence_sha256',validate='one_to_one').sort_values('sequence_sha256').reset_index(drop=True);models=list(json.loads((root/'provenance/PREDICTIONS_LOCK.json').read_text())['models'])+['sequence_homology'];results={m:metric(frame.observed_union,frame[m],frame.sequence_sha256) for m in models};B,design=boot_metrics(frame.observed_union,{m:frame[m].to_numpy() for m in models},frame.sequence_sha256,frame.homology_group);pairs=[]
 for m in models:
  if m in ['public24_selected','public24_Xanthomonas_heldout']:continue
  for j,q in enumerate([.05,.1]):
   d=B['public24_selected'][:,j,0]-B[m][:,j,0];d=d[np.isfinite(d)];lo,hi=np.quantile(d,[.025,.975]);pv=min(1.,2*min((np.sum(d<=0)+1)/(len(d)+1),(np.sum(d>=0)+1)/(len(d)+1)));key='top'+str(int(q*100));pairs.append(dict(comparator=m,fraction=q,delta_hits=results['public24_selected'][key]['hits']-results[m][key]['hits'],lower95=float(lo),upper95=float(hi),bootstrap_tail_p=pv))
 for row,pv in zip(pairs,holm([r['bootstrap_tail_p'] for r in pairs])):row['p_holm']=float(pv)
 original=json.loads((root/'evaluation/final_metrics.json').read_text());assert results['public24_selected']['top5']==original['selected_primary']['top5'];expected=pd.read_csv(root/'evaluation/paired_model_comparisons.tsv',sep='\t').set_index(['comparator','fraction'])
 for row in pairs:
  old=expected.loc[(row['comparator'],row['fraction'])];assert abs(row['p_holm']-old.p_holm)<1e-12;assert abs(row['lower95']-old.lower95)<1e-12;assert abs(row['upper95']-old.upper95)<1e-12
 out.mkdir(parents=True,exist_ok=True);(out/'recomputed_primary.json').write_text(json.dumps(dict(status='PASS_EXACT_PRIMARY_METRICS_AND_PAIRED_INTERVALS',results=results,comparisons=pairs,bootstrap=design),indent=2));print('PASS:primary metrics and paired intervals reproduced')
if __name__=='__main__':main()
