"""Secondary comparison on identical proteins with existing frozen human-EV scores."""
from pathlib import Path
import sys,json
import pandas as pd,numpy as np
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
U=Path(__file__).resolve().parents[1];sys.path.insert(0,str(U/'source'));from evaluate_private_performance import metric,boot_metrics,holm
O=U/'private';E=O/'evaluation/human_EV_matched';E.mkdir(exist_ok=True)
def main():
 assert (O/'evaluation/final_metrics.json').exists();plan=json.loads((U/'protocol/human_EV_secondary_comparison.json').read_text());frames=[];sourcecols={'ExoProPred_PXO99A_scores.csv':{'ML_score_unrounded':'ExoProPred_ML','hybrid_score':'ExoProPred_hybrid'},'ExoPred2021_reproduction_scores.csv':{'ExoPred2021_reproduction':'ExoPred2021_reproduction'},'Waury_reserved_scores.csv':{'Waury_RF_NSP3_recomputed':'Waury_RF_NSP3_reconstruction'}}
 for name,cols in sourcecols.items():
  rec=plan['source_predictions'][name];assert sha256(rec['path'])==rec['sha256'];f=pd.read_csv(rec['path'])[['sequence_sha256']+list(cols)].rename(columns=cols)
  for col in cols.values():f[col]=pd.to_numeric(f[col],errors='coerce')
  for col in cols.values():assert f.groupby('sequence_sha256')[col].nunique(dropna=True).max()<=1
  frames.append(f.drop_duplicates('sequence_sha256'))
 scores=pd.read_parquet(O/'predictions/all_model_scores.parquet')[['sequence_sha256','public24_selected']].merge(pd.read_parquet(O/'data/target_homology_groups.parquet'),on='sequence_sha256',validate='one_to_one');labels=pd.read_parquet(O/'labels/panels.parquet');models=['public24_selected','ExoProPred_ML','ExoProPred_hybrid','ExoPred2021_reproduction','Waury_RF_NSP3_reconstruction'];results=[];pairs=[];coverage=[]
 with Storage(R).reserve('public24-secondary-human-EV-matched-comparison',300_000_000,[E]):
  for reference,z in labels.groupby('reference',sort=True):
   f=z.merge(scores,on='sequence_sha256',validate='one_to_one')
   for frame in frames:f=f.merge(frame,on='sequence_sha256',how='left',validate='one_to_one')
   for m in models:coverage.append(dict(reference=reference,model=m,full_reference=len(f),finite_scores=int(np.isfinite(f[m]).sum())))
   f=f.loc[np.isfinite(f[models]).all(axis=1)].sort_values('sequence_sha256').reset_index(drop=True);assert len(f)>50 and f.observed_union.sum()>5
   f.to_parquet(E/(reference+'_common_scores.parquet'),index=False);rows={m:metric(f.observed_union,f[m],f.sequence_sha256) for m in models};results.extend(dict(reference=reference,model=m,**res) for m,res in rows.items());B,info=boot_metrics(f.observed_union,{m:f[m].to_numpy() for m in models},f.sequence_sha256,f.homology_group);part=[]
   for m in models[1:]:
    for j,q in enumerate([.05,.1]):
     d=B['public24_selected'][:,j,0]-B[m][:,j,0];d=d[np.isfinite(d)];lo,hi=np.quantile(d,[.025,.975]);p=min(1.,2*min((np.sum(d<=0)+1)/(len(d)+1),(np.sum(d>=0)+1)/(len(d)+1)));key='top'+str(int(q*100));part.append(dict(reference=reference,comparator=m,fraction=q,N=len(f),P=int(f.observed_union.sum()),delta_hits=rows['public24_selected'][key]['hits']-rows[m][key]['hits'],delta_support_rate=rows['public24_selected'][key]['support_rate']-rows[m][key]['support_rate'],lower95=float(lo),upper95=float(hi),bootstrap_tail_p=p))
   for row,p in zip(part,holm([r['bootstrap_tail_p'] for r in part])):row['p_holm']=float(p)
   pairs.extend(part)
  atomic_json(E/'metrics.json',results);pd.DataFrame(coverage).to_csv(E/'coverage.tsv',sep='\t',index=False);pd.DataFrame(pairs).to_csv(E/'paired_comparisons.tsv',sep='\t',index=False);flat=[]
  for row in results:
   for q in [5,10]:flat.append(dict(reference=row['reference'],model=row['model'],N=row['N'],P=row['P'],fraction=q/100,AP=row['AP'],**row['top'+str(q)]))
  pd.DataFrame(flat).to_csv(E/'top_fraction_metrics.tsv',sep='\t',index=False);atomic_json(E/'final.json',dict(status='COMPLETE_SECONDARY_MATCHED_PROTEIN_COMPARISON',plan_sha256=sha256(U/'protocol/human_EV_secondary_comparison.json'),primary_private_metrics_sha256=sha256(O/'evaluation/final_metrics.json'),results=results,comparisons=pairs,coverage=coverage,private_model_refitting=False,scope='Common finite-score proteins only;human scores reused from previously audited implementations;not a whole-proteome comparison',files={p.name:sha256(p) for p in E.iterdir() if p.is_file() and p.name!='final.json'}));print('HUMAN_EV_SECONDARY_COMPLETE',json.dumps(results),flush=True)
if __name__=='__main__':main()
