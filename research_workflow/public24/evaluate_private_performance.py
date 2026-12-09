"""Fixed PXO99A assessment. No fitting, feature choice or threshold optimization."""
from pathlib import Path
import sys,json,time
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import average_precision_score,roc_auc_score
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'))
from omvseq.storage import Storage,atomic_json,sha256
U=Path(__file__).resolve().parents[1];O=U/'private';E=O/'evaluation';E.mkdir(exist_ok=True)
SEED=20261209;NBOOT=2000;FRACS=[.05,.1];SELECTED='public24_selected'
def holm(ps):
 p=np.array(ps,dtype=float);order=np.argsort(p,kind='stable');adj=np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p))));out=np.empty(len(p));out[order]=np.minimum(adj,1);return out

def rank(s,ids):return np.lexsort((np.asarray(ids,dtype=str),-np.asarray(s)))
def metric(y,s,ids):
 y=np.asarray(y,dtype=int);s=np.asarray(s,dtype=float);N=len(y);P=int(y.sum());r=rank(s,ids)
 z=dict(N=N,P=P,prevalence=P/N,AP=float(average_precision_score(y,s)) if P else None,ROC_AUC=float(roc_auc_score(y,s)) if 0<P<N else None)
 for q in FRACS:
  k=max(1,int(np.ceil(q*N)));hits=int(y[r[:k]].sum());lp=float(hypergeom.logsf(hits-1,N,P,k)) if P else 0.;pv=float(hypergeom.sf(hits-1,N,P,k)) if P else 1.
  z['top'+str(int(q*100))]=dict(k=k,hits=hits,support_rate=hits/k,recall=hits/P if P else None,EF=(hits/k)/(P/N) if P else None,p_vs_random=pv,log10_p_vs_random=lp/np.log(10),cutoff_score=float(s[r[k-1]]),tied_at_cutoff=int(np.sum(s==s[r[k-1]])))
 return z

def boot_metrics(y,scores,ids,groups):
 """Paired sampling of sequence-homology families; multiplicities expand each family."""
 y=np.asarray(y,dtype=int);codes,unique=pd.factorize(np.asarray(groups),sort=True);G=len(unique);rng=np.random.default_rng(SEED);orders={m:rank(s,ids) for m,s in scores.items()};out={m:np.full((NBOOT,2,2),np.nan) for m in scores};valid=0
 for b in range(NBOOT):
  counts=np.bincount(rng.integers(0,G,size=G),minlength=G);w=counts[codes];N=int(w.sum());P=int(w@y)
  if N==0 or P==0:continue
  valid+=1
  for m,r in orders.items():
   wr=w[r];cum=np.cumsum(wr)
   for j,q in enumerate(FRACS):
    k=max(1,int(np.ceil(q*N)));take=np.minimum(wr,np.maximum(0,k-(cum-wr)));hits=float(take@y[r]);rate=hits/k;out[m][b,j]=[rate,rate/(P/N)]
 return out,dict(draws=NBOOT,valid_draws=valid,seed=SEED,homology_families=G,cluster='MMseqs2 connected components,30%identity and80%bidirectional coverage,two composition-bias searches',method='Paired family bootstrap with replacement;all models share family multiplicities;topK recalculated including multiplicities',interpretation='Sequence-family sampling uncertainty;not biological-replicate uncertainty')

def main():
 predlock=json.loads((O/'predictions/PREDICTIONS_LOCK.json').read_text());lablock=json.loads((O/'labels/LABELS_LOCK.json').read_text());hm=json.loads((O/'homology/public_positive_manifest.json').read_text());gm=json.loads((O/'homology/target_manifest.json').read_text())
 assert predlock['scores_sha256']==sha256(O/'predictions/all_model_scores.parquet');assert lablock['predictions_lock_sha256']==sha256(O/'predictions/PREDICTIONS_LOCK.json');assert hm['scores_sha256']==sha256(O/'predictions/homology_baseline.parquet');assert gm['groups_sha256']==sha256(O/'data/target_homology_groups.parquet')
 for name,h in lablock['files'].items():assert sha256(O/'labels'/name)==h
 scores=pd.read_parquet(O/'predictions/all_model_scores.parquet').merge(pd.read_parquet(O/'predictions/homology_baseline.parquet'),on='sequence_sha256',validate='one_to_one').merge(pd.read_parquet(O/'data/target_homology_groups.parquet'),on='sequence_sha256',validate='one_to_one');panels=pd.read_parquet(O/'labels/panels.parquet');modelnames=list(predlock['models'])+['sequence_homology'];records=[]
 with Storage(R).reserve('PXO99A-frozen-performance-and-family-bootstrap',1_000_000_000,[E]):
  for reference,z in panels.groupby('reference',sort=True):
   frame=z.merge(scores,on='sequence_sha256',validate='one_to_one');assert len(frame)==len(z)
   for rule,prefix in [('strict','observed'),('author_sensitivity','author')]:
    for condition in ['union','Pre','After']:
     for m in modelnames:
      res=metric(frame[prefix+'_'+condition],frame[m],frame.sequence_sha256);records.append(dict(reference=reference,label_rule=rule,condition=condition,model=m,**res))
  # Multiple-testing families are separated by reference and peptide rule, not selected from outcomes.
  tests=[]
  for rec in records:
   for q in FRACS:
    key='top'+str(int(q*100));tests.append(dict(reference=rec['reference'],label_rule=rec['label_rule'],condition=rec['condition'],model=rec['model'],fraction=q,**rec[key]))
  tests=pd.DataFrame(tests)
  for _,ix in tests.groupby(['reference','label_rule']).groups.items():tests.loc[ix,'p_random_holm']=holm(tests.loc[ix,'p_vs_random'])
  tests.to_csv(E/'top_fraction_metrics.tsv',sep='\t',index=False);pd.DataFrame([{k:v for k,v in r.items() if not k.startswith('top')} for r in records]).to_csv(E/'ranking_metrics.tsv',sep='\t',index=False)
  primary=panels.loc[panels.reference.eq('RefSeq')].merge(scores,on='sequence_sha256',validate='one_to_one').sort_values('sequence_sha256').reset_index(drop=True);B,bootinfo=boot_metrics(primary.observed_union,{m:primary[m].to_numpy() for m in modelnames},primary.sequence_sha256,primary.homology_group);cis=[];deltas=[];comps=[m for m in modelnames if m not in [SELECTED,'public24_Xanthomonas_heldout']]
  for m,a in B.items():
   for j,q in enumerate(FRACS):
    for k,label in enumerate(['support_rate','EF']):
     lo,hi=np.nanquantile(a[:,j,k],[.025,.975]);cis.append(dict(model=m,condition='union',reference='RefSeq',label_rule='strict',fraction=q,metric=label,lower95=float(lo),upper95=float(hi)))
  for m in comps:
   for j,q in enumerate(FRACS):
    d=B[SELECTED][:,j,0]-B[m][:,j,0];d=d[np.isfinite(d)];lo,hi=np.quantile(d,[.025,.975]);p=min(1.,2*min((np.sum(d<=0)+1)/(len(d)+1),(np.sum(d>=0)+1)/(len(d)+1)));sel=next(r for r in records if r['reference']=='RefSeq' and r['label_rule']=='strict' and r['condition']=='union' and r['model']==SELECTED);old=next(r for r in records if r['reference']=='RefSeq' and r['label_rule']=='strict' and r['condition']=='union' and r['model']==m);key='top'+str(int(q*100));deltas.append(dict(selected_model=SELECTED,comparator=m,fraction=q,delta_support_rate=sel[key]['support_rate']-old[key]['support_rate'],delta_hits=sel[key]['hits']-old[key]['hits'],lower95=float(lo),upper95=float(hi),bootstrap_two_sided_tail_p=p,bootstrap_draws=len(d)))
  for row,p in zip(deltas,holm([r['bootstrap_two_sided_tail_p'] for r in deltas])):row['p_holm']=float(p)
  pd.DataFrame(cis).to_csv(E/'primary_family_bootstrap_CI.tsv',sep='\t',index=False);pd.DataFrame(deltas).to_csv(E/'paired_model_comparisons.tsv',sep='\t',index=False);atomic_json(E/'bootstrap_design.json',bootinfo)
  sensitivity=[]
  for label,mask in [('all',np.ones(len(primary),dtype=bool)),('exclude_exact_public_training',~primary.exact_sequence_in_public_training),('exclude_close80_public_positive_homologs',~primary.close80_public_positive_homolog),('no_returned_near30_public_positive_homolog',~primary.near30_public_positive_homolog)]:
   f=primary.loc[mask];p=int(f.observed_union.sum());sensitivity.append(dict(subset=label,status='EVALUABLE' if p>=10 else 'FEWER_THAN_10_POSITIVES_INTERPRET_DESCRIPTIVELY',**metric(f.observed_union,f[SELECTED],f.sequence_sha256))) if len(f) else sensitivity.append(dict(subset=label,status='EMPTY'))
  atomic_json(E/'homology_sensitivity.json',sensitivity)
  ann=pd.read_parquet(O/'data/RefSeq_gene_annotations.parquet');ranktable=primary.copy()
  for m in modelnames:
   rr=np.empty(len(primary),dtype=int);rr[rank(primary[m],primary.sequence_sha256)]=np.arange(1,len(primary)+1);ranktable[m+'_rank']=rr
  ranktable.to_parquet(E/'RefSeq_all_models_ranked.parquet',index=False);expanded=ranktable.merge(ann,on='sequence_sha256',how='left',validate='one_to_many');expanded.to_csv(E/'PXO99A_all_genes_ranked.tsv',sep='\t',index=False)
  for q in FRACS:
   k=int(np.ceil(q*len(primary)));table=expanded.loc[expanded[SELECTED+'_rank'].le(k)].sort_values([SELECTED+'_rank','locus_tag']);table.to_csv(E/('PXO99A_top'+str(int(q*100))+'percent_genes.tsv'),sep='\t',index=False)
  primaryresult=next(r for r in records if r['reference']=='RefSeq' and r['label_rule']=='strict' and r['condition']=='union' and r['model']==SELECTED)
  atomic_json(E/'all_metrics.json',records);atomic_json(E/'final_metrics.json',dict(status='COMPLETE_FIXED_PUBLIC_ONLY_MODEL_PRIVATE_ASSESSMENT',date_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),selected_primary=primaryresult,label_mapping=lablock['summaries'],paired_comparisons=deltas,homology_sensitivity=sensitivity,bootstrap=bootinfo,random_test='Exact hypergeometric survival probability,Holm within each(reference,label_rule)across models,conditions,topfractions',comparison_multiplicity='Holm across all primary RefSeq-union model-comparison/topfraction bootstrap tail tests',score_semantics='OMV proteomic support ranking;unobserved reference proteins are unlabelled',condition_design='One sample in PSB and one after6h XOM3;no treatment-effect inferential test',public_model_selection_used_private=False,previous_private_assessments_acknowledged=True,inputs={str(p.relative_to(U)):sha256(p) for p in [O/'predictions/PREDICTIONS_LOCK.json',O/'labels/LABELS_LOCK.json',O/'homology/public_positive_manifest.json',O/'homology/target_manifest.json',U/'protocol/public_training_private_evaluation_v1.json',Path(__file__)]},files={p.name:sha256(p) for p in E.iterdir() if p.is_file() and p.name!='final_metrics.json'}));print('PRIVATE_ASSESSMENT_COMPLETE',json.dumps(primaryresult),flush=True)
if __name__=='__main__':main()
