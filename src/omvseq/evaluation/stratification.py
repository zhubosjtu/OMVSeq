"""Descriptive strata keep the same full-panel top-K and candidate denominator."""
import json,math,pathlib
import numpy as np,pandas as pd
from ..features.pipeline import load_features
from ..models.pipeline import get_hits
from ..tables import write
from ..storage import atomic_json

def summarize(root,predictions):
    root=pathlib.Path(root); X,index,names=load_features(root); hits=get_hits(root); lock=json.loads((root/'preregistration/bias_analysis_lock.json').read_text()); rows=[]; coverage=[]; id_coverage=[];members=pd.read_parquet(root/'data/curated/memberships.parquet')
    for bench,benchpred in predictions.groupby('benchmark'):
        split=pd.read_parquet(root/f'splits/{bench}/outer.parquet')
        for fold,p in benchpred.groupby('outer_fold'):
            train=set(split.loc[split.outer_fold.astype(str).eq(str(fold))&split.role.eq('train'),'sequence_sha256']); train={h for h in train if X[index[h],names.index('ambiguous_fraction')]<=.01}; wanted=set(p.sequence_sha256)
            h=hits.loc[hits['query'].isin(wanted)&hits.target.isin(train)].copy(); h['weighted_identity']=h.fident*h[['qcov','tcov']].min(axis=1); nearest=h.groupby('query').weighted_identity.max().to_dict(); edges=next(x['train_quantile_edges'] for x in lock['training_only_thresholds'] if x['benchmark']==bench and x['fold']==str(fold) and x['kind']=='length')
            for (ref,model),panel in p.groupby(['reference_id','model']):
                panel=panel.copy(); n=len(panel); valid=np.isfinite(panel.score.to_numpy(dtype=float)); coverage.append({'benchmark':bench,'outer_fold':str(fold),'reference_id':ref,'model':model,'N':n,'scored':int(valid.sum()),'technical_failures':int((~valid).sum()),'technical_coverage':float(valid.mean()) if n else None})
                source_ids=members.loc[members.reference_id.eq(ref)&members.sequence_sha256.isin(panel.sequence_sha256),['protein_id','sequence_sha256']].merge(panel[['sequence_sha256','score']],on='sequence_sha256',how='left',validate='many_to_one')
                ambiguity=source_ids.groupby('protein_id').sequence_sha256.nunique();id_coverage.append(dict(benchmark=bench,outer_fold=str(fold),reference_id=ref,model=model,unique_sequence_candidates=n,source_identifier_rows=len(source_ids),unique_source_identifiers=int(source_ids.protein_id.nunique()),ambiguous_identifiers=int(ambiguity.gt(1).sum()),scored_identifier_rows=int(np.isfinite(source_ids.score.to_numpy(dtype=float)).sum()),technical_identifier_coverage=float(np.isfinite(source_ids.score.to_numpy(dtype=float)).mean()) if len(source_ids) else None))
                if not valid.all(): continue
                ordered=panel.sort_values(['score','sequence_sha256'],ascending=[False,True],kind='stable'); k=max(1,math.ceil(.05*n)); top=set(ordered.iloc[:k].sequence_sha256)
                panel['length_bin']=[str(int(np.searchsorted(edges,X[index[x],names.index('log_length')],side='right'))+1) for x in panel.sequence_sha256]
                def similarity_bin(seq):
                    v=nearest.get(seq,0.0)
                    return 'NO_RETURNED_HIT' if seq not in nearest else '<0.30' if v<.30 else '0.30–0.50' if v<.50 else '>=0.50'
                panel['nearest_returned_similarity_bin']=[similarity_bin(x) for x in panel.sequence_sha256]
                for kind in ['length_bin','nearest_returned_similarity_bin']:
                    for value,part in panel.groupby(kind):
                        m=int(part.observed_label.sum()); t=int(part.loc[part.sequence_sha256.isin(top),'observed_label'].sum()); rows.append({'benchmark':bench,'outer_fold':str(fold),'reference_id':ref,'model':model,'stratum_kind':kind,'stratum':value,'full_background_N':n,'full_background_K':k,'stratum_candidates':len(part),'stratum_known_positives':m,'topK_stratum_known_positives':t,'Recall_known_stratum_same_full_ranking':t/m if m else None,'EF_known_stratum_same_full_ranking':(t/k)/(m/n) if m else None,'status':'COMPLETE' if m else 'NO_KNOWN_POSITIVES'})
    paths=[write(pd.DataFrame(id_coverage),root/'reports/public_id_level_coverage.parquet'),write(pd.DataFrame(rows),root/'reports/stratified_public_metrics.parquet'),write(pd.DataFrame(coverage),root/'reports/technical_coverage.parquet')]
    groups=pd.read_parquet(root/'data/curated/homology_groups.parquet'); obs=pd.read_parquet(root/'data/curated/observations.parquet'); label='observed_omv_A' if obs.observed_omv_A.sum() else 'observed_omv_AB'; positive=set(obs.loc[obs[label].eq(1),'sequence_sha256']); counts=groups.loc[groups.sequence_sha256.isin(positive)].groupby('homology_group').size().sort_values(ascending=False)
    atomic_json(root/'reports/family_concentration.json',{'positive_homology_groups':len(counts),'unique_known_positive_sequences':len(positive),'largest_family_positive_sequences':int(counts.iloc[0]) if len(counts) else 0,'top10_family_positive_fraction':float(counts.iloc[:10].sum()/len(positive)) if positive else None,'top_families':{str(k):int(v) for k,v in counts.head(20).items()},'similarity_definition':'maximum returned fident * min(qcov,tcov) to any supervised training candidate; not a claim of no distant homology when no hit is returned','stratified_metric_denominator':'known-positive subgroup recovery in the original full background top-K, not a new per-stratum ranking'})
    return paths+[root/'reports/family_concentration.json']
