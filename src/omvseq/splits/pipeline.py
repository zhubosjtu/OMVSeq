from __future__ import annotations
import hashlib,json,pathlib,shutil
import numpy as np,pandas as pd
from ..storage import Storage,atomic_json,sha256
from ..stages import stage
from ..tables import write

class UnionFind:
    def __init__(self,values): self.parent={x:x for x in values}
    def find(self,x):
        while self.parent[x]!=x:
            self.parent[x]=self.parent[self.parent[x]]; x=self.parent[x]
        return x
    def union(self,a,b):
        a=self.find(a); b=self.find(b)
        if a!=b: self.parent[max(a,b)]=min(a,b)

def graph_groups(ids,hits,identity=.30,coverage=.80):
    uf=UnionFind(ids)
    for row in hits.itertuples(index=False):
        if row.fident>=identity and row.qcov>=coverage and row.tcov>=coverage: uf.union(row.query,row.target)
    return {x:uf.find(x) for x in ids}

def aggregate(obs):
    if obs.empty: return pd.DataFrame(columns=['sequence_sha256','observed_omv_A','observed_omv_AB','genus','study_group','reference_id','homology_group'])
    if obs.sequence_sha256.is_unique:
        return obs[['sequence_sha256','observed_omv_A','observed_omv_AB','genus','study_group','reference_id','homology_group']].sort_values('sequence_sha256').reset_index(drop=True)
    reducers={k:'max' for k in ['observed_omv_A','observed_omv_AB']}
    for k in ['genus','study_group','reference_id']: reducers[k]=lambda x:';'.join(sorted(set(x)))
    reducers['homology_group']='first'
    return obs.groupby('sequence_sha256',as_index=False).agg(reducers)

def partition(obs,train_mask,test_mask):
    te=aggregate(obs.loc[test_mask]); tr=aggregate(obs.loc[train_mask]); tr=tr.loc[~tr.sequence_sha256.isin(te.sequence_sha256)].copy()
    assert not set(tr.sequence_sha256)&set(te.sequence_sha256)
    return tr,te

def group_folds(obs,k=5,seed=42):
    a=aggregate(obs); g=a.groupby('homology_group').agg(n=('sequence_sha256','size'),p=('observed_omv_A' if a.observed_omv_A.sum()>0 else 'observed_omv_AB','sum')); rng=np.random.default_rng(seed)
    g['tie']=rng.random(len(g)); g=g.sort_values(['p','n','tie'],ascending=[False,False,True]); totals=np.zeros((k,2)); mapping={}
    for group,row in g.iterrows():
        fold=min(range(k),key=lambda i:(totals[i,1],totals[i,0],i)) if row.p>0 else min(range(k),key=lambda i:(totals[i,0],totals[i,1],i))
        mapping[group]=fold; totals[fold]+=[row.n,row.p]
    return mapping

def annotate(df,benchmark,outer,role,scope):
    df=df.copy(); df['benchmark']=benchmark; df['outer_fold']=str(outer); df['role']=role; df['label_scope']=scope; df['background_panel_id']=f'{benchmark}_{outer}'; df['observed_omv']=df.observed_omv_A.astype(int)
    return df

def build(c,a=None):
    root=pathlib.Path(c['_root']); s=Storage(root); seq=pd.read_parquet(root/'data/curated/sequences.parquet'); obs=pd.read_parquet(root/'data/curated/observations.parquet')
    if (root/'runs/outer_unsealed.json').exists(): raise RuntimeError('Outer test already unsealed; new split requires a new dataset/evaluation version')
    lock=root/'locks/mmseqs.json'
    if not lock.exists() or not shutil.which('mmseqs'): raise RuntimeError('Fixed MMseqs2 required; random protein splits are not a substitute')
    with stage(c,'P3','omvseq split --config configs/project.yaml',inputs=[root/'data/curated/snapshot.json',root/'preregistration/evaluation_policy.json',lock]) as result:
        fasta=root/'features/indexes/sequences.faa'; fasta.parent.mkdir(parents=True,exist_ok=True)
        with fasta.open('w') as f:
            for row in seq.itertuples(index=False): f.write('>'+row.sequence_sha256+'\n'+row.normalized_sequence+'\n')
        cols=['query','target','fident','qcov','tcov','alnlen','evalue','bits']; frames=[]; search_records=[]
        for name,bias in [('primary',1),('independent_audit',0)]:
            out=root/f'features/indexes/hits_{name}.tsv'; meta=out.with_suffix('.manifest.json'); key={'sequence_sha256':sha256(fasta),'mmseqs':json.loads(lock.read_text()),'max_seqs':len(seq),'sensitivity':7.5,'comp_bias_corr':bias,'alignment_mode':3,'evalue':.001}
            if not (out.exists() and meta.exists() and json.loads(meta.read_text()).get('key')==key and json.loads(meta.read_text()).get('sha256')==sha256(out)):
                cmd=['mmseqs','easy-search',str(fasta),str(fasta),str(out),str(root/'tmp'/('mmseqs_'+name)),'--threads',str(c['compute']['cpu_threads']),'-s','7.5','--min-seq-id','0','-c','0','--alignment-mode','3','--max-seqs',str(len(seq)),'--comp-bias-corr',str(bias),'--format-output',','.join(cols),'-e','0.001','--split-memory-limit','16G']
                rec=s.run(cmd,stage='P3-MMseqs',peak=12_000_000_000,log=f'reports/mmseqs_{name}.log',timeout=7200); search_records.append(rec)
                atomic_json(meta,{'key':key,'sha256':sha256(out),'command':cmd})
            h=pd.read_csv(out,sep='\t',names=cols); counts=h.groupby('query').target.nunique();
            if (counts>len(seq)).any(): raise RuntimeError('MMseqs result count inconsistent with full target database')
            frames.append(h)
        hits=pd.concat(frames,ignore_index=True).drop_duplicates(['query','target','fident','qcov','tcov']); groups=graph_groups(seq.sequence_sha256.tolist(),hits); groups50=graph_groups(seq.sequence_sha256.tolist(),hits,.50)
        groupdf=pd.DataFrame({'sequence_sha256':seq.sequence_sha256,'homology_group':[groups[x] for x in seq.sequence_sha256],'homology_group_50':[groups50[x] for x in seq.sequence_sha256]})
        outpaths=[write(groupdf,root/'data/curated/homology_groups.parquet')]; obs=obs.merge(groupdf[['sequence_sha256','homology_group']],on='sequence_sha256',validate='many_to_one'); outputs=[]; audits=[]; states=[]
        primary=bool(json.loads((root/'data/curated/snapshot.json').read_text())['start_gate_passed']); label='observed_omv_A' if primary else 'observed_omv_AB'
        for benchmark in ['H','S','G','H50']:
            if benchmark=='H50': obs=obs.drop(columns='homology_group').merge(groupdf[['sequence_sha256','homology_group_50']].rename(columns={'homology_group_50':'homology_group'}),on='sequence_sha256',validate='many_to_one')
            if benchmark in ['H','H50']:
                assignments=None
                for k in [5,4,3]:
                    candidate=group_folds(obs,k); testcounts=[obs.loc[obs.homology_group.map(candidate).eq(i)&obs[label].eq(1),'homology_group'].nunique() for i in range(k)]
                    if min(testcounts)>=10: assignments=candidate; break
                if assignments is None:
                    states.append({'benchmark':'H','status':'DESCRIPTIVE_ONLY','reason':'Fewer than 10 positive homology groups in every allowed outer fold'}); continue
                keys=list(range(k)); col='homology_group'; membership=obs.homology_group.map(assignments)
            else:
                col='study_group' if benchmark=='S' else 'genus'; keys=sorted(obs[col].unique()); membership=obs[col]
            bench=[]
            for outer in keys:
                testmask=membership.eq(outer); trainmask=~testmask; tr,te=partition(obs,trainmask,testmask)
                exact=len(set(tr.sequence_sha256)&set(te.sequence_sha256)); overlap=len(set(tr.homology_group)&set(te.homology_group)) if benchmark in ['H','H50'] else len(set(obs.loc[trainmask,col])&set(obs.loc[testmask,col]))
                if exact or overlap: raise RuntimeError(f'{benchmark} mandatory split intersection nonzero')
                scope=f'{benchmark}:{outer}:training-sources-only'; part=pd.concat([annotate(tr,benchmark,outer,'train',scope),annotate(te,benchmark,outer,'test',scope)],ignore_index=True); bench.append(part)
                positive_groups=te.loc[te[label].eq(1),'homology_group'].nunique(); status=('AVAILABLE_A_PRIMARY' if primary else 'AVAILABLE_AB_EXPLORATORY') if tr[label].sum()>0 and len(tr)>0 and te[label].sum()>0 else 'INSUFFICIENT_TRAINING_GROUPS'
                states.append({'benchmark':benchmark,'outer_fold':str(outer),'status':status,'train_candidates':len(tr),'test_candidates':len(te),'test_A_positives':int(te.observed_omv_A.sum()),'test_AB_positives':int(te.observed_omv_AB.sum()),'test_positive_homology_groups':int(positive_groups),'primary_G_eligible':bool(benchmark=='G' and te.observed_omv_A.sum()>=30 and positive_groups>=10)})
                innerobs=obs.loc[trainmask&obs.sequence_sha256.isin(tr.sequence_sha256)].copy(); inner=[]
                if benchmark in ['H','H50'] and len(innerobs):
                    for innerk in [3,2]:
                        imap=group_folds(innerobs,innerk,seed=42+int(outer)); im=innerobs.homology_group.map(imap)
                        if all(innerobs.loc[im.eq(i),label].sum()>0 and innerobs.loc[~im.eq(i),label].sum()>0 for i in range(innerk)): break
                    else: innerk=0
                    for i in range(innerk):
                        it,iv=partition(innerobs,~im.eq(i),im.eq(i)); ip=pd.concat([annotate(it,benchmark,outer,'train',scope),annotate(iv,benchmark,outer,'validation',scope)],ignore_index=True); ip['inner_fold']=i; inner.append(ip)
                elif len(innerobs):
                    vals=sorted(innerobs[col].unique())
                    if len(vals)>=2:
                        for i,value in enumerate(vals[:3]):
                            it,iv=partition(innerobs,~innerobs[col].eq(value),innerobs[col].eq(value))
                            if it[label].sum()>0 and iv[label].sum()>0:
                                ip=pd.concat([annotate(it,benchmark,outer,'train',scope),annotate(iv,benchmark,outer,'validation',scope)],ignore_index=True); ip['inner_fold']=i; inner.append(ip)
                if inner: outpaths.append(write(pd.concat(inner,ignore_index=True),root/f'splits/{benchmark}/inner_{outer}.parquet'))
                audits.append({'benchmark':benchmark,'outer_fold':str(outer),'exact_overlap_including_U':exact,'mandatory_group_overlap':overlap,'inner_folds':len(inner),'selection_policy':'inner grouped validation' if len(inner)>=2 else 'registered fixed C=1; no tuning'})
            if bench: outpaths.append(write(pd.concat(bench,ignore_index=True),root/f'splits/{benchmark}/outer.parquet'))
        # Audit union of separately run searches after final component construction.
        for row in hits.itertuples(index=False):
            if row.fident>=.30 and row.qcov>=.80 and row.tcov>=.80 and groups[row.query]!=groups[row.target]: raise RuntimeError('Residual predefined homology edge crosses components')
        audit={'mandatory_intersections_zero':True,'checks':audits,'states':states,'independent_searches':2,'maximum_returned_candidates_equals_database_size':len(seq),'identity_primary':.30,'coverage_both':.80,'mmseqs_version':json.loads(lock.read_text())['version'],'retrieval_limitations':'MMseqs is heuristic; independent composition-bias-disabled search added before split locking; no nominal candidate truncation. Short high-identity domain hits retained in hit tables.','Xanthomonas_publicly_validated':False,'primary_evidence_start_gate':primary,'AB_only_exploratory':not primary,'homology_groups':len(set(groups.values())),'homology_groups_50':len(set(groups50.values()))}
        atomic_json(root/'reports/split_audit.json',audit); outpaths.append(root/'reports/split_audit.json')
        atomic_json(root/'preregistration/split_lock.json',{'snapshot_sha256':sha256(root/'data/curated/snapshot.json'),'policy_sha256':sha256(root/'preregistration/evaluation_policy.json'),'files':{str(p.relative_to(root)):sha256(p) for p in outpaths}}); outpaths.append(root/'preregistration/split_lock.json')
        result.update(summary=f"Strict split pipeline complete for available real-data subset; H homology groups={len(set(groups.values()))}; S/G limitations explicitly recorded; primary A evidence gate={primary}",outputs=outpaths,metrics=audit)
    return audit
