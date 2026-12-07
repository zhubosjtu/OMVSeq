"""Post-reveal homology audit, without training or selection."""
import json,os,pathlib,tempfile
import pandas as pd
from Bio import SeqIO
from ..curation.sequence import normalize
from ..storage import Storage,sha256,atomic_json

def audit_external(bundle,fasta,out,threads=8):
    bundle=pathlib.Path(bundle); out=pathlib.Path(out); binary=bundle/'homology/mmseqs'; reference=bundle/'homology/training_sequences.faa'; lock=bundle/'homology/tool_lock.json'
    if not all(p.exists() for p in [binary,reference,lock]): raise RuntimeError('Frozen offline homology assets missing; audit cannot be silently omitted')
    pin=json.loads(lock.read_text())
    if sha256(binary)!=pin['binary_sha256']: raise RuntimeError('Frozen homology tool hash mismatch')
    sequences={}
    for r in SeqIO.parse(str(fasta),'fasta'):
        n=normalize(str(r.seq))
        if n['valid']: sequences[n['sequence_sha256']]=n['normalized_sequence']
    train_ids={r.id for r in SeqIO.parse(reference,'fasta')}; project=os.environ.get('OMVSEQ_ROOT'); account=pathlib.Path(project).resolve() if project and out.resolve().is_relative_to(pathlib.Path(project).resolve()) else out.resolve(); store=Storage(account,min_free=0)
    peak=500_000_000+len(sequences)*len(train_ids)*400+sum(map(len,sequences.values()))*50
    records=[]
    with tempfile.TemporaryDirectory(prefix='homology_audit_',dir=out) as scratch:
        scratch=pathlib.Path(scratch); query=scratch/'normalized_query.faa'
        with query.open('w') as f:
            for h,seq in sequences.items(): f.write('>'+h+'\n'+seq+'\n')
        frames=[]
        if sequences:
            for bias in [1,0]:
                result=scratch/f'hits_bias{bias}.tsv'; cmd=[str(binary), 'easy-search',str(query),str(reference),str(result),str(scratch/f'tmp{bias}'),'--threads',str(min(threads,8)),'-s','7.5','--min-seq-id','0','-c','0','--alignment-mode','3','--max-seqs',str(len(train_ids)),'--comp-bias-corr',str(bias),'--format-output','query,target,fident,qcov,tcov','-e','0.001','--split-memory-limit','16G']
                log=out/f'homology_bias{bias}.log'; store.run(cmd,stage='external-homology-audit',peak=peak,log=str(log.resolve()),timeout=7200)
                frame=pd.read_csv(result,sep='\t',names=['query','target','fident','qcov','tcov']); frames.append(frame)
        hits=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=['query','target','fident','qcov','tcov'])
        qualifying=hits.loc[hits.fident.ge(.30)&hits.qcov.ge(.80)&hits.tcov.ge(.80)]; close=set(qualifying['query']); nearest=hits.assign(similarity=hits.fident*hits[['qcov','tcov']].min(axis=1)).groupby('query').similarity.max().to_dict()
        for h in sequences: records.append({'sequence_sha256':h,'supervised_homology_tier':'EXACT_TRAINING_SEQUENCE' if h in train_ids else 'NEAR_TRAINING_HOMOLOG' if h in close else 'NO_RETURNED_HOMOLOG_AT_FROZEN_THRESHOLD','nearest_returned_similarity':float(nearest.get(h,0.0))})
    result=pd.DataFrame(records,columns=['sequence_sha256','supervised_homology_tier','nearest_returned_similarity']); result.to_csv(out/'homology_audit.tsv',sep='\t',index=False); atomic_json(out/'homology_audit_policy.json',{'identity':.30,'coverage_both_sequences':.80,'mmseqs_version':pin['version'],'independent_searches':2,'thresholds_reselected':False,'no_hit_interpretation':'No qualifying returned hit; does not establish absence of distant homology','training_triggered':False,'private_normalized_sequence_temporary_files':'within requested private output directory; removed on completion'})
    return result
