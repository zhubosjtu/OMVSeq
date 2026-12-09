from pathlib import Path
import sys,json,time,subprocess
import pandas as pd
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
from omvseq.splits.pipeline import graph_groups
U=Path(__file__).resolve().parents[1];O=U/'homology';S=Storage(R);binary=R/'tools/mmseqs-official/mmseqs/bin/mmseqs';fasta=U/'data/all.faa';seq=pd.read_parquet(U/'data/sequences.parquet');cols='query,target,fident,qcov,tcov,alnlen,evalue,bits';records=[]
for bias in [1,0]:
 out=O/f'all_pairs_bias{bias}.tsv';meta=out.with_suffix('.manifest.json');key=dict(fasta=sha256(fasta),binary=sha256(binary),bias=bias,max_seqs=len(seq),sensitivity=7.5,evalue=.001)
 if out.exists() and not meta.exists():out.rename(out.with_name(out.name+'.partial_before_recovery_'+str(time.time_ns())))
 if meta.exists() and out.exists():
  old=json.loads(meta.read_text());assert old['key']==key and old['sha256']==sha256(out);records.append(old);continue
 cmd=[str(binary),'easy-search',str(fasta),str(fasta),str(out),str(O/f'tmp_bias{bias}_fresh_recovery'),'--threads','8','-s','7.5','--min-seq-id','0','-c','0','--alignment-mode','3','--max-seqs',str(len(seq)),'--comp-bias-corr',str(bias),'--format-output',cols,'-e','0.001','--split-memory-limit','16G'];print('MMSEQS_START',bias,flush=True);start=time.monotonic();S.run(cmd,stage='public24-full-homology-graph',peak=20_000_000_000,log=str((O/f'bias{bias}.log').relative_to(R)),timeout=10800);rec=dict(key=key,sha256=sha256(out),command=cmd,elapsed_seconds=time.monotonic()-start);atomic_json(meta,rec);records.append(rec);print('MMSEQS_DONE',bias,rec['elapsed_seconds'],flush=True)
frames=[pd.read_csv(O/f'all_pairs_bias{bias}.tsv',sep='\t',names=cols.split(',')) for bias in [1,0]];hits=pd.concat(frames,ignore_index=True).drop_duplicates(['query','target','fident','qcov','tcov']);ids=seq.sequence_sha256.tolist();g30=graph_groups(ids,hits,.30,.80);g50=graph_groups(ids,hits,.50,.80);groups=pd.DataFrame(dict(sequence_sha256=ids,homology_group=[g30[h] for h in ids],homology_group_50=[g50[h] for h in ids]));groups.to_parquet(U/'data/homology_groups.parquet',index=False)
atomic_json(O/'manifest.json',dict(status='PASS',searches=records,thresholds=dict(primary_identity=.30,primary_bidirectional_coverage=.80,sensitivity_identity=.50),hits=len(hits),groups30=len(set(g30.values())),groups50=len(set(g50.values())),groups_sha256=sha256(U/'data/homology_groups.parquet'),public_only=True));print('HOMOLOGY_COMPLETE',len(ids),len(set(g30.values())),flush=True)
