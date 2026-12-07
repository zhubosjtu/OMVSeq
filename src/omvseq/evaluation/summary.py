"""Equal-reference summaries; separate uncertainty across references from within-panel clusters."""
import pandas as pd
from .metrics import paired_panel_bootstrap

def summarize_benchmarks(metrics,replicates=2000):
    selected=metrics.loc[metrics.q.eq(.05)&metrics.status.eq('COMPLETE')]
    names=['Recall_known','EF_known','Coverage_known','AP_observed']; per_ref=selected.groupby(['benchmark','reference_id','model'],as_index=False)[names].mean(); rows=[]
    for (benchmark,model),d in per_ref.groupby(['benchmark','model']):
        row=dict(benchmark=benchmark,model=model,independent_references=len(d),unstable_few_references=len(d)<10,within_reference_aggregation='equal mean over held-out H fold fragments; S/G single fixed panel',ci_unit='reference/study; 2000 bootstrap draws, within-panel homology intervals reported separately')
        for name in names:
            r=paired_panel_bootstrap(d[name],d[name]*0,replicates=replicates); row[name]=r['difference'];row[name+'_ci95_low']=r['ci95'][0] if r['ci95'] else None;row[name+'_ci95_high']=r['ci95'][1] if r['ci95'] else None
        rows.append(row)
    return pd.DataFrame(rows),per_ref

def markdown_table(frame):
    cols=list(frame.columns); escape=lambda x:str(x).replace('|','/').replace('\n',' ')
    lines=['| '+' | '.join(map(escape,cols))+' |','| '+' | '.join('---' for _ in cols)+' |']
    for values in frame.itertuples(index=False,name=None):lines.append('| '+' | '.join(escape(x) for x in values)+' |')
    return '\n'.join(lines)+'\n'
