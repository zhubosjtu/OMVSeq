"""Lock the CPU model-family selection rule using inner results only."""
import json,pathlib,time
from ..storage import atomic_json,sha256

FAMILIES=['B1_physchem_linear','B2_physchem_tree','B4_localization_proxy','M1_PLM_global_linear','M2_PLM_terminal_physchem_PU']
PRIORITY={'B1_physchem_linear':0,'B4_localization_proxy':1,'B2_physchem_tree':2,'M1_PLM_global_linear':3,'M2_PLM_terminal_physchem_PU':4}

def register(root):
    root=pathlib.Path(root); p=root/'preregistration/workflow_selection.json'; policy={'scope':'Preregistered public sequence-only workflow; B1/B4/B2/M1/M2; choose without outer results','eligible_families':FAMILIES,'controls_not_release_heads':['B0_random','B3_homology'],'step1':'Within each family choose smallest C within 0.02 EF_known of its highest complete inner result','complex_stability':'PLM family release/workflow eligible only if >0.02 EF_known gain over selected CPU baseline in every complete matched inner fold, minimum 2; otherwise CPU','step2':'Among selected family configurations within 0.02 of the highest selected-family inner EF_known choose linear B1, then proxy B4, then tree B2, then frozen PLM global M1, then terminal/physicochemical fusion M2','no_valid_inner_selection':'registered B1, C=1 fallback','outer_labels_or_predictions_used':False}
    if p.exists():
        if json.loads(p.read_text())['policy']!=policy: raise RuntimeError('CPU selection policy already locked differently')
    else:
        if (root/'runs/outer_unsealed.json').exists(): raise RuntimeError('Cannot register CPU workflow after unsealing')
        atomic_json(p,{'registered_at':time.time(),'policy':policy})
    return p

def lock(c):
    root=pathlib.Path(c['_root']); policy=register(root); output={}
    from ..models.pipeline import benchmarks
    for bench in benchmarks(root):
        summary=json.loads((root/f'runs/development/{bench}/summary.json').read_text())
        for fold in summary['folds']:
            if not fold.get('models'): continue
            models=[m for m in fold['models'] if m['model'] in FAMILIES]; chosen,baseline,plm,eligibility=choose_families(models)
            record={'benchmark':bench,'outer_fold':str(fold['fold']),'selected_model':chosen['model'],'C':chosen['C'],'model_sha256':chosen['model_sha256'],'policy_sha256':sha256(policy),'selected_CPU_baseline':baseline['model'],'selected_PLM':plm['model'] if plm else None,'PLM_stability_eligibility':eligibility,'selection_source':'locked inner results only','outer_results_used':False}; p=root/f'runs/selection_workflow/{bench}_{fold["fold"]}.json'; p.parent.mkdir(parents=True,exist_ok=True)
            if p.exists() and json.loads(p.read_text())!=record: raise RuntimeError('Workflow choice changed after locking')
            if not p.exists(): atomic_json(p,record)
            output[(bench,str(fold['fold']))]=record
    return output


def choose_families(models):
    """A stable train-side improvement is required to select a costlier PLM head."""
    def simple(items):
        valid=[m for m in items if m.get('selection_metric') is not None]
        if not valid:return min(items,key=lambda m:PRIORITY[m['model']]) if items else None
        best=max(m['selection_metric'] for m in valid)
        return min([m for m in valid if m['selection_metric']>=best-.02],key=lambda m:PRIORITY[m['model']])
    cpu=[m for m in models if m['model'].startswith('B')];plms=[m for m in models if m['model'].startswith('M')];baseline=simple(cpu);plm=simple(plms);eligible=[];audit={}
    for item in plms:
        first=item.get('inner_scores',[]);second=baseline.get('inner_scores',[]);ok=len(first)>=2 and len(first)==len(second) and all(a-b>.02 for a,b in zip(first,second))
        audit[item['model']]=dict(eligible=ok,matched_fold_gains=[float(a-b) for a,b in zip(first,second)],required_gain_each_fold=.02)
        if ok:eligible.append(item)
    return simple(cpu+eligible),baseline,plm,audit
