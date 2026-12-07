from __future__ import annotations
import hashlib,json,pathlib,time
import joblib,numpy as np,pandas as pd
from ..storage import Storage,atomic_json,sha256
from ..stages import stage,verify_stage
from ..tables import write
from ..features.pipeline import load_features,feature_manifest
from ..models.pipeline import get_hits,predict_candidate,take,CPU_MODELS,PLM_MODELS,benchmarks
from ..models.pu import PUEnsemble
from .metrics import ranking_metrics,grouped_bootstrap,paired_panel_bootstrap

def validate_locked_models(root):
    root=pathlib.Path(root); lock=json.loads((root/'preregistration/split_lock.json').read_text())
    if lock['snapshot_sha256']!=sha256(root/'data/curated/snapshot.json'): raise RuntimeError('Dataset changed after split locking')
    for path,h in lock['files'].items():
        if sha256(root/path)!=h: raise RuntimeError('Split audit/manifest checksum mismatch')
    reports=[]
    for bench in benchmarks(root):
        p=root/f'runs/development/{bench}/summary.json'
        if not p.exists(): raise RuntimeError(f'{bench} selection assessment missing')
        summary=json.loads(p.read_text())
        for fold in summary['folds']:
            for model in fold.get('models',[]):
                if sha256(root/model['model_path'])!=model['model_sha256']: raise RuntimeError('Locked model checksum mismatch')
            if fold.get('models') and (fold['snapshot_sha256']!=sha256(root/'data/curated/snapshot.json') or fold['feature_manifest_sha256']!=sha256(feature_manifest(root))): raise RuntimeError('Locked model refers to a different dataset/feature cache')
        reports.append((bench,summary))
    return reports

def evaluate(c,a=None):
    root=pathlib.Path(c['_root']); reports=validate_locked_models(root); s=Storage(root)
    from .bias import register_backgrounds,evaluate_backgrounds
    from .selection import lock
    workflow_choices=lock(c)
    bias_policy=register_backgrounds(c)
    if not json.loads((root/'reports/split_audit.json').read_text())['mandatory_intersections_zero']: raise RuntimeError('Mandatory split audit failed')
    with stage(c,'P7','omvseq evaluate --config configs/project.yaml --scope public_outer',inputs=[root/'data/curated/snapshot.json',root/'preregistration/split_lock.json',root/'preregistration/bias_analysis_lock.json',root/'preregistration/workflow_selection.json']+[root/f'runs/development/{b}/summary.json' for b in benchmarks(root)]) as result:
        marker={'unsealed_at':time.time(),'dataset_snapshot_sha256':sha256(root/'data/curated/snapshot.json'),'policy_sha256':sha256(root/'preregistration/evaluation_policy.json'),'selection_summaries':{b:sha256(root/f'runs/development/{b}/summary.json') for b in benchmarks(root)},'no_further_outer_informed_selection':True,'bias_background_lock_sha256':sha256(root/'preregistration/bias_analysis_lock.json')}
        if (root/'runs/outer_unsealed.json').exists():
            old=json.loads((root/'runs/outer_unsealed.json').read_text())
            if old['selection_summaries']!=marker['selection_summaries'] or old['dataset_snapshot_sha256']!=marker['dataset_snapshot_sha256'] or old.get('bias_background_lock_sha256')!=marker['bias_background_lock_sha256']: raise RuntimeError('Cannot reuse unsealed evaluation after changing models/data')
        else: atomic_json(root/'runs/outer_unsealed.json',marker)
        X,index,names=load_features(root); hits=get_hits(root); predictions=[]; metrics=[]; failures=[]; intervals=[]; not_available=[]; outputdir=root/'runs/public_outer'; outputdir.mkdir(exist_ok=True)
        with s.reserve('P7-public-evaluation',2_000_000_000,[outputdir]):
            for bench,summary in reports:
                split=pd.read_parquet(root/f'splits/{bench}/outer.parquet'); label_col='observed_omv_A' if summary['evidence_scope']=='A_primary' else 'observed_omv_AB'
                for fold in summary['folds']:
                    foldid=fold['fold']; part=split.loc[split.outer_fold.astype(str).eq(str(foldid))&split.role.eq('test')].reset_index(drop=True)
                    if not fold.get('models'):
                        not_available.append({'benchmark':bench,'fold':str(foldid),'status':fold['status'],'reason':fold.get('reason')}); continue
                    for info in fold['models']:
                        name=info['model']; model=joblib.load(root/info['model_path']); error=None
                        try: pred,sd=predict_candidate(model,name,part,X,index,hits)
                        except Exception as e: pred=np.full(len(part),np.nan); sd=np.full(len(part),np.nan); error=str(e)
                        variants=[(name,pred,sd)]
                        choice=workflow_choices[(bench,str(foldid))]
                        if choice['selected_model']==name: variants.append(('Selected_workflow',pred,sd))
                        if choice['selected_CPU_baseline']==name: variants.append(('Selected_CPU_baseline',pred,sd))
                        if choice['selected_PLM']==name: variants.append(('Selected_PLM_workflow',pred,sd))
                        if name==('M2_PLM_terminal_physchem_PU' if summary['evidence_scope']=='A_primary' else 'B1_physchem_linear'):
                            mean,sd,members=model.predict(take(X,index,part),return_members=True); variants.append(('Ablation_one_PU_bag',members[0],np.zeros(len(part))))
                        for variant,scores,dispersion in variants:
                            p=part.copy(); p['model']=variant; p['score']=scores; p['ensemble_sd']=dispersion; p['status']=np.where(np.isfinite(scores),'OK','TECHNICAL_FAILURE'); p['failure_reason']=error; p['evidence_scope']=summary['evidence_scope']; p['observed_label']=p[label_col].astype(int); predictions.append(p)
                            for reference,panel in p.groupby('reference_id'):
                                for q in [.01,.05,.10]:
                                    r=ranking_metrics(panel.observed_label,panel.score,panel.sequence_sha256,q,panel.homology_group); metrics.append(dict(benchmark=bench,fold=str(foldid),reference_id=reference,model=variant,evidence_scope=summary['evidence_scope'],**r))
                                if np.isfinite(panel.score).all() and panel.observed_label.sum():
                                    ci=grouped_bootstrap(panel.observed_label,panel.score,panel.sequence_sha256,panel.homology_group,replicates=int(c['evaluation']['bootstrap_replicates'])); intervals.append(dict(benchmark=bench,fold=str(foldid),reference_id=reference,model=variant,evidence_scope=summary['evidence_scope'],**ci))
                            if error: failures.append(dict(benchmark=bench,fold=str(foldid),model=variant,reason=error,candidates=len(part)))
                        print(f'Evaluated locked {bench} fold={foldid} model={name}, candidates={len(part)}; scope={summary["evidence_scope"]}',flush=True)
        pred_df=pd.concat(predictions,ignore_index=True) if predictions else pd.DataFrame(); metric_df=pd.DataFrame(metrics)
        paths=[write(pred_df,outputdir/'predictions.parquet'),write(metric_df,outputdir/'metrics.parquet')]
        if len(pred_df):
            paths.append(evaluate_backgrounds(root,pred_df))
            from .stratification import summarize
            paths.extend(summarize(root,pred_df))
        atomic_json(outputdir/'grouped_intervals.json',intervals); paths.append(outputdir/'grouped_intervals.json')
        atomic_json(outputdir/'failures_and_unavailable.json',{'technical_failures':failures,'unavailable_panels':not_available}); paths.append(outputdir/'failures_and_unavailable.json')
        primary_gate=json.loads((root/'reports/data_audit.json').read_text())['initial_scientific_gate_passed']; summary={'status':'PUBLIC_OUTER_ASSESSED','scope':'A_primary' if primary_gate else 'AB_EXPLORATORY_ONLY','primary_evidence_gate_passed':primary_gate,'scored_rows':len(pred_df),'technical_failures':failures,'unavailable_panels':not_available,'prediction_sha256':sha256(outputdir/'predictions.parquet'),'candidate_denominators':'H uses only held-out fold candidates; S/G use predetermined held-out reference backgrounds, with exact training-sequence removal','no_private_data':True,'supports_research_model_freeze':bool(primary_gate and not failures and not not_available)}
        atomic_json(root/'reports/public_evaluation_summary.json',summary); paths.append(root/'reports/public_evaluation_summary.json')
        result.update(summary=f'Public outer assessments complete; scope={summary["scope"]}; no private data; all failures and unavailable panels retained',outputs=paths,metrics=summary)
    return summary

def report(c,a=None):
    if c['project']['version']=='0.2.0':
        from .report_v2 import report as successor_report
        return successor_report(c,a)
    root=pathlib.Path(c['_root']); audit=json.loads((root/'reports/data_audit.json').read_text()); summary=json.loads((root/'reports/public_evaluation_summary.json').read_text()); metrics=pd.read_parquet(root/'runs/public_outer/metrics.parquet'); pred=pd.read_parquet(root/'runs/public_outer/predictions.parquet')
    primary=metrics.loc[metrics.get('q',pd.Series(dtype=float)).eq(.05)&metrics.status.eq('COMPLETE')].copy(); paired=[]
    if len(primary):
        for benchmark,b in primary.groupby('benchmark'):
            # H fold fragments sharing a study/reference are first aggregated.
            per_reference=b.groupby(['reference_id','model']).EF_known.mean().unstack('model')
            if 'B1_physchem_linear' not in per_reference: continue
            for model in per_reference.columns:
                both=per_reference[['B1_physchem_linear',model]].dropna() if model!='B1_physchem_linear' else pd.DataFrame()
                if len(both): paired.append(dict(benchmark=benchmark,model=model,reference='B1_physchem_linear',**paired_panel_bootstrap(both[model],both.B1_physchem_linear,replicates=c['evaluation']['bootstrap_replicates'])))
    atomic_json(root/'reports/paired_baseline_comparisons.json',paired)
    text='# Public evaluation report\n\n'
    text+=f"Status: {'primary public evaluation' if audit['initial_scientific_gate_passed'] else 'exploratory prototype; A-tier evidence gate unmet'}. The current snapshot contains {audit['unique_sequences']:,} unique background sequences and {audit['AB_positives']:,} mapped A+B known positives. A-tier positives: {audit['A_positives']:,}.\n\n"
    text+='All scores rank public OMV-preparation association. Unlabeled proteins have unknown biological status. Known-positive recovery and evidence concentration are reported; no true specificity, PPV, accuracy or packaging probabilities are claimed.\n\n'
    if len(primary):
        from .summary import summarize_benchmarks,markdown_table
        aggregate,per_reference=summarize_benchmarks(metrics,replicates=c['evaluation']['bootstrap_replicates']); aggregate.to_csv(root/'reports/benchmark_summary.tsv',sep='\t',index=False); per_reference.to_csv(root/'reports/reference_summary.tsv',sep='\t',index=False)
        display=aggregate.loc[aggregate.model.isin(CPU_MODELS+PLM_MODELS+['Selected_workflow']),['benchmark','model','Recall_known','EF_known','EF_known_ci95_low','EF_known_ci95_high','Coverage_known','AP_observed','independent_references']].copy()
        for col in display.select_dtypes(include='number').columns:
            if col!='independent_references': display[col]=display[col].map(lambda x:f'{x:.4f}' if pd.notna(x) else 'NA')
        text+='Equal-reference means at q=5%; EF intervals resample independent study/reference panels (2,000 draws). With three references, these intervals are unstable and describe this exploratory snapshot. Within-panel homology-group intervals are retained separately.\n\n'; text+=markdown_table(display)+'\n'
    text+='\nPublic evidence capture depends on experimental source selection and mass-spectrometry detectability. P/U bagging reduces unlabeled sampling variation; it does not identify the true biological positive proportion.\n'
    text+='\nH/S/G label scopes and training exclusions were built separately. Mandatory group and exact-sequence intersections, including training U, were audited to zero. Outer models and parameters were locked before scoring. Full background predictions, grouped intervals and unavailable panels are retained in `runs/public_outer/`.\n\n'
    text+='The published S06 master-protein table and the S09/S10 processed summaries are retained as B-level evidence where full direct-versus-MBR/group identification is unresolved. Current primary A-level evidence is insufficient to certify a frozen research model. M1/M2 PLM extraction is deferred at that gate; no PLM increment is claimed. Complete PSORTb was not installed; B4 is explicitly a sequence-derived localization proxy. Xanthomonas has not been publicly validated.\n\n'
    text+='Required ablations: one PU bag, unweighted, U:P ratios 1 and 10, and largest-training-study/family removal were predeclared and assessed wherever train-side support permitted. Global/terminal PLM fusion and A-only versus A+B comparisons remain unavailable for the documented evidence/encoder reasons.\n\n'
    text+='Intervals resample homology groups within fixed panels. H folds sharing one source are aggregated before study/reference comparisons; a single independent panel receives no cross-source confidence interval. Ensemble SD measures sampling/model variation.\n\n'
    observations=pd.read_parquet(root/'data/curated/observations.parquet'); pairs=observations[['study_group','genus']].drop_duplicates()
    if pairs.groupby('study_group').genus.nunique().max()==1 and pairs.groupby('genus').study_group.nunique().max()==1: text+='Each genus in this snapshot is represented by one study. S and G panels therefore coincide and provide one set of held-out evidence, not two independent generalization demonstrations.\n\n'
    text+='Length, localization-proxy and physicochemical matched-background sensitivities are in `reports/bias_matched_background_metrics.parquet`. Bins were defined from training sequences and all model comparisons share the same pre-unsealing locked matched candidates; these do not replace full-background primary results. H50 groups are saved, while H50 model evaluation remains unrun on this A-tier-ineligible exploratory snapshot.\n\n'
    text+='Additional S02 proteinGroups data were downloaded and audited separately without changing this locked snapshot. The 1,752 exact-version/direct-supported candidate sequences are not certified positives: original high-confidence filters (paper reports 1,142 OMV proteins) and the exact historical reference remain unresolved. See `reports/S02_identification_review.json`. PSORT OMV mentions remain discovery metadata.\n\n'
    text+='Resources: see `state/storage_monitor.json`, `reports/*runtime.json` and stage contracts. Raw MS downloaded: 0 bytes. Private data accessed: none. Manual public data gaps and recovery are in `MANUAL_DOWNLOADS.md`.\n'
    (root/'reports/PUBLIC_REPORT.md').write_text(text)
    from .figures import make_figures
    figures=make_figures(root,audit,primary,pred)
    with (root/'reports/PUBLIC_REPORT.md').open('a') as f:
        f.write('\nFigures use actual audited data. Points are reference-level descriptions, with H fold fragments averaged within each reference; mean markers carry no independent cross-study significance claim. Source TSVs, SVG/PDF/PNG exports and QA are in `reports/figures/`.\n')
        for name in ['public_evidence_audit','cpu_baselines_HSG','cpu_ablations_HSG','reference_length_coverage','length_similarity_strata','family_concentration']: f.write(f'\n![{name}](figures/{name}.png)\n')
    return {'report':str(root/'reports/PUBLIC_REPORT.md'),'paired_comparisons':len(paired),'figures':figures,'scope':summary['scope']}
