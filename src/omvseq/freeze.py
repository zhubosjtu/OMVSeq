from __future__ import annotations
import argparse,datetime,hashlib,json,os,pathlib,shutil,subprocess,tarfile,time,importlib
import joblib,numpy as np,pandas as pd
from .storage import Storage,atomic_json,sha256,within
from .stages import stage,versions,verify_stage
from .features.pipeline import load_features,feature_manifest
from .models.pu import PUEnsemble
from .models.pipeline import candidate_config,fit_candidate,predict_candidate,score_inner,get_hits,take
from .splits.pipeline import aggregate,partition,group_folds
from .tables import write

class FreezeGateError(RuntimeError): pass

def fit_release(c,a=None):
    import inspect
    from .features.pipeline import feature_manifest
    from .evaluation.selection import FAMILIES,PRIORITY,register,choose_families
    root=pathlib.Path(c['_root'])
    if c['project']['version']=='0.2.0' and (not (root/'runs/outer_unsealed.json').exists() or not verify_stage(root,'P7')):raise FreezeGateError('Release refitting requires a closed, verified public benchmark assessment')
    register(root);X,index,names=load_features(root);audit=json.loads((root/'reports/data_audit.json').read_text());primary=audit['initial_scientific_gate_passed'];label='observed_omv_A' if primary else 'observed_omv_AB';folder=root/'runs/release_fit';folder.mkdir(parents=True,exist_ok=True)
    obs=pd.read_parquet(root/'data/curated/observations.parquet').merge(pd.read_parquet(root/'data/curated/homology_groups.parquet')[['sequence_sha256','homology_group']],on='sequence_sha256',validate='many_to_one');tr=aggregate(obs)
    if tr.empty or not 0<tr[label].sum()<len(tr):raise FreezeGateError('Qualified public P/U support required')
    context=hashlib.sha256(json.dumps(dict(snapshot=sha256(root/'data/curated/snapshot.json'),features=sha256(feature_manifest(root)),training=c['training'],pipeline=sha256(root/'src/omvseq/models/pipeline.py'),pu=sha256(root/'src/omvseq/models/pu.py'),release_definition=hashlib.sha256(inspect.getsource(fit_release).encode()).hexdigest(),selection_implementation=sha256(root/'src/omvseq/evaluation/selection.py'),release_selection_addendum=sha256(root/'preregistration/release_selection_addendum.json')),sort_keys=True).encode()).hexdigest()
    manifest=folder/'fit_manifest.json'
    if manifest.exists():
        prior=json.loads(manifest.read_text())
        if prior.get('context_sha256')==context and sha256(folder/'model.joblib')==prior['model_sha256'] and sha256(folder/'sampling.parquet')==prior['sampling_sha256'] and sha256(folder/'inner_assignments.parquet')==prior['inner_assignments_sha256']:return dict(status='VERIFIED_RELEASE_FIT_RESUMED',selected_model=prior['selection']['model'])
        raise RuntimeError('Release fit context changed; preserve and use a new version')
    inner_keys=sorted(obs.genus.unique());membership=obs.genus;assignment=obs[['sequence_sha256','genus']].drop_duplicates().rename(columns={'genus':'validation_fold'});assignment_path=write(assignment,folder/'inner_assignments.parquet',tsv=False);trials=[];families=FAMILIES if primary else FAMILIES[:3]
    with Storage(root).reserve('release-fit',3_000_000_000,[folder]):
        for name in families:
            for C in (c['training']['logistic_C'] if name!='B2_physchem_tree' else [1.]):
                checkpoint=folder/'inner_trials'/(name+'_C'+str(C)+'.json');checkpoint.parent.mkdir(exist_ok=True);done={}
                if checkpoint.exists():
                    cached=json.loads(checkpoint.read_text())
                    if cached.get('context')==context:done=cached['scores']
                for fold in range(len(inner_keys)):
                    if str(fold) in done:continue
                    it,iv=partition(obs,~membership.eq(inner_keys[fold]),membership.eq(inner_keys[fold]));metric=None
                    if 0<it[label].sum()<len(it):
                        model=fit_candidate(name,C,it,X,index,names,c,label);prediction,_=predict_candidate(model,name,iv,X,index,None);metric=score_inner(iv,prediction,label)
                    done[str(fold)]=metric;atomic_json(checkpoint,dict(context=context,scores=done));print('Release inner',name,C,fold,'complete; outer results not read',flush=True)
                scores=[done[str(i)] for i in range(len(inner_keys)) if done.get(str(i)) is not None];trials.append(dict(model=name,C=float(C),inner_EF_known=float(np.mean(scores)) if len(scores)==len(inner_keys) else None,inner_scores=scores))
        selected=[]
        for name in families:
            valid=[x for x in trials if x['model']==name and x['inner_EF_known'] is not None]
            if valid:
                best=max(x['inner_EF_known'] for x in valid);selected.append(min([x for x in valid if x['inner_EF_known']>=best-.02],key=lambda x:x['C']))
        if selected:
            selected_records=[dict(item,selection_metric=item['inner_EF_known']) for item in selected];choice,baseline,plm,stability=choose_families(selected_records)
        else:choice=dict(model='B1_physchem_linear',C=1.,inner_EF_known=None,inner_scores=[]);stability={}
        model=fit_candidate(choice['model'],choice['C'],tr,X,index,names,c,label);joblib.dump(model,folder/'model.joblib',compress=3);sampling=write(pd.DataFrame(model.samples_),folder/'sampling.parquet',tsv=False)
        use_plm=choice['model'].startswith('M');meta=dict(context_sha256=context,release_inner_scheme='Leave genus out on all eligible public sources (3 current genera); training-source labels and exact-sequence exclusions rebuilt per inner fold; no outer results',inner_assignments_sha256=sha256(assignment_path),checkpoint_id='release-fit-'+sha256(folder/'model.joblib')[:16],scope='A_primary' if primary else 'AB_exploratory_prototype',selection=choice,trials=trials,PLM_stability_eligibility=stability,outer_results_read_for_selection=False,model_sha256=sha256(folder/'model.joblib'),sampling_sha256=sha256(sampling),feature_manifest_sha256=sha256(feature_manifest(root)),feature_mode='physchem_plus_native_ESM2_150M' if use_plm else 'physicochemical',feature_spec_source='features/joint/feature_spec.json' if use_plm else 'features/physicochemical/feature_spec.json',data_snapshot_sha256=sha256(root/'data/curated/snapshot.json'),training_sequences=model.training_ids_,excluded_high_ambiguity_training_ids=model.excluded_training_ids_,supervised_positive_sequence_hashes=model.positive_ids_,public_positive_sequence_hashes=pd.read_parquet(root/'data/curated/evidence.parquet').loc[lambda x:x.quality_tier.isin(['A','B']),'sequence_sha256'].dropna().drop_duplicates().tolist(),primary_data_gate=primary,score_semantics=model.score_semantics_)
        atomic_json(manifest,meta)
    return dict(release_fit=str(folder),scope=meta['scope'],selected_model=choice['model'],selected_C=choice['C'],not_frozen=True)

def create_bundle(c,out,*,frozen,model_version=None):
    root=pathlib.Path(c['_root']); out=within(root,out)
    if out.exists(): raise FileExistsError('Model bundles are immutable; choose a new version rather than overwrite')
    fitroot=root/'runs/release_fit'; fit=json.loads((fitroot/'fit_manifest.json').read_text())
    if sha256(fitroot/'model.joblib')!=fit['model_sha256']: raise RuntimeError('Release fit model checksum mismatch')
    if fit['data_snapshot_sha256']!=sha256(root/'data/curated/snapshot.json') or fit['feature_manifest_sha256']!=sha256(feature_manifest(root)): raise RuntimeError('Release model does not match current public data/features')
    s=Storage(root)
    with s.reserve('bundle-create',1_000_000_000,[out]):
        out.mkdir(parents=True)
        for d in ['classifier','preprocessing','encoder','licenses','homology','preregistration']: (out/d).mkdir()
        for filename,key in [('sampling.parquet','sampling_sha256'),('inner_assignments.parquet','inner_assignments_sha256')]:
            if sha256(fitroot/filename)!=fit[key]:raise RuntimeError('Release training provenance file changed')
            shutil.copyfile(fitroot/filename,out/filename)
        shutil.copyfile(fitroot/'model.joblib',out/'classifier/model.joblib'); shutil.copyfile(root/fit.get('feature_spec_source','features/physicochemical/feature_spec.json'),out/'feature_spec.json'); model=joblib.load(out/'classifier/model.joblib')
        uses_plm=fit.get('feature_mode')=='physchem_plus_native_ESM2_150M'
        if uses_plm:
            pin=json.loads((root/'locks/esm2_150m_native.json').read_text());source=root/pin['local_path'];pin['local_path']='encoder'
            for name,h in pin['files'].items():
                if sha256(source/name)!=h:raise RuntimeError('Encoder file changed before packaging')
                shutil.copyfile(source/name,out/'encoder'/name)
            atomic_json(out/'encoder/pin.json',pin)
            for license_file in (root/'tools/models/licenses').glob('*LICENSE*'):shutil.copyfile(license_file,out/'licenses'/license_file.name)
            atomic_json(out/'encoder_reference.json',dict(type='native_fair_esm_2.0',pin='encoder/pin.json',offline=True,feature_mode=fit['feature_mode'],weight_training='frozen; eval; no gradients',persistent_representation='FP16 global/N128/C128 only',pooling_accumulation='FP32',inference_window_batch_size=1,batch_policy='Fixed single-window shape at inference; output independent of user sequence batching',cpu_fp32_exception='Measured real 200-sequence feasibility; no working GPU',runtime_lock='licenses/dependency_versions.txt'))
        else:atomic_json(out/'encoder_reference.json',dict(type='none',reason='Train-side simpler CPU head selected; no PLM columns required at inference',feature_mode='physicochemical'))
        atomic_json(out/'preprocessing/definition.json',{'kind':'fold-local median imputation with missing indicators and standard scaling, fitted anew on complete eligible public release training data','selected_columns':model.columns_.tolist()})
        atomic_json(out/'score_policy.json',{'primary_q':.05,'secondary_q':[.01,.10],'semantics':'OMV-preparation association support ranking; not a calibrated biological probability','absolute_biological_threshold':None,'tie_breaker':'ascending sequence_sha256','rank_denominator':'unique valid sequences in the current input','invalid_sequence_policy':'technical failure retained without assigning a low score'})
        atomic_json(out/'applicability_policy.json',{'length_range':model.training_length_range_,'length_rule':'training 0.1% and 99.9% quantiles','distance_threshold':model.applicability_distance_threshold_,'distance_definition':'RMS standardized selected feature distance, train-side 99.5% quantile','ensemble_sd_threshold':model.disagreement_threshold_,'ensemble_sd_definition':'train-side 99% quantile; not probability confidence','quality_warning_fraction':.01})
        atomic_json(out/'training_data_manifest.json',fit); shutil.copyfile(root/'reports/public_evaluation_summary.json',out/'public_evaluation_summary.json'); runtime_versions=versions()
        if uses_plm:runtime_versions.update({'torch':pin['software']['torch'],'fair-esm':pin['software']['fair_esm'],'encoder_environment':'isolated native CPU runtime'})
        atomic_json(out/'software_versions.json',runtime_versions)
        atomic_json(out/'software_implementation.json',{'relative_source_sha256':{str(p.relative_to(root/'src/omvseq')):sha256(p) for p in sorted((root/'src/omvseq').rglob('*.py')) if '__pycache__' not in p.parts}})
        shutil.copyfile(root/('locks/plm_cpu_requirements_resolved.txt' if uses_plm else 'locks/requirements-resolved.txt'),out/'licenses/dependency_versions.txt'); (out/'licenses/public_sequence_attribution.txt').write_text('Sequences derived from UniProt/UniParc public resources (CC BY 4.0). Full asset URLs, retrieval hashes and stable sequence versions are preserved in the project registry. No original source-table files or private data are included in this bundle.\nhttps://www.uniprot.org/help/license\n')
        (out/'external_evaluation_policy.yaml').write_text('requires_frozen_bundle: true\ntrain_or_reselect: false\nprimary_q: 0.05\nsecondary_q: [0.01, 0.10]\npositive_only_no_background_metrics: true\nno_true_negative_metrics: true\nprivate_files_default_not_copied_to_public: true\n')
        # Offline homology audit assets are separate from classifier input features.
        seq=pd.read_parquet(root/'data/curated/sequences.parquet'); training=set(fit['training_sequences'])
        with (out/'homology/training_sequences.faa').open('w') as f:
            for r in seq.loc[seq.sequence_sha256.isin(training)].itertuples(index=False): f.write('>'+r.sequence_sha256+'\n'+r.normalized_sequence+'\n')
        mm=root/'tools/bin/mmseqs'
        if mm.exists():
            shutil.copyfile(mm.resolve(),out/'homology/mmseqs'); (out/'homology/mmseqs').chmod(0o755); shutil.copyfile(root/'locks/mmseqs.json',out/'homology/tool_lock.json')
            for license in (root/'tools/mmseqs-official/mmseqs').glob('LICENSE*'): shutil.copyfile(license,out/'licenses'/('MMseqs2_'+license.name))
        shutil.copyfile(root/'data/curated/snapshot.json',out/'data_snapshot.json');shutil.copyfile(root/'data/curated/curation_policy.json',out/'label_rules.json');shutil.copyfile(root/'data/curated/parser_audit.json',out/'parser_audit.json')
        for policy in (root/'preregistration').glob('*.json'):shutil.copyfile(policy,out/'preregistration'/policy.name)
        state='Frozen research model' if frozen else 'Candidate research model pending final freeze' if fit['primary_data_gate'] else 'Exploratory CPU prototype — not a frozen research model'
        card=f'# OMVSeq {state}\n\nInput: protein FASTA. Output: sequence-only association ranking for natural Gram-negative OMV preparations. The score measures support for observed public association, not packaging probability or confirmed vesicle-lumen localization.\n\n'
        card+=f"Classifier: {fit['selection']['model']}, C={fit['selection']['C']}; ten P/U bags. Selection used grouped inner validation on all public release training data; benchmark outer results were not used. Release checkpoint: {fit['checkpoint_id']}.\n\n"
        card+='Evidence scope: '+fit['scope']+'. Full data, reference and mapping provenance is retained by hash. '+('The public A-tier evidence gate passed; measured scope and public panel limitations are recorded in the public report. ' if fit['primary_data_gate'] else 'The public A-tier multi-study/genus gate has not been met; B-tier evidence limitations are recorded in the public report. ')+'Xanthomonas public panels and eligibility are reported explicitly. No private data were used.\n\n'
        for name in ['PUBLIC_REPORT.md','benchmark_summary.tsv','reference_summary.tsv','source_provenance_audit.json','data_audit.json','split_audit.json']:
            source=root/'reports'/name
            if source.exists(): shutil.copyfile(source,out/name)
        if (root/'reports/figures').is_dir(): shutil.copytree(root/'reports/figures',out/'figures')
        refs=pd.read_parquet(root/'data/curated/references.parquet'); samples=pd.read_parquet(root/'data/curated/samples.parquet'); source_studies=pd.read_parquet(root/'registry/studies.parquet'); source_studies=source_studies.loc[source_studies.study_id.isin(samples.study_id.unique())]
        atomic_json(out/'public_data_provenance.json',{'reference_records':json.loads(refs.to_json(orient='records')),'sample_records':json.loads(samples.to_json(orient='records')),'study_records':json.loads(source_studies.to_json(orient='records')),'source_input_verification':json.loads((root/'reports/source_provenance_audit.json').read_text()),'private_data_present':False})
        benchmark_path=root/'reports/benchmark_summary.tsv'
        if benchmark_path.exists():
            bm=pd.read_csv(benchmark_path,sep='\t'); bm=bm.loc[bm.model.eq('Selected_workflow')]
            card+='Locked train-side selected workflow, top 5% (equal reference means):\n\n'
            for row in bm.itertuples(index=False): card+=f'- {row.benchmark}: Recall_known={row.Recall_known:.4f}; EF_known={row.EF_known:.4f}, reference-bootstrap 95% interval [{row.EF_known_ci95_low:.4f}, {row.EF_known_ci95_high:.4f}]; independent references={row.independent_references}.\n'
            card+='\nThree references give unstable cross-source intervals; S/G represent the same sources in this snapshot. These are exploratory A+B results when the primary gate is unmet. Full per-model/per-reference results are included.\n\n'
        card+='U means unlabeled. Low score does not establish biological exclusion from OMVs. Quality, length, feature distance and ensemble variation flags describe measured applicability. Exact training overlap and known public evidence are reported separately.\n\n'
        card+='No private validation has been run. External validation requires FREEZE.json; EXPLORATORY.json does not authorize independent final-test claims.\n'; (out/'model_card.md').write_text(card)
        files={str(p.relative_to(out)):sha256(p) for p in sorted(out.rglob('*')) if p.is_file()}; (out/'checksums.tsv').write_text('path\tsha256\n'+''.join(f'{p}\t{h}\n' for p,h in files.items()))
        try: commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,text=True).strip()
        except subprocess.CalledProcessError: commit=None
        marker={'status':'FROZEN_RESEARCH_MODEL' if frozen else 'EXPLORATORY_NOT_FROZEN','model_version':model_version or out.name,'created_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),'code_commit':commit,'data_snapshot_sha256':fit['data_snapshot_sha256'],'label_version':json.loads((out/'data_snapshot.json').read_text())['label_version'],'label_rules_sha256':sha256(out/'label_rules.json'),'execution_plan_sha256':sha256(root.parent/'OMV_Sequence_Predictor_Codex_Plan_v1_20261203.md') if (root.parent/'OMV_Sequence_Predictor_Codex_Plan_v1_20261203.md').exists() else None,'split_lock_sha256':sha256(root/'preregistration/split_lock.json'),'evaluation_policy_sha256':sha256(root/'preregistration/evaluation_policy.json'),'training_manifest_sha256':sha256(out/'training_data_manifest.json'),'files':files,'checksums_sha256':sha256(out/'checksums.tsv'),'main_q':.05,'score_interpretation':'sequence-only association support; not true packaging probability','public_report':'PUBLIC_REPORT.md','no_private_data':True}
        atomic_json(out/('FREEZE.json' if frozen else 'EXPLORATORY.json'),marker)
    return {'bundle':str(out),'status':marker['status'],'bytes':sum(p.stat().st_size for p in out.rglob('*') if p.is_file())}

def freeze(c,a):
    from .verification import verify_offline
    from .inference.pipeline import verify_bundle
    root=pathlib.Path(c['_root']); errors=[]; audit=json.loads((root/'reports/data_audit.json').read_text()); evaluation=json.loads((root/'reports/public_evaluation_summary.json').read_text()); split=json.loads((root/'reports/split_audit.json').read_text()); fit=json.loads((root/'runs/release_fit/fit_manifest.json').read_text()); out=within(root,a.out)
    with stage(c,'P8','omvseq freeze --config configs/project.yaml --out '+str(a.out),inputs=[root/'reports/data_audit.json',root/'reports/public_evaluation_summary.json',root/'reports/split_audit.json',root/'runs/release_fit/fit_manifest.json']) as result:
        if out.exists(): raise FileExistsError('Frozen version cannot be overwritten')
        provenance=json.loads((root/'reports/source_provenance_audit.json').read_text())
        if provenance.get('status')!='PASS' or provenance.get('version')!='0.2.0':errors.append('Current source provenance audit is missing or not PASS')
        qa=root/'state/figure_qa_passed.json'
        if not qa.exists():errors.append('Actual final scientific-figure visual review pending')
        else:
            review=json.loads(qa.read_text())
            if review.get('version')!='0.2.0' or review.get('status')!='PASS' or not review.get('files') or any(not (root/p).is_file() or sha256(root/p)!=h for p,h in review.get('files',{}).items()):errors.append('Current figure visual-review hashes do not match')
        committed=set(subprocess.check_output(['git','ls-tree','-r','--name-only','HEAD','src/omvseq'],cwd=root,text=True).splitlines());actual={str(p.relative_to(root)) for p in (root/'src/omvseq').rglob('*.py') if '__pycache__' not in p.parts}
        if not actual.issubset(committed) or subprocess.run(['git','diff','--quiet','HEAD','--','src/omvseq','pyproject.toml'],cwd=root).returncode:errors.append('Runtime source must be committed unchanged before research freeze')

        if not audit['initial_scientific_gate_passed']: errors.append(f"A-tier evidence gate unmet: {audit['A_positives']} positives, {audit['A_studies']} studies, {audit['A_genera']} genera")
        if not split['mandatory_intersections_zero']: errors.append('Mandatory split intersections nonzero')
        if evaluation['scope']!='A_primary': errors.append('Primary public evaluation unavailable; current results exploratory')
        if evaluation['technical_failures']: errors.append('Unresolved outer technical failures')
        if audit['initial_scientific_gate_passed']:
            metrics=pd.read_parquet(root/'runs/public_outer/metrics.parquet'); selected=metrics.loc[metrics.model.eq('Selected_workflow') & metrics.q.eq(.05) & metrics.status.eq('COMPLETE')]
            for bench in ['H','S','G']:
                panel=selected.loc[selected.benchmark.eq(bench)]
                if panel.empty and bench=='H': errors.append('No complete H panel for the train-side selected release family')
                if len(panel) and panel.groupby('reference_id').EF_known.mean().mean()<=1: errors.append(f'No above-random known-positive concentration in available {bench} panels; deliver prototype/negative result')
        if audit['initial_scientific_gate_passed']:
            family_metrics=metrics.loc[metrics.model.eq(fit['selection']['model']) & metrics.q.eq(.05) & metrics.status.eq('COMPLETE')]
            for bench in ['H','S','G']:
                panel=family_metrics.loc[family_metrics.benchmark.eq(bench)]
                if panel.empty or panel.groupby('reference_id').EF_known.mean().mean()<=1:errors.append(f'Selected release family has no above-random direction in {bench}; do not select another family from outer results')
        if errors:
            atomic_json(root/'reports/freeze_gate.json',{'status':'BLOCKED','errors':errors,'recovery':'Acquire and audit missing public evidence, create a new versioned snapshot, rerun locked public workflow and offline verification; never use private data to fill this gap','manual_downloads':'MANUAL_DOWNLOADS.md'})
            raise FreezeGateError('; '.join(errors))
        candidate=root/'release'/('candidate-'+out.name+'-'+fit['model_sha256'][:12])
        if not candidate.exists(): create_bundle(c,candidate,frozen=False,model_version=out.name)
        verify_bundle(candidate); offline=verify_offline(root,candidate)
        for p,h in offline['prediction_payload_sha256'].items():
            if sha256(candidate/p)!=h: raise RuntimeError('Candidate changed after offline verification')
        marker=json.loads((candidate/'EXPLORATORY.json').read_text()); card=candidate/'model_card.md'; card.write_text(card.read_text().replace('Candidate research model pending final freeze','Frozen research model'))
        (candidate/'EXPLORATORY.json').unlink(); files={str(p.relative_to(candidate)):sha256(p) for p in sorted(candidate.rglob('*')) if p.is_file() and p.name!='checksums.tsv'}; (candidate/'checksums.tsv').write_text('path\tsha256\n'+''.join(f'{p}\t{h}\n' for p,h in files.items()))
        marker.update(status='FROZEN_RESEARCH_MODEL',files=files,checksums_sha256=sha256(candidate/'checksums.tsv'),offline_verification_sha256=sha256(root/'reports/offline_verification.json'))
        atomic_json(candidate/'FREEZE.json',marker); verify_bundle(candidate,require_frozen=True); os.replace(candidate,out)
        info={'bundle':str(out),'status':'FROZEN_RESEARCH_MODEL','offline_verified':True}; atomic_json(root/'reports/freeze_gate.json',dict(info,errors=[])); result.update(summary='Research model frozen only after data, public evaluation, integrity and clean offline checks',outputs=[out/'FREEZE.json',root/'reports/freeze_gate.json'],metrics=info)
    return info

def package(c,a):
    from .inference.pipeline import verify_bundle
    bundle,info=verify_bundle(a.bundle); root=pathlib.Path(c['_root']); out=root/'release/packages'; out.mkdir(parents=True,exist_ok=True); dest=out/(bundle.name+'.tar.gz')
    if dest.exists(): return {'archive':str(dest),'sha256':sha256(dest),'status':'EXISTING_IMMUTABLE_PACKAGE'}
    with Storage(root).reserve('package',1_000_000_000,[dest]):
        part=dest.with_name(dest.name+'.partial')
        with tarfile.open(part,'w:gz') as t: t.add(bundle,arcname=bundle.name,recursive=True)
        os.replace(part,dest)
    return {'archive':str(dest),'sha256':sha256(dest),'model_status':info['status'],'offline_encoder_required':False}
