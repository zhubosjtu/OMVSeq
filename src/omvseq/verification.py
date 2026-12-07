"""Clean wheel install and genuinely disconnected public-fixture inference."""
import argparse,json,os,pathlib,subprocess,time
import numpy as np,pandas as pd
from .storage import Storage,atomic_json,sha256

def verify_offline(root,bundle,*,build_wheel=True):
    root=pathlib.Path(root).resolve(); bundle=pathlib.Path(bundle).resolve(); s=Storage(root); uv=str(root/'tools/bin/uv'); dist=root/'release/dist'; dist.mkdir(parents=True,exist_ok=True); logs=[]
    if build_wheel: logs.append(s.run([uv,'build','--wheel','--out-dir',str(dist)],stage='wheel-build',peak=1_000_000_000,log='reports/wheel_build.log',timeout=600))
    wheels=sorted(dist.glob('omvseq-*.whl'))
    if not wheels: raise RuntimeError('Built software wheel missing')
    wheel=wheels[-1]; marker=bundle/('FREEZE.json' if (bundle/'FREEZE.json').exists() else 'EXPLORATORY.json'); clean=root/('.clean-venv-'+sha256(marker)[:12])
    if not clean.exists(): logs.append(s.run([uv,'venv','--python',str(root/'.venv/bin/python'),str(clean)],stage='clean-environment',peak=100_000_000,log='reports/clean_venv.log',timeout=120))
    encoder=json.loads((bundle/'encoder_reference.json').read_text());uses_plm=encoder['type']=='native_fair_esm_2.0'
    runtime=root/'locks/clean_runtime_requirements.txt'; lines=(root/('locks/plm_cpu_requirements_resolved.txt' if uses_plm else 'locks/requirements-resolved.txt')).read_text().splitlines(); runtime.write_text('\n'.join(x for x in lines if x and not x.startswith('-e ') and not x.lower().startswith('omvseq'))+'\n')
    logs.append(s.run([uv,'pip','install','--offline','--no-index','--find-links',str(root/'release/wheelhouse'),'--find-links',str(root/'release/plm_wheelhouse'),'--python',str(clean/'bin/python'),'-r',str(runtime)],stage='offline-install-dependencies',peak=3_000_000_000,log='reports/offline_dependencies_install.log',timeout=600))
    logs.append(s.run([uv,'pip','install','--offline','--no-deps','--reinstall','--python',str(clean/'bin/python'),str(wheel)],stage='offline-install-wheel',peak=100_000_000,log='reports/offline_wheel_install.log',timeout=120))
    fixtures=root/'tests/fixtures'; fixtures.mkdir(exist_ok=True); seq=pd.read_parquet(root/'data/curated/sequences.parquet').sort_values('length'); training_ids=set(json.loads((bundle/'training_data_manifest.json').read_text())['training_sequences']); seq=seq.loc[seq.sequence_sha256.isin(training_ids)]; chosen=seq.iloc[np.linspace(0,len(seq)-1,6).astype(int)]; fasta=fixtures/'PUBLIC_REAL_SEQUENCE_OFFLINE_SMOKE.faa'
    with fasta.open('w') as f:
        for i,r in enumerate(chosen.itertuples(index=False)): f.write(f'>PUBLIC_SMOKE_{i}_{r.sequence_sha256}\n{r.normalized_sequence}\n')
        f.write('>EXPLICIT_INVALID_UNIT_FIXTURE_NOT_PERFORMANCE_DATA\nACD*EF\n')
    driver=root/'scripts/offline_predict_driver.py'; driver.write_text("import os,socket,sys,urllib.request\nfrom pathlib import Path\ndef blocked(*a,**k): raise RuntimeError('Network attempted during offline inference')\nsocket.socket.connect=blocked\nsocket.socket.connect_ex=blocked\nsocket.create_connection=blocked\nsocket.getaddrinfo=blocked\nurllib.request.urlopen=blocked\nos.chdir(sys.argv[1])\nfrom omvseq.cli import main\nraise SystemExit(main(sys.argv[2:]))\n")
    outputs=[]; prefix=[]; mechanism='Python socket/DNS/HTTP blocker; installed wheel under Python -I, outside project config directory'
    if pathlib.Path('/usr/bin/unshare').exists():
        probe=subprocess.run(['/usr/bin/unshare','--net','--','true'],capture_output=True,text=True)
        (root/'reports/network_namespace_probe.log').write_text(probe.stdout+probe.stderr)
        if probe.returncode==0: prefix=['/usr/bin/unshare','--net','--']; mechanism='Disconnected Linux network namespace plus Python socket/DNS/HTTP blocker; installed wheel under Python -I'
    marker=bundle/('FREEZE.json' if (bundle/'FREEZE.json').exists() else 'EXPLORATORY.json'); before=sha256(marker)
    for batch in [1,8]:
        output=root/f'tmp/offline_predictions_batch{batch}.tsv'; outputs.append(output)
        command=[str(clean/'bin/python'),'-I',str(driver),str(root/'tmp'),'predict','--bundle',str(bundle),'--fasta',str(fasta),'--out',str(output),'--offline','--batch-size',str(batch)]
        logs.append(s.run(prefix+command,stage='offline-inference',peak=200_000_000,log=f'reports/offline_predict_batch{batch}.log',timeout=1800))
    one=pd.read_csv(outputs[0],sep='\t').sort_values(['protein_id','sequence_sha256']).reset_index(drop=True); many=pd.read_csv(outputs[1],sep='\t').sort_values(['protein_id','sequence_sha256']).reset_index(drop=True)
    if not one[['protein_id','sequence_sha256','status','rank_within_input','applicability_flag','quality_flags']].equals(many[['protein_id','sequence_sha256','status','rank_within_input','applicability_flag','quality_flags']]): raise RuntimeError('Batch-dependent row/status outputs')
    valid=one.association_score.notna(); diff=float(np.max(np.abs(one.loc[valid,'association_score'].to_numpy()-many.loc[valid,'association_score'].to_numpy()))) if valid.any() else None
    tolerance=.001 if uses_plm else 1e-10
    if diff is None or diff>tolerance: raise RuntimeError('Single versus batch numerical inconsistency')
    if not one.loc[one.protein_id.eq('EXPLICIT_INVALID_UNIT_FIXTURE_NOT_PERFORMANCE_DATA'),'association_score'].isna().all(): raise RuntimeError('Invalid sequence assigned a numeric low score')
    import joblib
    from .features.pipeline import load_features
    X,index,names=load_features(root);classifier=joblib.load(bundle/'classifier/model.joblib');scored=one.loc[valid];cached,_=classifier.predict(X[[index[h] for h in scored.sequence_sha256]])
    cache_difference=float(np.max(np.abs(cached-scored.association_score.to_numpy())))
    if cache_difference>tolerance:raise RuntimeError('Offline inference differs from the frozen training representation cache beyond registered tolerance')
    if sha256(marker)!=before: raise RuntimeError('Inference modified bundle marker')
    result={'status':'PASS','checked_at':time.time(),'wheel':str(wheel),'wheel_sha256':sha256(wheel),'bundle_marker_sha256':before,'model_payload_sha256':sha256(bundle/'classifier/model.joblib'),'prediction_payload_sha256':{x:sha256(bundle/x) for x in ['classifier/model.joblib','feature_spec.json','encoder_reference.json','score_policy.json','applicability_policy.json','preprocessing/definition.json']},'network_isolation':mechanism,'python_isolated_mode':True,'clean_installed_environment':str(clean),'working_directory_without_config':str(root/'tmp'),'real_public_smoke_sequences':len(chosen),'invalid_unit_fixture_rows':1,'performance_claim':False,'batch_max_abs_difference':diff,'registered_score_tolerance':tolerance,'training_cache_vs_offline_max_abs_difference':cache_difference,'native_PLM_runtime':uses_plm,'bundle_unchanged':True,'commands':logs}
    atomic_json(root/'reports/offline_verification.json',result); return result
