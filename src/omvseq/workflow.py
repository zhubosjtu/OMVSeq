from __future__ import annotations
import argparse,json,pathlib
from .storage import Storage,sha256,atomic_json
from .stages import verify_stage

def run(c,a):
    root=pathlib.Path(c['_root']); Storage(root).recover()
    from .preflight import preflight
    from .sources.pipeline import discover,acquire
    from .curation.pipeline import curate,audit
    from .evaluation.policy import register
    from .splits.pipeline import build as split
    from .features.pipeline import build as features
    from .models.pipeline import train
    from .evaluation.pipeline import evaluate,report
    from .freeze import fit_release,freeze,create_bundle,package
    from .verification import verify_offline
    commands=[('preflight','P0',lambda:preflight(c)),('discover','P1',lambda:discover(c)),('acquire','P1',lambda:acquire(c,argparse.Namespace(manifest='registry/assets.parquet'))),('curate','P2',lambda:curate(c)),('audit',None,lambda:audit(c)),('register-evaluation',None,lambda:register(c)),('split','P3',lambda:split(c)),('features','P4',lambda:features(c,argparse.Namespace(kind='physicochemical'))),('embedding-150m','P5',lambda:features(c,argparse.Namespace(kind='embedding',encoder='esm2_150m'))),('embedding-650m','P5',lambda:features(c,argparse.Namespace(kind='embedding',encoder='esm2_650m'))),('train-H',None,lambda:train(c,argparse.Namespace(benchmark='H'))),('train-S',None,lambda:train(c,argparse.Namespace(benchmark='S'))),('train-G',None,lambda:train(c,argparse.Namespace(benchmark='G'))),('evaluate','P7',lambda:evaluate(c)),('report',None,lambda:report(c)),('fit-release',None,lambda:fit_release(c)),('freeze','P8',None)]
    names=[x[0] for x in commands]
    if a.from_stage not in names or a.through not in names: raise ValueError('Unknown stage; supported: '+', '.join(names))
    active=False; result=[]
    for name,stage,fn in commands:
        if name==a.from_stage: active=True
        if not active: continue
        cached=False
        if a.resume and name!='preflight':
            cached=bool(stage and verify_stage(root,stage))
            if name.startswith('train-'):
                p=root/f'runs/development/{name[-1]}/summary.json'; cached=False
                if p.exists():
                    summary=json.loads(p.read_text()); cached=summary.get('status')=='ASSESSMENT_COMPLETE'
                    for fold in summary.get('folds',[]):
                        if fold.get('models'):
                            cached=cached and fold.get('snapshot_sha256')==sha256(root/'data/curated/snapshot.json') and fold.get('feature_manifest_sha256')==sha256(root/'features/physicochemical/manifest.json')
                            cached=cached and all((root/m['model_path']).is_file() and sha256(root/m['model_path'])==m['model_sha256'] for m in fold['models'])
            if name=='fit-release':
                p=root/'runs/release_fit/fit_manifest.json'; cached=p.exists() and json.loads(p.read_text())['data_snapshot_sha256']==sha256(root/'data/curated/snapshot.json') and json.loads(p.read_text())['feature_manifest_sha256']==sha256(root/'features/physicochemical/manifest.json') and sha256(root/'runs/release_fit/model.joblib')==json.loads(p.read_text())['model_sha256']
            if name=='report': cached=(root/'reports/PUBLIC_REPORT.md').exists() and verify_stage(root,'P7')
        if name=='freeze':
            audit_result=json.loads((root/'reports/data_audit.json').read_text())
            if not audit_result['initial_scientific_gate_passed']:
                prototype=root/'release/prototype-0.1.0'
                if not prototype.exists(): result.append(create_bundle(c,prototype,frozen=False))
                result.append(verify_offline(root,prototype)); result.append(package(c,argparse.Namespace(bundle=str(prototype),include_encoder=True)))
            result.append(freeze(c,argparse.Namespace(out='release/v0.1.0')))
        elif cached: result.append({'stage':name,'status':'VERIFIED_CACHE'})
        else: result.append({'stage':name,'result':fn()})
        if name==a.through: break
    return result
