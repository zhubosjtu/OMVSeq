from __future__ import annotations
import hashlib,json,os,pathlib,time
import numpy as np,pandas as pd
from ..storage import Storage,atomic_json,sha256
from ..stages import stage
from .physicochemical import matrix,FEATURE_VERSION

def build(c,a):
    root=pathlib.Path(c['_root'])
    if a.kind=='embedding' and c['project']['version']=='0.2.0':
        if a.encoder!='esm2_150m':raise RuntimeError('Only the measured frozen native ESM-2 150M backend is enabled on this CPU host')
        from ..workflow_v2 import run
        from argparse import Namespace
        return run(c,Namespace(through='features',resume=True))
    if a.kind=='embedding':
        from .embedding import build_embeddings
        return build_embeddings(c,a)
    seq=pd.read_parquet(root/'data/curated/sequences.parquet'); seq=seq.sort_values('sequence_sha256').reset_index(drop=True); folder=root/'features/physicochemical'; folder.mkdir(parents=True,exist_ok=True)
    with stage(c,'P4','omvseq features --config configs/project.yaml --kind physicochemical',inputs=[root/'data/curated/sequences.parquet',root/'uv.lock']) as r:
        key={'sequence_table_sha256':sha256(root/'data/curated/sequences.parquet'),'definition_version':FEATURE_VERSION,'definition_sha256':sha256(pathlib.Path(__file__).with_name('physicochemical.py')),'software_lock_sha256':sha256(root/'uv.lock')}
        manifest_path=folder/'manifest.json'
        if manifest_path.exists():
            old=json.loads(manifest_path.read_text())
            if old['cache_key']==key and all((folder/x['path']).exists() and sha256(folder/x['path'])==x['sha256'] and sha256(folder/x['index'])==x['index_sha256'] for x in old['shards']):
                r.update(summary=f'Verified cached CPU features: {old["rows"]} proteins, {old["dimensions"]} dimensions',outputs=[manifest_path,folder/'feature_spec.json']+[folder/x[k] for x in old['shards'] for k in ['path','index']],metrics=old)
                return old
        s=Storage(root); shards=[]; names=None; start=time.monotonic()
        with s.reserve('P4-physicochemical',500_000_000,[folder]):
            for offset in range(0,len(seq),int(c['features']['shard_size'])):
                chunk=seq.iloc[offset:offset+int(c['features']['shard_size'])]; x,names=matrix(chunk.normalized_sequence); path=folder/f'shard_{offset:08d}.npy'; part=path.with_name(path.name+'.partial')
                with part.open('wb') as f: np.save(f,x,allow_pickle=False)
                os.replace(part,path); idx=folder/f'index_{offset:08d}.tsv'; chunk[['sequence_sha256']].to_csv(idx,sep='\t',index=False)
                shards.append({'path':path.name,'index':idx.name,'index_sha256':sha256(idx),'sha256':sha256(path),'shape':list(x.shape),'dtype':str(x.dtype),'row_start':offset})
            spec={'version':FEATURE_VERSION,'names':names,'input':'normalized amino acid sequence only','nonfeatures':['protein name','species','study','GO','OMV/localization annotations'],'missing':'NaN retained; imputer fitted only on training fold','definitions_source_sha256':key['definition_sha256']}
            atomic_json(folder/'feature_spec.json',spec); manifest={'cache_key':key,'shards':shards,'rows':len(seq),'dimensions':len(names),'elapsed_seconds':time.monotonic()-start,'feature_spec_sha256':sha256(folder/'feature_spec.json')}; atomic_json(manifest_path,manifest)
        r.update(summary=f'CPU sequence-only features: {len(seq)} proteins, {len(names)} dimensions; no metadata/OMV annotation inputs; NaN retained for fold-local preprocessing',outputs=[manifest_path,folder/'feature_spec.json']+[folder/x[k] for x in shards for k in ['path','index']],metrics=manifest)
    return manifest

def load_features(root):
    root=pathlib.Path(root); folder=root/'features/physicochemical'; folder.mkdir(parents=True,exist_ok=True); manifest=json.loads((folder/'manifest.json').read_text()); arrays=[]; ids=[]
    for shard in manifest['shards']:
        if sha256(folder/shard['path'])!=shard['sha256'] or sha256(folder/shard['index'])!=shard['index_sha256']: raise RuntimeError('Feature shard/index checksum mismatch')
        a=np.load(folder/shard['path'],allow_pickle=False)
        if list(a.shape)!=shard['shape'] or str(a.dtype)!=shard['dtype']: raise RuntimeError('Feature shard shape/dtype mismatch')
        arrays.append(a); ids.extend(pd.read_csv(folder/shard['index'],sep='\t').sequence_sha256)
    spec=json.loads((folder/'feature_spec.json').read_text()); return np.concatenate(arrays),{x:i for i,x in enumerate(ids)},spec['names']

# Feature layout is explicit so CPU controls never consume the frozen PLM columns.
_load_physicochemical=load_features

def feature_manifest(root):
    root=pathlib.Path(root);joint=root/'features/joint/manifest.json'
    return joint if joint.exists() else root/'features/physicochemical/manifest.json'

def build_joint(root):
    root=pathlib.Path(root);out=root/'features/joint';out.mkdir(parents=True,exist_ok=True);plm=root/'features/embeddings/esm2_150m_native';manifest=json.loads((plm/'manifest.json').read_text());context=json.loads((plm/'context.json').read_text())
    if manifest['status']!='PASS' or manifest['context']!=context:raise RuntimeError('Complete frozen encoder cache required')
    if context['adapter_sha256']!=sha256(root/'src/omvseq/features/native_esm.py') or context['encoder_pin_sha256']!=sha256(root/'locks/esm2_150m_native.json'):raise RuntimeError('Frozen encoder definition changed')
    if sha256(plm/'index.parquet')!=manifest['index_sha256']:raise RuntimeError('Encoder index integrity')
    x,index,names=_load_physicochemical(root);encoder_index=pd.read_parquet(plm/'index.parquet');expected=set(index)
    if set(encoder_index.sequence_sha256)!=expected or encoder_index.sequence_sha256.duplicated().any():raise RuntimeError('Physicochemical/PLM sequence sets differ')
    canonical=pd.read_parquet(root/'data/curated/sequences.parquet');fixed=pd.read_parquet(root/'data/staging/v2_fixed_sequence_pool/sequences.parquet')
    if canonical.set_index('sequence_sha256').normalized_sequence.to_dict()!=fixed.set_index('sequence_sha256').normalized_sequence.to_dict():raise RuntimeError('Fixed representation sequence pool changed')
    y=np.empty((len(index),1920),dtype=np.float32)
    for shard,part in encoder_index.groupby('shard'):
        if sha256(plm/shard)!=manifest['shards'][shard]:raise RuntimeError('Encoder shard integrity')
        values=np.load(plm/shard,allow_pickle=False)
        for row in part.itertuples(index=False):y[index[row.sequence_sha256]]=values[row.row].reshape(-1).astype(np.float32)
    if not np.isfinite(y).all():raise RuntimeError('Nonfinite frozen representation')
    full=np.concatenate([x,y],axis=1);feature_names=names+[f'esm_global_{i:04d}' for i in range(640)]+[f'esm_N128_{i:04d}' for i in range(640)]+[f'esm_C128_{i:04d}' for i in range(640)]
    with Storage(root).reserve('P5-joint-pooled-feature-layout',1_000_000_000,[out]):
        path=out/'features.npy';part=out/'features.npy.partial'
        with part.open('wb') as f:np.save(f,full,allow_pickle=False)
        part.replace(path);ordered=sorted(index,key=index.get);pd.DataFrame({'sequence_sha256':ordered}).to_parquet(out/'index.parquet',index=False)
        atomic_json(out/'feature_spec.json',dict(names=feature_names,definitions_source_sha256=sha256(root/'src/omvseq/features/physicochemical.py'),physicochemical_dimensions=len(names),global_dimensions=640,terminal_dimensions=1280,columns=['physicochemical','ESM_global','ESM_N128','ESM_C128'],input='normalized protein sequence only',metadata_as_features=False))
        atomic_json(out/'manifest.json',dict(status='PASS',rows=len(index),dimensions=len(feature_names),source_manifests={'features/physicochemical/manifest.json':sha256(root/'features/physicochemical/manifest.json'),'features/embeddings/esm2_150m_native/manifest.json':sha256(plm/'manifest.json')},files={p.name:sha256(p) for p in [path,out/'index.parquet',out/'feature_spec.json']}))
    return out/'manifest.json'

def load_features(root):
    root=pathlib.Path(root);folder=root/'features/joint';path=folder/'manifest.json'
    if not path.exists():return _load_physicochemical(root)
    manifest=json.loads(path.read_text())
    for rel,h in manifest['source_manifests'].items():
        if sha256(root/rel)!=h:raise RuntimeError('Joint feature dependency changed')
    for name,h in manifest['files'].items():
        if sha256(folder/name)!=h:raise RuntimeError('Joint feature file integrity')
    array=np.load(folder/'features.npy',allow_pickle=False);ids=pd.read_parquet(folder/'index.parquet').sequence_sha256.tolist();names=json.loads((folder/'feature_spec.json').read_text())['names']
    if array.shape!=(manifest['rows'],manifest['dimensions']) or len(ids)!=len(set(ids)) or len(names)!=array.shape[1]:raise RuntimeError('Joint feature layout mismatch')
    return array,{h:i for i,h in enumerate(ids)},names
