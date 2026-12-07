from __future__ import annotations
import hashlib,json,math,os,pathlib,tempfile,importlib,importlib.metadata
import joblib,numpy as np,pandas as pd
from Bio import SeqIO
from ..curation.sequence import normalize
from ..features.physicochemical import matrix
from ..storage import sha256,atomic_json
from ..evaluation.metrics import ranking_metrics

PREDICTION_COLUMNS=['protein_id','sequence_sha256','length','association_score','rank_within_input','percentile_within_input','ensemble_sd','applicability_flag','quality_flags','long_sequence_strategy','seen_in_supervised_training','known_public_evidence_flag','model_version','status']

def verify_bundle(bundle,require_frozen=False):
    bundle=pathlib.Path(bundle).resolve(); frozen=bundle/'FREEZE.json'; prototype=bundle/'EXPLORATORY.json'
    if require_frozen and not frozen.exists(): raise RuntimeError('Independent external validation requires a genuinely frozen model; exploratory prototype cannot substitute')
    marker=frozen if frozen.exists() else prototype
    if not marker.exists(): raise RuntimeError('Bundle has no verified freeze/prototype manifest')
    info=json.loads(marker.read_text())
    if require_frozen and info.get('status')!='FROZEN_RESEARCH_MODEL': raise RuntimeError('Bundle manifest does not certify a frozen research model')
    actual=set()
    for current,dirs,files in os.walk(bundle,followlinks=False):
        if 'external_private' in dirs: raise RuntimeError('Private directory is forbidden inside a public model bundle')
        for name in dirs:
            if (pathlib.Path(current)/name).is_symlink(): raise RuntimeError('Bundle directory symlink forbidden')
        for name in files: actual.add(str((pathlib.Path(current)/name).relative_to(bundle)))
    expected=set(info['files'])|{'checksums.tsv',marker.name}
    if actual!=expected: raise RuntimeError('Unexpected or missing bundle contents; refusing packaging/inference')
    for p,h in info['files'].items():
        raw_path=bundle/p; path=raw_path.resolve()
        if not path.is_relative_to(bundle) or raw_path.is_symlink() or not path.is_file() or sha256(path)!=h: raise RuntimeError(f'Bundle integrity error: {p}')
    if sha256(bundle/'checksums.tsv')!=info['checksums_sha256']: raise RuntimeError('Checksum manifest integrity error')
    return bundle,info

def predict_frame(bundle,fasta,batch_size=8,threads=8):
    bundle,info=verify_bundle(bundle); spec=json.loads((bundle/'feature_spec.json').read_text())
    from ..features import physicochemical
    if sha256(pathlib.Path(physicochemical.__file__))!=spec['definitions_source_sha256']: raise RuntimeError('Installed feature implementation differs from frozen specification; use the pinned software wheel')
    implementation=bundle/'software_implementation.json'
    if implementation.exists():
        definition=json.loads(implementation.read_text());package_root=pathlib.Path(__file__).resolve().parents[1]
        for rel,h in definition.get('relative_source_sha256',{}).items():
            path=(package_root/rel).resolve()
            if not path.is_relative_to(package_root) or not path.is_file() or sha256(path)!=h:raise RuntimeError('Installed package differs from frozen source inventory')
        if not definition.get('relative_source_sha256') and not definition.get('module_sha256'):raise RuntimeError('Empty source inventory')
        for name,h in definition.get('module_sha256',{}).items():
            if sha256(pathlib.Path(importlib.import_module(name).__file__))!=h: raise RuntimeError('Prediction implementation differs from bundle; use its pinned software wheel')
    elif info.get('status') in ['FROZEN_RESEARCH_MODEL','EXPLORATORY_NOT_FROZEN']: raise RuntimeError('Bundle software implementation pin missing')
    if (bundle/'software_versions.json').exists():
        pinned=json.loads((bundle/'software_versions.json').read_text())
        for dependency in ['numpy','scikit-learn','biopython']:
            if pinned.get(dependency)!=importlib.metadata.version(dependency): raise RuntimeError('Dependency version differs from bundle: '+dependency)
    encoder_reference=json.loads((bundle/'encoder_reference.json').read_text()); encoder=None
    if encoder_reference['type']=='native_fair_esm_2.0':
        from ..features.native_esm import NativeESM
        encoder=NativeESM(bundle,json.loads((bundle/encoder_reference['pin']).read_text()),threads=max(1,int(threads)))
    elif encoder_reference['type']!='none':raise RuntimeError('Unsupported frozen encoder backend')
    policy=json.loads((bundle/'applicability_policy.json').read_text()); known=set(json.loads((bundle/'training_data_manifest.json').read_text())['public_positive_sequence_hashes']); model=joblib.load(bundle/'classifier/model.joblib')
    if not hasattr(model,'predict'): raise RuntimeError('Unsupported frozen classifier type')
    training=set(model.training_ids_); rows=[]; sequences={}; positions={}
    for record in SeqIO.parse(str(fasta),'fasta'):
        obj=normalize(str(record.seq)); h=obj['sequence_sha256']; rows.append(dict(protein_id=record.id,sequence_sha256=h,length=obj['length'],association_score=None,rank_within_input=None,percentile_within_input=None,ensemble_sd=None,applicability_flag='TECHNICAL_FAILURE' if not obj['valid'] else '',quality_flags=obj['quality_flags'],long_sequence_strategy='full_windows_1000_overlap128_global_N128_C128' if encoder is not None else 'full_sequence_physicochemical',seen_in_supervised_training=h in training,known_public_evidence_flag=h in known,model_version=info['model_version'],status='INVALID_SEQUENCE' if not obj['valid'] else 'PENDING'))
        if obj['valid']: sequences[h]=obj['normalized_sequence']
    hashes=list(sequences)
    for offset in range(0,len(hashes),max(1,batch_size)):
        chunk=hashes[offset:offset+max(1,batch_size)]; x,names=matrix([sequences[h] for h in chunk])
        if encoder is not None:
            pooled=encoder.encode([sequences[h] for h in chunk],batch_size=1,token_budget=4096).astype(np.float16).astype(np.float32).reshape(len(chunk),-1)
            x=np.concatenate([x,pooled],axis=1);names=names+[f'esm_global_{i:04d}' for i in range(640)]+[f'esm_N128_{i:04d}' for i in range(640)]+[f'esm_C128_{i:04d}' for i in range(640)]
        if names!=spec['names']: raise RuntimeError('Feature definition/order differs from bundle')
        p,sd=model.predict(x); z=model.preprocessor_.transform(x[:,model.columns_]); distance=np.sqrt(np.mean(z**2,axis=1))
        for i,h in enumerate(chunk): positions[h]=(float(p[i]),float(sd[i]),float(distance[i]))
    unique_scores={h:v[0] for h,v in positions.items()}; order=sorted(unique_scores,key=lambda h:(-unique_scores[h],h)); ranks={h:i+1 for i,h in enumerate(order)}
    for row in rows:
        h=row['sequence_sha256']
        if h not in positions: continue
        score,sd,distance=positions[h]; flags=[]
        if sum(x not in 'ACDEFGHIKLMNPQRSTVWY' for x in sequences[h])/len(sequences[h])>policy['quality_warning_fraction']: flags.append('LOW_SEQUENCE_QUALITY')
        lo,hi=policy['length_range']
        if row['length']<lo or row['length']>hi: flags.append('EXTREME_LENGTH')
        if distance>policy['distance_threshold']: flags.append('DISTANT_FROM_TRAINING')
        if sd>policy['ensemble_sd_threshold']: flags.append('HIGH_ENSEMBLE_DISAGREEMENT')
        row.update(association_score=score,ensemble_sd=sd,rank_within_input=ranks[h],percentile_within_input=100*(1-(ranks[h]-1)/max(1,len(order))),applicability_flag=';'.join(flags) if flags else 'IN_DOMAIN',status='OK' if (bundle/'FREEZE.json').exists() else 'OK_EXPLORATORY_MODEL')
    df=pd.DataFrame(rows,columns=PREDICTION_COLUMNS)
    if len(df): df=df.sort_values(['rank_within_input','sequence_sha256','protein_id'],na_position='last',kind='stable')
    return df,info

def predict(c,a):
    out=pathlib.Path(a.out).resolve()
    if out.is_relative_to(pathlib.Path(a.bundle).resolve()):raise ValueError('Prediction outputs must be outside the immutable model bundle')
    out.parent.mkdir(parents=True,exist_ok=True); frame,info=predict_frame(a.bundle,a.fasta,a.batch_size,a.threads); part=out.with_name(out.name+'.partial'); frame.to_csv(part,sep='\t',index=False); os.replace(part,out)
    atomic_json(out.with_suffix(out.suffix+'.metadata.json'),{'model_version':info['model_version'],'bundle_marker_sha256':sha256(pathlib.Path(a.bundle)/('FREEZE.json' if (pathlib.Path(a.bundle)/'FREEZE.json').exists() else 'EXPLORATORY.json')),'input_sha256':sha256(a.fasta),'rows':len(frame),'technical_failures':int((~frame.status.str.startswith('OK')).sum()),'ranking_complete':bool(frame.status.str.startswith('OK').all()),'score_semantics':'OMV association support score; not calibrated packaging probability','percentile_scope':'unique valid sequences within this input, not a whole-proteome percentile unless a complete proteome was supplied','offline':True})
    return {'out':str(out),'rows':len(frame),'model_version':info['model_version'],'status':'PREDICTED'}

def external_evaluate(c,a):
    bundle,info=verify_bundle(a.bundle,require_frozen=True); out=pathlib.Path(a.out).resolve()
    if out.is_relative_to(bundle):raise ValueError('Validation outputs must be outside the immutable model bundle')
    out.mkdir(parents=True,exist_ok=True); freeze_before=sha256(bundle/'FREEZE.json')
    if a.positive_fasta:
        if a.proteome or a.positives: raise ValueError('Choose positive-only FASTA OR complete proteome plus known IDs')
        frame,_=predict_frame(bundle,a.positive_fasta,a.batch_size,a.threads); frame.drop(columns=['rank_within_input','percentile_within_input']).to_csv(out/'positive_only_scores.tsv',sep='\t',index=False); result={'mode':'positive_only','input_sha256':sha256(a.positive_fasta),'rows':len(frame),'unique_sequences':int(frame.sequence_sha256.nunique()),'technical_coverage':float(frame.status.eq('OK').mean()) if len(frame) else None,'score_summary':{k:float(v) if pd.notna(v) and np.isfinite(v) else None for k,v in pd.to_numeric(frame.association_score,errors='coerce').describe().items()},'no_background_metrics':'No whole-proteome rank/EF/specificity/PPV/accuracy without reliable background; no absolute threshold is frozen'}
    else:
        if not a.proteome or not a.positives: raise ValueError('Complete proteome and positives ID table are both required')
        frame,_=predict_frame(bundle,a.proteome,a.batch_size,a.threads); ids=pd.read_csv(a.positives,sep='\t',dtype=str).iloc[:,0].dropna().tolist(); known=set(ids); aliases={}
        for record in SeqIO.parse(str(a.proteome),'fasta'):
            h=normalize(str(record.seq))['sequence_sha256']; values=[record.id]; bits=record.id.split('|')
            if len(bits)>=3 and bits[0] in ['sp','tr','ref','gb','emb']: values.append(bits[1])
            for value in list(values):
                if '.' in value and value.rsplit('.',1)[1].isdigit(): values.append(value.rsplit('.',1)[0])
            for value in values: aliases.setdefault(value,set()).add(h)
        ambiguous={x for x in known if len(aliases.get(x,set()))>1}; found={x for x in known if len(aliases.get(x,set()))==1}; labels={next(iter(aliases[x])) for x in found}; unique=frame.drop_duplicates('sequence_sha256').copy(); unique['observed_omv']=unique.sequence_sha256.isin(labels).astype(int); frame['private_known_positive']=frame.sequence_sha256.isin(labels); frame.to_csv(out/'proteome_scores.tsv',sep='\t',index=False)
        metrics=[ranking_metrics(unique.observed_omv,unique.association_score.fillna(np.nan),unique.sequence_sha256,q) for q in [.01,.05,.10]]; result={'mode':'complete_proteome','proteome_sha256':sha256(a.proteome),'positives_sha256':sha256(a.positives),'original_positive_ID_rows':len(ids),'unique_positive_IDs':len(known),'ambiguous_positive_IDs':sorted(known&ambiguous),'mapped_positive_IDs':len(found),'unmapped_positive_IDs':sorted(known-found),'unique_positive_sequences':len(labels),'unique_background_sequences':len(unique),'metrics':metrics,'exact_training_overlap':int(unique.seen_in_supervised_training.sum()),'duplicate_positive_ID_rows':len(ids)-len(known),'ID_mapping_rule':'exact FASTA identifier, standard pipe accession and versionless accession, only when mapping to one unique sequence'}
    from .homology import audit_external
    lineage=audit_external(bundle,a.positive_fasta or a.proteome,out,a.threads); result['homology_tier_counts']=lineage.supervised_homology_tier.value_counts().to_dict()
    if not a.positive_fasta:
        lineage_map=lineage.set_index('sequence_sha256').supervised_homology_tier.to_dict(); stratified=[]
        for tier in sorted(lineage.supervised_homology_tier.unique()):
            group_labels=np.array([int(h in labels and lineage_map.get(h)==tier) for h in unique.sequence_sha256])
            for q in [.01,.05,.10]: stratified.append(dict(homology_tier=tier,**ranking_metrics(group_labels,unique.association_score.fillna(np.nan),unique.sequence_sha256,q)))
        result['homology_stratified_known_positive_metrics_same_full_background']=stratified
    if sha256(bundle/'FREEZE.json')!=freeze_before: raise RuntimeError('External evaluation modified frozen model')
    result.update(model_version=info['model_version'],model_changed=False,training_triggered=False,private_files_copied_to_public=False); atomic_json(out/'external_evaluation.json',result); return result
