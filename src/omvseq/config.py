import os,pathlib,json

def load(path='configs/project.yaml'):
    import yaml
    p=pathlib.Path(path).resolve()
    with p.open() as f: c=yaml.safe_load(f)
    root=pathlib.Path(c['project']['root']).resolve()
    if root!=p.parent.parent: raise ValueError('Config root must match its project directory')
    if c['storage']['hard_limit_bytes']>3_000_000_000_000 or c['storage']['admission_limit_bytes']>2_400_000_000_000: raise ValueError('Disk policy exceeds authorized maximum')
    if not c['data']['public_only'] or c['data']['raw_ms_download_enabled']: raise ValueError('Public-only/no-raw-MS policy required')
    if c['release']['public_publish']: raise ValueError('Public publication not authorized')
    for k,sub in {'TMPDIR':'tmp','TMP':'tmp','TEMP':'tmp','XDG_CACHE_HOME':'cache/xdg','HF_HOME':'cache/huggingface','HF_HUB_CACHE':'cache/huggingface/hub','HF_XET_CACHE':'cache/huggingface/xet','TORCH_HOME':'cache/torch','PIP_CACHE_DIR':'cache/pip','UV_CACHE_DIR':'cache/uv','MPLCONFIGDIR':'cache/matplotlib','PYTHONPYCACHEPREFIX':'cache/pycache'}.items():
        os.environ[k]=str(root/sub); (root/sub).mkdir(parents=True,exist_ok=True)
    audit_path=root/'reports/data_audit.json'
    eligible=bool(json.loads(audit_path.read_text()).get('initial_scientific_gate_passed')) if audit_path.exists() else False
    for name,encoder in c.get('encoders',{}).items():
        if encoder.get('enabled')=='auto':
            encoder['enabled']=bool(eligible and (name=='esm2_150m' or c['compute']['gpu']))
            encoder['auto_resolution_reason']='Public A-tier gate plus resolved hardware; immutable weights/interface still require encoder preflight'
    c['_root']=str(root)
    return c
