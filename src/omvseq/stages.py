from __future__ import annotations
import contextlib,datetime,hashlib,shutil,importlib.metadata,json,os,pathlib,platform,subprocess,time,traceback
from .storage import Storage,atomic_json,sha256
STAGES={f'P{i}':'NOT_STARTED' for i in range(9)}
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def code_hash(root):
    h=hashlib.sha256()
    for folder in ['src','scripts','tests']:
        for p in sorted((pathlib.Path(root)/folder).rglob('*.py')):
            h.update(str(p.relative_to(root)).encode()); h.update(p.read_bytes())
    return h.hexdigest()
def versions():
    result={'python':platform.python_version(),'platform':platform.platform()}
    for n in ['numpy','pandas','pyarrow','scikit-learn','biopython','PyYAML','torch','transformers','pytest','uv']:
        try: result[n]=importlib.metadata.version(n)
        except importlib.metadata.PackageNotFoundError: result[n]=None
    return result

def update_progress(root):
    root=pathlib.Path(root); rows=[]
    for p in STAGES:
        path=root/f'state/stages/{p}/stage_status.json'
        s=json.loads(path.read_text()) if path.exists() else {'status':'NOT_STARTED','summary':'Not started','recovery_command':f'omvseq run --config configs/project.yaml --through freeze --resume'}
        rows.append(f"| {p} | {s['status']} | {s.get('summary','').replace('|','/').replace(chr(10),' ')} |")
    active_path=root/'state/active_version.json'
    active=json.loads(active_path.read_text()) if active_path.exists() else {'version':'0.1.0','status':'RUNNING'}
    text='# OMVSeq progress\n\nActive version: '+active['version']+' — '+active['status']+'\n\nUpdated: '+now()+'\n\n'
    if active['version']=='0.2.0':
        completion='completed and offline delivered' if active['status'].startswith('COMPLETE') else 'work is running'
        text+=f'v0.1 pilot preserved at `versions/v0.1.0/SNAPSHOT.json`; successor public development {completion}. Prior public exposure is disclosed; no private data accessed.\n\n'
    text+='Project: `'+str(root)+'`. Public sequence-only P/U research; external_private excluded.\n\n'
    text+='| Stage | Status | Real evidence / limitation |\n|---|---|---|\n'+'\n'.join(rows)+'\n\n'
    text+='Decimal hard disk ceiling: 3,000,000,000,000 bytes. Atomic admission: 2,400,000,000,000 bytes, with filesystem headroom. No hard project quota on shared ext4; data downloads, training, evaluation and packaging use reservations and bounded subprocess supervision; project paths are metered. Raw MS downloads: 0.\n\n'
    audit_path=root/'reports/data_audit.json'
    if audit_path.exists() and (root/'data/curated/snapshot.json').exists():
        audit=json.loads(audit_path.read_text()); text+=f"真实公共快照：{audit['unique_sequences']:,} 条唯一参考序列；A 级阳性 {audit['A_positives']:,}；A+B 阳性 {audit['AB_positives']:,}。主证据门槛：{'通过' if audit['initial_scientific_gate_passed'] else '尚未通过'}。\n\n"
    storage_path=root/'state/storage_monitor.json'
    if storage_path.exists():
        storage=json.loads(storage_path.read_text()); text+=f"磁盘保守计量：当前 {storage['conservative_bytes']:,} bytes；采样观测峰值 {storage['measured_peak_bytes']:,} bytes。\n\n"
    offline_path=root/'reports/offline_engineering_fixture_verification.json'
    if offline_path.exists() and active['version']=='0.1.0':
        offline=json.loads(offline_path.read_text()); text+=f"软件工程自检：干净环境安装与断网预测 {offline['status']}，批量最大差异 {offline['batch_max_abs_difference']:.3g}；这是工程检查，不是外层性能或研究模型冻结。\n\n"
    for bench in ['H','S','G','H50']:
        completed=0
        for selection in (root/'runs/development'/bench).glob('*/selection.json'):
            rec=json.loads(selection.read_text())
            if rec.get('models') and all((root/m['model_path']).exists() and sha256(root/m['model_path'])==m['model_sha256'] for m in rec['models']): completed+=1
        if completed: text+=f"{bench}：已有 {completed} 个外层训练集合锁定模型（以模型校验和核对）。\n\n"
    native_path=root/'state/native_full_extraction.json'
    if native_path.exists() and active['version']=='0.2.0':
        native=json.loads(native_path.read_text());text+=f"冻结编码缓存：{native['completed']:,}/{native['total']:,} 条；{native['status']}。恢复：`source scripts/env.sh && .venv/bin/python scripts/supervise_full_native.py`。\n\n"
    text+='Public assets that may need manual downloading: [MANUAL_DOWNLOADS.md](MANUAL_DOWNLOADS.md). Other independent work continues.\n\n'
    text+='Recovery:\n```bash\ncd '+repr(str(root))+'\nsource scripts/env.sh\nomvseq storage status --config configs/project.yaml\n.venv/bin/python scripts/run_v2.py --resume\n```\n\n'
    for p in STAGES:
        path=root/f'state/stages/{p}/stage_status.json'
        if path.exists():
            s=json.loads(path.read_text())
            if s.get('failure_reason'): text+=f"{p} failure: {s['failure_reason']}\n\nRecovery: `{s.get('recovery_command','')}`\n\n"
    progress=root/'PROGRESS.md';temporary=progress.with_name(progress.name+f'.{os.getpid()}.partial');temporary.write_text(text);os.replace(temporary,progress)

@contextlib.contextmanager
def stage(config, name, command, inputs=(), outputs=None):
    root=pathlib.Path(config['_root']); d=root/'state/stages'/name; d.mkdir(parents=True,exist_ok=True)
    previous=d/'stage_status.json'
    if previous.exists():
        history=d/'attempts'/str(time.time_ns());history.mkdir(parents=True)
        for filename in ['stage_status.json','inputs_manifest.json','resolved_config.yaml','software_versions.json','output_checksums.tsv','stage_metrics.json']:
            old=d/filename
            if old.exists():shutil.copy2(old,history/filename)
    inputs=list(inputs); start=time.monotonic(); summary={'status':'RUNNING','started_at':now(),'command':command,'summary':command,'recovery_command':command,'code_sha256':code_hash(root)}
    def hashes(paths):
        return {str(pathlib.Path(p).relative_to(root)):sha256(p) for p in paths if pathlib.Path(p).is_file()}
    initial_input_hashes=hashes(inputs)
    atomic_json(d/'inputs_manifest.json',{'files':initial_input_hashes,'code_sha256':summary['code_sha256']})
    import yaml
    (d/'resolved_config.yaml').write_text(yaml.safe_dump({k:v for k,v in config.items() if not k.startswith('_')},allow_unicode=True,sort_keys=False))
    atomic_json(d/'software_versions.json',versions()); atomic_json(d/'stage_status.json',summary); update_progress(root)
    result={'outputs':outputs or [],'metrics':{},'summary':command,'status':'SUCCEEDED'}
    try:
        yield result
        if hashes(inputs)!=initial_input_hashes: raise RuntimeError('Stage input changed during execution; refusing mixed-input results')
        for output in result['outputs']:
            if not pathlib.Path(output).is_file(): raise RuntimeError(f'Missing stage output: {output}')
        checks=hashes(result['outputs'])
        (d/'output_checksums.tsv').write_text('path\tsha256\n'+''.join(f'{p}\t{h}\n' for p,h in sorted(checks.items())))
        atomic_json(d/'stage_metrics.json',dict(result['metrics'],elapsed_seconds=time.monotonic()-start,storage=Storage(root).status()))
        summary.update(status=result['status'],summary=result['summary'],ended_at=now())
    except BaseException as e:
        summary.update(status='BLOCKED' if type(e).__name__=='FreezeGateError' else 'FAILED',summary=str(e),failure_reason=traceback.format_exc(),ended_at=now())
        atomic_json(d/'stage_metrics.json',{'elapsed_seconds':time.monotonic()-start,'error':str(e),'storage':Storage(root).status()})
        (d/'output_checksums.tsv').write_text('path\tsha256\n')
        raise
    finally:
        atomic_json(d/'stage_status.json',summary); update_progress(root)

def verify_stage(root,name):
    root=pathlib.Path(root); d=root/'state/stages'/name
    try:
        s=json.loads((d/'stage_status.json').read_text())
        if s['status']!='SUCCEEDED': return False
        manifest=json.loads((d/'inputs_manifest.json').read_text())
        for p,h in manifest['files'].items():
            if sha256(root/p)!=h: return False
        for line in (d/'output_checksums.tsv').read_text().splitlines()[1:]:
            p,h=line.split('\t')
            if sha256(root/p)!=h: return False
        return True
    except (OSError,ValueError,KeyError): return False
