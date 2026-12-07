import json,os,pathlib,platform,shutil,subprocess,time
from .storage import Storage,atomic_json
from .stages import stage,versions

def preflight(c):
    root=pathlib.Path(c['_root'])
    with stage(c,'P0','omvseq preflight --config configs/project.yaml') as r:
        s=Storage(root); recovered=s.recover(); stat=s.status()
        gpu=subprocess.run(['nvidia-smi','--query-gpu=name,memory.total,memory.free,driver_version','--format=csv,noheader'],capture_output=True,text=True) if shutil.which('nvidia-smi') else None
        environment={k:v for k,v in os.environ.items() if k.endswith(('CACHE_DIR','CACHE_HOME','HOME','CONFIGDIR','INSTALL_DIR','BIN_DIR')) and k not in ['HOME','CODEX_HOME']}
        hardware={'cpu_count':os.cpu_count(),'ram_bytes':os.sysconf('SC_PAGE_SIZE')*os.sysconf('SC_PHYS_PAGES'),'gpu_available':bool(gpu and gpu.returncode==0),'gpu_probe':gpu.stdout+gpu.stderr if gpu else 'nvidia-smi unavailable','disk':stat,'environment_paths':environment,'versions':versions(),'quota_policy':'Existing shared ext4; no quota modification; bounded supervised writers only','recovered_reservations':recovered}
        atomic_json(root/'reports/preflight.json',hardware)
        test=subprocess.run([os.sys.executable,'-m','unittest','discover','-s','tests','-p','test_storage_bootstrap.py','-v'],cwd=root,capture_output=True,text=True)
        (root/'reports/p0_storage_tests.log').write_text(test.stdout+test.stderr)
        if test.returncode: raise RuntimeError('P0 storage gate failed; reports/p0_storage_tests.log')
        r.update(summary=f"CPU={hardware['cpu_count']}, RAM={hardware['ram_bytes']} B; GPU={hardware['gpu_available']}; storage tests PASS; occupied={stat['conservative_bytes']} B",outputs=[root/'reports/preflight.json',root/'reports/p0_storage_tests.log'],metrics=hardware)
    return hardware
