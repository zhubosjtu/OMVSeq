"""Resume the source-audited successor without touching private inputs."""
import argparse,json,pathlib,time
from .config import load
from .storage import Storage,atomic_json,sha256
from .stages import stage,verify_stage,update_progress

def acquire(c):
    r=pathlib.Path(c['_root']);s=Storage(r);required=[r/'registry/S09_source_date_sequence_versions.json',r/'registry/S08_historical_sequence_aliases.json']
    with stage(c,'P1','.venv/bin/python scripts/run_v2.py --resume --through acquire') as result:
        start=time.monotonic()
        while not all(p.exists() for p in required):
            if time.monotonic()-start>7200:raise RuntimeError('Historical public conversion pending; see source acquisition log')
            atomic_json(r/'state/v2_acquisition_wait.json',dict(status='WAITING_ACTIVE_PUBLIC_METADATA_JOB',missing=[str(p.relative_to(r)) for p in required if not p.exists()],elapsed_seconds=time.monotonic()-start))
            time.sleep(5)
        paths=required+[r/'data/reference_proteomes/Btheta_UP000001414.tsv',r/'data/reference_proteomes/S08_UP000000576.tsv',r/'data/reference_proteomes/S09_UP000232113_uniparc.json']
        paths += [r/'data/staging/archive_members'/sid/'proteinGroups.txt' for sid in ['S01','S09']]
        paths += [r/'data/staging/original_methods'/sid/name for sid in ['S01','S09'] for name in ['parameters.txt','summary.txt']]
        paths += [r/f'data/staging/protocol_retries/S08_http_Protein_groups_{part}.txt' for part in ['insolution','ingel']]
        records=[dict(path=str(p.relative_to(r)),sha256=sha256(p),bytes=p.stat().st_size,status='ACQUIRED_PUBLIC_SOURCE') for p in paths]
        s08=json.loads(required[1].read_text());s09=json.loads(required[0].read_text())
        for item in s08['records']:
            if item['status']=='EXACT_HISTORICAL_SV1_IN_CURRENT_REFERENCE':
                for kind in ['history','fasta']:
                    p=r/item[kind+'_path']
                    if not p.resolve().is_relative_to(r) or sha256(p)!=item[kind+'_sha256']:raise RuntimeError('S08 acquired proof changed')
        for item in s09:
            if item['status']=='VERSION_AT_SEARCH_DATE_VERIFIED' and sha256(item['history_path'])!=item['history_sha256']:raise RuntimeError('S09 proof changed')
        report=dict(status='PASS',public_assets=records,S08_historical_status_counts={v:sum(x['status']==v for x in s08['records']) for v in sorted({x['status'] for x in s08['records']})},S09_history_records=len(s09),raw_MS_downloaded_bytes=0,private_data_accessed=False,whole_instrument_archives_downloaded=False,range_extraction_provenance='registry/range_member_assets.json',manual_optional='MANUAL_DOWNLOADS.md')
        out=r/'registry/v2_public_acquisition.json';atomic_json(out,report);result.update(summary='Original processed identification tables, exact reference sequences and historical conversions acquired and hash checked',outputs=[out],metrics=report)
    return report

def run(c,a):
    r=pathlib.Path(c['_root']);through=getattr(a,'through','freeze');resume=getattr(a,'resume',False)
    if getattr(a,'from_stage','preflight')!='preflight':raise ValueError('Use --resume with --through for the versioned 0.2 workflow')
    order=['preflight','acquire','curate','split','physicochemical','features','train','evaluate','report','fit-release','freeze'];limit=order.index(through)
    def needed(name):return not (resume and verify_stage(r,name))
    from .preflight import preflight
    from .curation.public_v2 import curate_v2
    from .evaluation.policy import register
    from .evaluation.selection import register as register_selection
    from .splits.pipeline import build as split
    from .features.pipeline import build as phys,build_joint
    for index,name in enumerate(order[:limit+1]):
        print('V2 entering',name,flush=True)
        if name=='preflight' and needed('P0'):preflight(c)
        elif name=='acquire' and needed('P1'):acquire(c)
        elif name=='curate':
            if needed('P2'):curate_v2(c)
            if needed('P2_provenance'):Storage(r).run([str(r/'.venv/bin/python'),'scripts/verify_v2_source_chain.py'],stage='P2-source-chain-supervisor',peak=300_000_000,log='reports/v2_source_chain.log',timeout=600)
        elif name=='split' and needed('P3'):
            register(c);register_selection(r);split(c)
        elif name=='physicochemical' and needed('P4'):phys(c,argparse.Namespace(kind='physicochemical'))
        elif name=='features' and needed('P5'):
            inputs=[r/'data/staging/v2_fixed_sequence_pool/sequences.parquet',r/'locks/esm2_150m_native.json',r/'src/omvseq/features/native_esm.py',r/'reports/native_esm_parallel_feasibility.json']
            with stage(c,'P5','.venv/bin/python scripts/run_v2.py --resume --through features',inputs=inputs) as result:
                start=time.monotonic()
                while not (r/'features/embeddings/esm2_150m_native/manifest.json').exists():
                    if time.monotonic()-start>172800:raise RuntimeError('Frozen pooled extraction timeout; resume checked shards with scripts/supervise_full_native.py')
                    time.sleep(5)
                out=build_joint(r);report=json.loads(out.read_text())
                frozen=json.loads((r/'features/embeddings/esm2_150m_native/manifest.json').read_text());profile=json.loads((r/'reports/native_esm_parallel_feasibility.json').read_text())
                atomic_json(r/'reports/esm2_150m_feasibility.json',dict(status='PASS',backend='native_fair_esm_2.0',model='esm2_t30_150M_UR50D',encoder_pin_sha256=sha256(r/'locks/esm2_150m_native.json'),profile=profile,full_extraction_elapsed_seconds=frozen['elapsed_seconds'],sequence_count=frozen['sequences'],pooled_shape=frozen['shape'],per_residue_saved=False,GPU_used=False,full_length_coverage_enforced=True))
                atomic_json(r/'reports/esm2_650m_feasibility.json',dict(status='SKIPPED_WITH_REASON',reason='No working GPU; measured 150M CPU frozen encoder satisfies feasibility. 650M CPU extraction not measured or claimed.',weights_downloaded=False,features_extracted=False))
                result.update(summary=f"Frozen ESM-2 150M global/N/C pooled cache plus physicochemical layout: {report['rows']} sequences, {report['dimensions']} dimensions",outputs=[p for folder in ['features/joint','features/embeddings/esm2_150m_native'] for p in (r/folder).glob('*') if p.is_file() and not p.name.endswith('.partial')]+[r/'reports/esm2_150m_feasibility.json',r/'reports/esm2_650m_feasibility.json'],metrics=report)
        elif name=='train' and needed('P6'):
            from .models.pipeline import train,benchmarks
            from .features.pipeline import feature_manifest
            with stage(c,'P6','.venv/bin/python scripts/run_v2.py --resume --through train',inputs=[feature_manifest(r),r/'preregistration/split_lock.json',r/'preregistration/evaluation_policy.json']) as result:
                Storage(r).run([str(r/'.venv/bin/python'),'scripts/train_v2_parallel.py'],stage='P6-all-train-side-supervisor',peak=8_000_000_000,log='reports/v2_parallel_training.log',timeout=172800)
                result.update(summary='All primary and H50 sensitivity models selected using grouped inner folds; outer results sealed',outputs=[r/f'runs/development/{b}/summary.json' for b in benchmarks(r)])
        elif name=='evaluate' and needed('P7'):
            from .evaluation.pipeline import evaluate
            evaluate(c)
        elif name=='report' and needed('P7_report'):
            from .evaluation.pipeline import report
            report(c)
        elif name=='fit-release':
            from .freeze import fit_release
            fit_release(c)
        elif name=='freeze' and needed('P8'):
            from .freeze import freeze
            freeze(c,argparse.Namespace(out='release/v0.2.0'))
        update_progress(r)
    return dict(status='REQUESTED_STAGES_COMPLETE',through=through,version='0.2.0')
