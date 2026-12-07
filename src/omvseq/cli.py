"""Public CLI: every successful action must produce verified artifacts."""
import argparse,importlib,json,pathlib,sys
from .config import load
from .storage import Storage

def parser():
    p=argparse.ArgumentParser(prog='omvseq',description='Sequence-only OMV association ranking; U is unlabeled, not negative.')
    p.add_argument('--version',action='version',version='omvseq 0.2.0')
    sub=p.add_subparsers(dest='command',required=True)
    for name in ['preflight','discover','acquire','curate','audit','split','register-evaluation','features','train','evaluate','report','fit-release','freeze','package','run','predict','external-evaluate']:
        q=sub.add_parser(name); q.add_argument('--config',default='configs/project.yaml'); q.add_argument('--dry-run',action='store_true'); q.add_argument('--force',action='store_true')
        if name=='acquire': q.add_argument('--manifest',default='registry/assets.parquet')
        if name=='features': q.add_argument('--kind',choices=['physicochemical','embedding'],default='physicochemical'); q.add_argument('--encoder',default='esm2_150m')
        if name=='train': q.add_argument('--benchmark',choices=['H','S','G','H50'],required=True)
        if name=='evaluate': q.add_argument('--scope',default='public_outer',choices=['public_outer'])
        if name=='freeze': q.add_argument('--out',default='release/v0.2.0')
        if name in ['package','predict','external-evaluate']:
            q.add_argument('--bundle',required=True); q.add_argument('--offline',action='store_true'); q.add_argument('--include-encoder',action='store_true')
        if name in ['predict','external-evaluate']:
            q.add_argument('--out',required=True); q.add_argument('--batch-size',type=int,default=8); q.add_argument('--threads',type=int,default=8)
        if name=='predict': q.add_argument('--fasta',required=True)
        if name=='external-evaluate':
            q.add_argument('--proteome'); q.add_argument('--positives'); q.add_argument('--positive-fasta')
        if name=='run':
            q.add_argument('--through',default='freeze'); q.add_argument('--from',dest='from_stage',default='preflight'); q.add_argument('--resume',action='store_true')
    q=sub.add_parser('storage'); ss=q.add_subparsers(dest='action',required=True)
    for name in ['status','gc','recover']:
        x=ss.add_parser(name); x.add_argument('--config',default='configs/project.yaml'); x.add_argument('--dry-run',action='store_true')
    return p

HANDLERS={'preflight':('preflight','preflight'),'discover':('sources.pipeline','discover'),'acquire':('sources.pipeline','acquire'),'curate':('curation.pipeline','curate'),'audit':('curation.pipeline','audit'),'split':('splits.pipeline','build'),'register-evaluation':('evaluation.policy','register'),'features':('features.pipeline','build'),'train':('models.pipeline','train'),'evaluate':('evaluation.pipeline','evaluate'),'report':('evaluation.pipeline','report'),'fit-release':('freeze','fit_release'),'freeze':('freeze','freeze'),'package':('freeze','package'),'predict':('inference.pipeline','predict'),'external-evaluate':('inference.pipeline','external_evaluate')}
def dispatch(a):
    c={'_root':str(pathlib.Path(a.bundle).resolve().parent.parent)} if a.command in ['predict','external-evaluate','package'] else load(a.config)
    if a.command=='storage':
        s=Storage(c['_root']); return s.status() if a.action=='status' else s.recover() if a.action=='recover' else s.gc(a.dry_run)
    if getattr(a,'dry_run',False): return {'dry_run':True,'command':a.command,'root':c['_root'],'storage':Storage(c['_root']).status(),'raw_ms_download_enabled':False}
    if a.command=='run':
        from .workflow_v2 import run
        return run(c,a)
    mod,fn=HANDLERS[a.command]; fun=getattr(importlib.import_module('omvseq.'+mod),fn)
    if a.dry_run: return {'dry_run':True,'command':a.command,'root':c['_root'],'storage':Storage(c['_root']).status(),'raw_ms_download_enabled':False}
    if a.command=='preflight': return fun(c)
    return fun(c,a)
def main(argv=None):
    a=parser().parse_args(argv)
    try:
        result=dispatch(a)
        if result is not None: print(json.dumps(result,ensure_ascii=False,indent=2,default=str,allow_nan=False))
        return 0
    except (Exception,KeyboardInterrupt) as e:
        print(f'ERROR: {type(e).__name__}: {e}',file=sys.stderr)
        if isinstance(e,KeyboardInterrupt): return 130
        import traceback; traceback.print_exc(); return 1
if __name__=='__main__': raise SystemExit(main())
