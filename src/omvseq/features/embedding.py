"""Frozen ESM2 adapter; model downloads are separately pinned and bounded."""
import json,pathlib,time
from ..storage import Storage,atomic_json,sha256
from ..stages import stage

def encode_sequences(sequences,model,tokenizer,device='cpu',window_size=1000,overlap=128,terminal=128):
    import numpy as np,torch
    from .pooling import windows
    output=[]; model.eval()
    for seq in sequences:
        seq=''.join('X' if x in 'UOBZJ' else x for x in seq); n=len(seq); coords=windows(n,window_size,overlap); coverage=np.zeros(n,dtype=np.int32)
        for a,b in coords: coverage[a:b]+=1
        acc=None; contributed=np.zeros(n,dtype=np.int32)
        with torch.inference_mode():
            for a,b in coords:
                toks=tokenizer(seq[a:b],return_tensors='pt',return_special_tokens_mask=True,truncation=False)
                special=toks.pop('special_tokens_mask')[0].bool(); valid=(~special)&toks['attention_mask'][0].bool()
                if int(valid.sum())!=b-a: raise ValueError('Tokenizer does not provide one nonspecial token per residue')
                toks={k:v.to(device) for k,v in toks.items()}; values=model(**toks).last_hidden_state[0][valid.to(device)].float().cpu().numpy()
                if acc is None: acc=np.zeros((3,values.shape[1]),dtype=np.float32)
                w=1/coverage[a:b]; pos=np.arange(a,b); acc[0]+=(values*w[:,None]).sum(0)
                for i,mask in [(1,pos<min(n,terminal)),(2,pos>=max(0,n-terminal))]: acc[i]+=(values[mask]*w[mask,None]).sum(0)
                contributed[a:b]+=1
                del values,toks
        if not np.array_equal(contributed,coverage): raise ValueError('Long sequence incomplete')
        output.append(acc/np.array([n,min(n,terminal),min(n,terminal)],dtype=np.float32)[:,None])
    return output

def build_embeddings(c,a):
    root=pathlib.Path(c['_root']); enc=c['encoders'][a.encoder]
    with stage(c,'P5',f'omvseq features --config configs/project.yaml --kind embedding --encoder {a.encoder}',inputs=[root/'data/curated/snapshot.json',root/'reports/data_audit.json']) as r:
        audit=json.loads((root/'reports/data_audit.json').read_text())
        lock=root/'locks'/f'{a.encoder}.json'; report={'encoder':a.encoder,'gpu_available':False,'primary_evidence_start_gate':audit['initial_scientific_gate_passed']}
        if not audit['initial_scientific_gate_passed']:
            report.update(status='SKIPPED_WITH_REASON',reason='Current public evidence has not reached the registered A-tier multi-study/genus gate. CPU software/baseline development continues; no expensive PLM extraction on an ineligible development snapshot.',network_preflight='Hugging Face server request timed out; see reports/network_preflight.json',recovery_command=f'omvseq curate && omvseq audit && omvseq features --kind embedding --encoder {a.encoder}')
            atomic_json(root/f'reports/{a.encoder}_feasibility.json',report); r.update(status='SKIPPED_WITH_REASON',summary=report['reason'],outputs=[root/f'reports/{a.encoder}_feasibility.json'],metrics=report); return report
        if not lock.exists(): raise RuntimeError('Resolve immutable encoder revision, weight/tokenizer hashes and license in locks before extraction; no implicit network downloads')
        # Real extraction is enabled only for locally validated immutable snapshots.
        import numpy as np,pandas as pd,torch
        from transformers import AutoModel,AutoTokenizer
        pin=json.loads(lock.read_text()); local=root/pin['local_path']
        for p,h in pin['files'].items():
            if sha256(local/p)!=h: raise RuntimeError('Encoder weight/tokenizer checksum mismatch')
        tokenizer=AutoTokenizer.from_pretrained(local,local_files_only=True); model=AutoModel.from_pretrained(local,local_files_only=True); torch.set_num_threads(c['compute']['cpu_threads']); device='cuda' if torch.cuda.is_available() else 'cpu'; model.to(device)
        seq=pd.read_parquet(root/'data/curated/sequences.parquet').sort_values('sequence_sha256'); folder=root/'features/embeddings'/a.encoder; folder.mkdir(parents=True,exist_ok=True)
        sample=seq.iloc[np.linspace(0,len(seq)-1,min(200,len(seq))).astype(int)]; t=time.monotonic(); vectors=encode_sequences(sample.normalized_sequence.tolist(),model,tokenizer,device); elapsed=time.monotonic()-t
        report.update(preflight_sequences=len(sample),preflight_seconds=elapsed,estimated_total_seconds=elapsed*len(seq)/len(sample),device=device)
        if report['estimated_total_seconds']>172800: raise RuntimeError('Measured embedding runtime >48h; record feasibility and use registered CPU route')
        shards=[]; s=Storage(root)
        with s.reserve('P5-embedding',2_000_000_000,[folder]):
            for offset in range(0,len(seq),1000):
                chunk=seq.iloc[offset:offset+1000]; values=encode_sequences(chunk.normalized_sequence.tolist(),model,tokenizer,device); path=folder/f'shard_{offset:08d}.npy'; part=path.with_suffix('.npy.partial')
                with part.open('wb') as f: np.save(f,np.asarray(values,dtype=np.float16),allow_pickle=False)
                part.replace(path); index=path.with_suffix('.tsv'); chunk[['sequence_sha256']].to_csv(index,sep='\t',index=False); shards.append({'path':path.name,'sha256':sha256(path),'index':index.name,'index_sha256':sha256(index),'shape':[len(chunk),3,len(values[0][0])],'dtype':'float16'})
        report.update(status='SUCCEEDED',shards=shards,encoder_pin=pin,software_lock_sha256=sha256(root/'uv.lock'),window_policy=c['features']); atomic_json(folder/'manifest.json',report)
        r.update(summary=f'Frozen {a.encoder} pooled extraction completed',outputs=[folder/'manifest.json']+[folder/x[k] for x in shards for k in ['path','index']],metrics=report)
    return report
