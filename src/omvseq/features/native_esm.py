"""Local, frozen official ESM-2 weights through the pinned legacy FAIR SDK.
Only three pooled vectors persist. Residue tensors and attention outputs never do.
"""
import gc,json,pathlib
import numpy as np
from ..storage import sha256,within
from .pooling import windows

class NativeESM:
    def __init__(self,root,pin,*,threads=8):
        import torch,esm,esm.pretrained
        self.root=pathlib.Path(root).resolve();self.pin=pin;self.torch=torch
        if str(torch.__version__)!=pin['software']['torch'] or esm.__version__!=pin['software']['fair_esm']:raise RuntimeError('Frozen native encoder runtime version mismatch')
        local=within(self.root,pin['local_path'])
        for name,h in pin['files'].items():
            p=within(local,name)
            if not p.is_file() or sha256(p)!=h:raise RuntimeError('Frozen official encoder integrity failure: '+name)
        torch.set_num_threads(int(threads))
        try:torch.set_num_interop_threads(1)
        except RuntimeError:pass
        torch.set_float32_matmul_precision('highest');torch.use_deterministic_algorithms(True);torch.manual_seed(0)
        # Files are the explicitly trusted, hash-bound official Meta checkpoints.
        data=torch.load(local/pin['checkpoint_file'],map_location='cpu',weights_only=False);reg=torch.load(local/pin['regression_file'],map_location='cpu',weights_only=False)
        self.model,self.alphabet=esm.pretrained.load_model_and_alphabet_core(pin['model_name'],data,regression_data=reg);self.model.eval();self.model.requires_grad_(False);self.model.to('cpu');self.converter=self.alphabet.get_batch_converter();self.layer=int(pin['layer']);self.dim=int(pin['representation_dimension'])
        if self.model.num_layers!=self.layer or self.model.embed_dim!=self.dim:raise RuntimeError('Frozen encoder architecture mismatch')
        if self.alphabet.tok_to_idx!=pin['alphabet']:raise RuntimeError('Frozen tokenizer/alphabet mismatch')
        del data,reg;gc.collect()

    def encode(self,sequences,*,batch_size=4,token_budget=4096,window_size=1000,overlap=128,terminal=128):
        if batch_size<1 or token_budget<window_size+2:raise ValueError('Invalid encoder batch/token policy')
        sequences=list(sequences);n=len(sequences);acc=np.zeros((n,3,self.dim),dtype=np.float32);coverage=[];actual=[];views=[]
        for i,raw in enumerate(sequences):
            if not raw:raise ValueError('Empty protein sequence')
            # Native ESM supports U/O/B/Z explicitly; only unsupported J maps to X.
            seq=raw.replace('J','X')
            if any(c not in 'ACDEFGHIKLMNPQRSTVWYUBZOX' for c in seq):raise ValueError('Encoder requires normalized valid protein sequence')
            count=np.zeros(len(seq),dtype=np.int32)
            for start,end in windows(len(seq),window_size,overlap):count[start:end]+=1;views.append((i,start,end,seq[start:end]))
            coverage.append(count);actual.append(np.zeros(len(seq),dtype=np.int32))
        # Data-independent length bucketing; output positions retain input identity.
        views.sort(key=lambda x:(len(x[3]),x[0],x[1]));cursor=0
        with self.torch.inference_mode():
          while cursor<len(views):
            end=cursor
            while end<len(views) and end-cursor<batch_size and (end-cursor+1)*(len(views[end][3])+2)<=token_budget:end+=1
            if end==cursor:raise RuntimeError('A single complete window exceeds the registered token budget')
            batch=views[cursor:end];_,strings,tokens=self.converter([(str(k),x[3]) for k,x in enumerate(batch)])
            output=self.model(tokens,repr_layers=[self.layer],return_contacts=False)['representations'][self.layer]
            prefix=int(self.alphabet.prepend_bos);suffix=int(self.alphabet.append_eos)
            for row,(i,start,stop,fragment) in enumerate(batch):
                length=len(fragment);valid_tokens=int(tokens[row].ne(self.alphabet.padding_idx).sum())
                if valid_tokens!=length+prefix+suffix:raise RuntimeError('Tokenizer changed residue count or padding contract')
                if prefix and int(tokens[row,0])!=self.alphabet.cls_idx:raise RuntimeError('Unexpected BOS token')
                if suffix and int(tokens[row,prefix+length])!=self.alphabet.eos_idx:raise RuntimeError('Unexpected EOS token')
                values=output[row,prefix:prefix+length].float().cpu().numpy()
                if values.shape!=(length,self.dim) or not np.isfinite(values).all():raise RuntimeError('Invalid residue representation')
                w=(1.0/coverage[i][start:stop]).astype(np.float32);positions=np.arange(start,stop);acc[i,0]+=(values*w[:,None]).sum(axis=0,dtype=np.float32)
                for part,mask in [(1,positions<min(terminal,len(sequences[i]))),(2,positions>=max(0,len(sequences[i])-terminal))]:acc[i,part]+=(values[mask]*w[mask,None]).sum(axis=0,dtype=np.float32)
                actual[i][start:stop]+=1
            del output,tokens;cursor=end
        for i,seq in enumerate(sequences):
            if not np.array_equal(actual[i],coverage[i]) or np.any(coverage[i]==0):raise RuntimeError('Incomplete long-protein coverage')
            acc[i]/=np.asarray([len(seq),min(terminal,len(seq)),min(terminal,len(seq))],dtype=np.float32)[:,None]
        return acc
