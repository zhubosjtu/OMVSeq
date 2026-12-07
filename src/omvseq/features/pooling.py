import hashlib,json
import numpy as np

def windows(length,size=1000,overlap=128):
    if size<=overlap or overlap<0 or length<1: raise ValueError('Invalid window policy')
    result=[]; start=0
    while start<length:
        end=min(start+size,length); result.append((start,end))
        if end==length: break
        start=end-overlap
    return result

def pool(length,window_vectors,terminal=128):
    """Iterator of (start,end,[end-start,dim]); no special tokens or padding."""
    sums=None; coverage=np.zeros(length,dtype=np.int32); actual=np.zeros(length,dtype=np.int32)
    # Only window coordinates are retained; caller supplies a reusable iterable/list for tests.
    for start,end in windows(length): coverage[start:end]+=1
    for start,end,values in window_vectors:
        a=np.asarray(values,dtype=np.float32)
        actual[start:end]+=1
        if a.shape[0]!=end-start: raise ValueError('Special tokens/padding or missing residues present')
        if sums is None: sums=np.zeros((3,a.shape[1]),dtype=np.float32)
        weights=1.0/coverage[start:end]; pos=np.arange(start,end)
        sums[0]+=(a*weights[:,None]).sum(0)
        for k,mask in [(1,pos<min(terminal,length)),(2,pos>=max(0,length-terminal))]: sums[k]+=(a[mask]*weights[mask,None]).sum(0)
    if sums is None or np.any(coverage==0) or not np.array_equal(actual,coverage): raise ValueError('Incomplete length coverage')
    return sums/np.array([length,min(terminal,length),min(terminal,length)],dtype=np.float32)[:,None]

def cache_key(sequence_sha256,encoder,revision,tokenizer_revision,feature_spec_sha256,software_lock_sha256,window_policy=None,pooling_policy=None,output_dtype='float16'):
    record=dict(sequence_sha256=sequence_sha256,encoder_repository=encoder,encoder_revision=revision,tokenizer_revision=tokenizer_revision,feature_spec_sha256=feature_spec_sha256,software_lock_sha256=software_lock_sha256,window_policy=window_policy or {'size':1000,'overlap':128},pooling_policy=pooling_policy or {'global':'residue_mean','terminal_aa':128},output_dtype=output_dtype)
    return hashlib.sha256(json.dumps(record,sort_keys=True).encode()).hexdigest()
