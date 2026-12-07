from collections import Counter
import math,numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from ..curation.sequence import AA,normalize
KD=dict(zip('ACDEFGHIKLMNPQRSTVWY',[1.8,2.5,-3.5,-3.5,2.8,-0.4,-3.2,4.5,-3.9,3.8,1.9,-3.5,-1.6,-3.5,-4.5,-0.8,-0.7,4.2,-0.9,-1.3]))
FEATURE_VERSION='physchem-1.0.0'

def regional(seq,prefix):
    n=len(seq); cnt=Counter(seq); out={prefix+'_aac_'+a:cnt[a]/n if n else np.nan for a in AA}
    out[prefix+'_charge_proxy']=(cnt['K']+cnt['R']+0.1*cnt['H']-cnt['D']-cnt['E'])/n if n else np.nan
    hydro=[KD[x] for x in seq if x in KD]
    out[prefix+'_hydropathy']=float(np.mean(hydro)) if hydro else np.nan
    return out

def compute(seq):
    obj=normalize(seq); seq=obj['normalized_sequence']; n=len(seq)
    if not obj['valid']: raise ValueError(obj['quality_flags'])
    out={'length':float(n),'log_length':math.log1p(n),'ambiguous_fraction':obj['ambiguous_fraction']}
    out.update(regional(seq,'global')); out.update(regional(seq[:128],'N128')); out.update(regional(seq[-128:],'C128'))
    di=Counter(seq[i:i+2] for i in range(n-1))
    out.update({'di_'+a+b:di[a+b]/(n-1) if n>1 else np.nan for a in AA for b in AA})
    frequencies=np.array([seq.count(a)/n for a in AA]); positive=frequencies[frequencies>0]
    out['composition_entropy']=float(-(positive*np.log2(positive)).sum()); out['aromatic_fraction']=sum(seq.count(a) for a in 'FWY')/n
    props={'molecular_weight':None,'pI':None,'charge_pH7':None,'gravy':None,'instability_index':None}
    if all(a in AA for a in seq):
        try:
            p=ProteinAnalysis(seq); props=dict(molecular_weight=p.molecular_weight(),pI=p.isoelectric_point(),charge_pH7=p.charge_at_pH(7.0),gravy=p.gravy(),instability_index=p.instability_index())
        except (ValueError,ZeroDivisionError): pass
    out.update({k:float(v) if v is not None else np.nan for k,v in props.items()})
    hydro=np.array([KD.get(x,np.nan) for x in seq]); charge=np.array([1.0 if x in 'KR' else -1.0 if x in 'DE' else 0.1 if x=='H' else 0.0 for x in seq])
    for name,x in [('hydropathy',hydro),('charge',charge)]:
        means=np.array([np.nanmean(x[i:min(n,i+19)]) for i in range(max(1,n-18))])
        out['window19_'+name+'_min']=float(np.nanmin(means)); out['window19_'+name+'_max']=float(np.nanmax(means)); out['window19_'+name+'_std']=float(np.nanstd(means))
    # Position/sequence-derived proxies, never database OMV/localization tags.
    out['proxy_N30_hydropathy']=regional(seq[:30],'p')['p_hydropathy']; out['proxy_N30_charge']=regional(seq[:30],'p')['p_charge_proxy']
    out['proxy_tm19_max_hydropathy']=out['window19_hydropathy_max']; out['proxy_C_terminal_FWY']=float(seq[-1] in 'FWY')
    return out

def matrix(sequences):
    rows=[compute(x) for x in sequences]; names=list(rows[0]) if rows else list(compute('ACDEFGHIKLMNPQRSTVWY'))
    return np.array([[r[k] for k in names] for r in rows],dtype=np.float32),names
