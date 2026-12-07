import hashlib,re
AA='ACDEFGHIKLMNPQRSTVWY'
AMBIGUOUS='UOBZJX'
def normalize(raw):
    seq=''.join(str(raw).split()).upper(); flags=[]
    if seq.endswith('*'): seq=seq.rstrip('*'); flags.append('TERMINAL_STOP_REMOVED')
    if not seq: flags.append('EMPTY_SEQUENCE')
    if '*' in seq: flags.append('INTERNAL_STOP')
    if set(seq)-set(AA+AMBIGUOUS+'*'): flags.append('INVALID_RESIDUE')
    fraction=sum(x not in AA for x in seq)/len(seq) if seq else 1.0
    if fraction: flags.append('AMBIGUOUS_RESIDUES')
    return dict(sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),normalized_sequence=seq,length=len(seq),ambiguous_fraction=fraction,quality_flags=';'.join(flags),valid=bool(seq) and not any(x in flags for x in ['INTERNAL_STOP','INVALID_RESIDUE']))

def map_group(ids,aliases):
    ids=[x.strip() for x in ids if x and x.strip()]
    sets=[set(aliases.get(x,())) for x in ids]
    if not sets or any(not x for x in sets): return 'UNMAPPED',set().union(*sets) if sets else set()
    values=set().union(*sets)
    return ('UNIQUE_SEQUENCE' if len(values)==1 else 'AMBIGUOUS_GROUP'),values
