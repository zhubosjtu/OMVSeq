"""Verify immutable source and extraction evidence before consuming public tables."""
import hashlib,json,pathlib,zipfile
import pandas as pd
from ..storage import sha256,atomic_json

def verify_public_inputs(root):
    root=pathlib.Path(root).resolve(); checked=[]; assets=pd.read_parquet(root/'registry/assets.parquet')
    row=assets.loc[assets.asset_id.eq('S06_Pst') & assets.status.eq('DOWNLOAD_VERIFIED')]
    if len(row)!=1: raise RuntimeError('One verified S06 Pst source asset required')
    r=row.iloc[0]; expected=root/'data/source_tables/S06_Pst.xlsx'
    if (root/r.local_path).resolve()!=expected or sha256(expected)!=r.sha256: raise RuntimeError('S06 source asset path/hash mismatch')
    checked.append({'asset':'S06_Pst','sha256':r.sha256,'check':'registered decoded Git blob and XLSX hash'})
    references=json.loads((root/'registry/reference_assets.json').read_text()); r=next(x for x in references if x['name']=='Pst_UP000002515'); expected=root/'data/reference_proteomes/Pst_UP000002515.tsv'
    if pathlib.Path(r['path']).resolve()!=expected or sha256(expected)!=r['sha256']: raise RuntimeError('Pst reference source mismatch')
    checked.append({'asset':'Pst_reference','sha256':r['sha256'],'check':'UniProt snapshot source hash'})
    supplements={r['name']:r for r in json.loads((root/'registry/mdpi_supp_assets.json').read_text())}
    for sid,name in [('S09','Supplement_table_S2.xlsx'),('S10','Table S1.xlsx')]:
        r=supplements[sid+'_supp']; archive=pathlib.Path(r['path']).resolve()
        if not archive.is_relative_to(root/'data/source_tables'/sid) or r['status']!='DOWNLOAD_VERIFIED' or sha256(archive)!=r['sha256']: raise RuntimeError('Supplement archive provenance mismatch')
        extracted=root/f'data/source_tables/{sid}/supplement'/name
        with zipfile.ZipFile(archive) as z:
            members=[m for m in z.infolist() if pathlib.PurePosixPath(m.filename).name==name]
            if len(members)!=1 or members[0].file_size>50_000_000: raise RuntimeError('Ambiguous or oversized supplement table member')
            h=hashlib.sha256()
            with z.open(members[0]) as f:
                for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
        if sha256(extracted)!=h.hexdigest(): raise RuntimeError('Extracted table differs from original archive member')
        checked.append({'asset':sid+'_supp','archive_sha256':r['sha256'],'member':members[0].filename,'member_sha256':h.hexdigest(),'check':'complete original ZIP member read/CRC and SHA256 correspondence'})
    for r in json.loads((root/'registry/archived_reference_assets.json').read_text()):
        if r['status']!='DOWNLOAD_VERIFIED': continue
        sid=r['name'].split('_')[0]; upid=r['name'].split('_')[1]; expected=root/f'data/reference_proteomes/{sid}_{upid}_uniparc.tsv'; raw=root/f'data/reference_proteomes/{sid}_{upid}_uniparc.json'
        if pathlib.Path(r['derived_path']).resolve()!=expected or pathlib.Path(r['path']).resolve()!=raw: raise RuntimeError('Unexpected archived reference path')
        if sha256(expected)!=r['derived_sha256'] or sha256(raw)!=r['sha256']: raise RuntimeError('Archived reference/source derivation hash mismatch')
        checked.append({'asset':r['name'],'source_sha256':r['sha256'],'derived_sha256':r['derived_sha256'],'check':'proteome-scoped UniParc and deterministic accession.version/sequence table'})
    result={'status':'PASS','verified_inputs':checked,'private_paths_consumed':False}; atomic_json(root/'reports/source_provenance_audit.json',result); return result
