from __future__ import annotations
import datetime,json,pathlib,shutil,urllib.parse,xml.etree.ElementTree as ET
import pandas as pd
from ..storage import Storage,download,extract,atomic_json,sha256,within,is_raw_ms
from ..stages import stage,verify_stage
from ..tables import write
SEEDS=[
('D01','10.1093/nar/gkaa1095',2021,'https://db.psort.org/',None,'discovery'),
('D02','10.3390/microorganisms11081977',2023,'https://doi.org/10.3390/microorganisms11081977',None,'discovery'),
('S01','10.1128/mSphere.00559-18',2018,'https://doi.org/10.1128/mSphere.00559-18','PXD011378','primary'),
('S02','10.1021/acs.jproteome.5b00262',2015,'https://doi.org/10.1021/acs.jproteome.5b00262','PXD002605','primary'),
('S03','10.1021/acs.jproteome.8b00153',2018,'https://doi.org/10.1021/acs.jproteome.8b00153','PXD009730','primary'),
('S04','10.3389/fmicb.2024.1361270',2024,'https://doi.org/10.3389/fmicb.2024.1361270','PXD041301','primary'),
('S05','10.1080/20013078.2019.1632099',2019,'https://doi.org/10.1080/20013078.2019.1632099','PXD011345','primary'),
('S06','10.1128/aem.01686-22',2023,'https://github.com/hamcmillan/2022_AEM_OMVproteomes',None,'primary'),
('S07','10.1002/jev2.12406',2024,'https://doi.org/10.1002/jev2.12406',None,'primary'),('S08','10.1111/1758-2229.70101',2025,'https://doi.org/10.1111/1758-2229.70101','PXD025405','primary'),('S09','10.3390/microorganisms10091735',2022,'https://doi.org/10.3390/microorganisms10091735','PXD034641','primary'),('S10','10.3390/microorganisms9091918',2021,'https://doi.org/10.3390/microorganisms9091918',None,'primary'),('S11','10.1186/s12866-019-1387-9',2019,'https://doi.org/10.1186/s12866-019-1387-9',None,'primary')]

def inventory(root):
    root=pathlib.Path(root); records=[]
    for name in ['source_probe_assets.json','collected_public_assets.json','individual_supp_assets.json','expanded_source_assets.json','mdpi_supp_assets.json','retry_public_assets.json','archived_reference_assets.json']:
        p=root/'registry'/name
        if not p.exists(): continue
        for r in json.loads(p.read_text()):
            sid=r['name'].split('_')[0]
            if not sid.startswith(('S','D')): continue
            local=r.get('path'); exists=bool(local and pathlib.Path(local).is_file())
            record=dict(asset_id=r['name'],study_id=sid,source_url=r.get('source_url',r.get('url')),resolved_url=r.get('resolved_url'),local_path=str(pathlib.Path(local).relative_to(root)) if exists else None,size_bytes=r.get('bytes',0),sha256=r.get('sha256'),retrieved_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),asset_role='supplement' if r['name'].endswith('_supp') else 'processed_table' if r['name'].endswith('_blob') or r['name'] in ['S06_metadata','S06_Pf','S06_Pst'] else 'metadata',parser_version='omvseq-source-inventory-1',status='DOWNLOAD_VERIFIED' if exists and r.get('status')=='DOWNLOAD_VERIFIED' and sha256(local)==r.get('sha256') else 'UNAVAILABLE',reason=r.get('reason',r.get('error')),approved_for_download=False,byte_limit=60_000_000)
            records.append(record)
            if r.get('decoded_path'):
                f=pathlib.Path(r['decoded_path']).resolve(); records.append(dict(record,asset_id=r['name'].replace('_blob',''),local_path=str(f.relative_to(root)),sha256=sha256(f),size_bytes=f.stat().st_size,asset_role='processed_table',status='DOWNLOAD_VERIFIED'))
    return records

def discover(c,a=None):
    root=pathlib.Path(c['_root']); s=Storage(root)
    if not verify_stage(root,'P0'): raise RuntimeError('Verified P0 gate required before data acquisition')
    with stage(c,'P1','omvseq discover --config configs/project.yaml',inputs=[root/'configs/project.yaml']) as r:
        studies=[]
        for sid,doi,year,url,pxd,role in SEEDS:
            p=root/'data/source_tables'/f'{sid}_xml.xml'
            license='UNRESOLVED'; status='SOURCE_CONFIRMED'
            if p.exists():
                xml=ET.parse(p).getroot(); lic=xml.find('.//permissions/license'); license=' '.join(lic.itertext()).strip() if lic is not None else 'NOT_STATED_IN_XML'
            studies.append(dict(study_id=sid,study_group=pxd or sid,doi=doi,publication_year=year,publication_status='peer_reviewed',source_url=url,repository_accession=pxd,license=license,audit_status=status,source_role=role))
        rows=inventory(root)
        for sid,pxd in [(x[0],x[4]) for x in SEEDS if x[4]]:
            p=root/'data/source_tables'/f'{sid}_pride.json'
            if sid=='S03': p=root/'data/source_tables/pride_test1.json'
            if not p.exists(): continue
            for f in json.loads(p.read_text()):
                name=f['fileName']; raw=is_raw_ms(name,category=f.get('fileCategory',{}).get('value'))
                urls=[x['value'] for x in f.get('publicFileLocations',[]) if x['value'].startswith(('ftp://','https://'))]
                if not urls: continue
                url=urls[0].replace('ftp://ftp.pride.ebi.ac.uk/','https://ftp.pride.ebi.ac.uk/')
                approved=(sid=='S03' and name=='txt_OMV.zip') or (sid=='S01' and name=='MQ_outputs.zip') or (sid=='S02' and name=='proteinGroups.txt') or (sid=='S04' and name.lower().endswith(('.fasta','raw_sample_map.txt','mqpar.xml')))
                rows.append(dict(asset_id=sid+'_pride_'+name,study_id=sid,source_url=url,resolved_url=None,local_path=f'data/source_tables/{sid}/{name}',size_bytes=int(f['fileSizeBytes']),sha256=None,retrieved_at=None,asset_role='raw_ms' if raw else 'reference' if name.lower().endswith(('.fasta','.faa')) else 'processed_table',parser_version='pride-v3-1',status='ASSET_LISTED',reason='raw MS forbidden' if raw else 'not selected; evaluate processed table relevance',approved_for_download=approved,byte_limit=300_000_000))
        searches=[]
        for i,q in enumerate(['("outer membrane vesicle" OR "bacterial extracellular vesicle") AND (proteome OR proteomics OR "protein identification")','"outer membrane vesicle" AND Xanthomonas AND proteomics']):
            url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({'query':q,'format':'json','pageSize':50})
            try:
                d=download(s,url,f'registry/expanded_search_{i}.json',limit=5_000_000,role='search_metadata'); j=json.loads(pathlib.Path(d['path']).read_text()); searches.append(dict(query=q,date=datetime.datetime.now(datetime.timezone.utc).isoformat(),url=url,hit_count=j['hitCount'],screening='Candidates recorded; original processed tables and strain/reference verification required before inclusion',status='SEARCH_VERIFIED'))
            except Exception as e: searches.append(dict(query=q,url=url,status='UNAVAILABLE',reason=str(e)))
        try: download(s,'https://db.psort.org/','registry/psortdb_index.html',limit=2_000_000,role='discovery_metadata')
        except Exception as e: searches.append(dict(query='PSORTdb experimental OMV records',status='UNAVAILABLE',reason=str(e)))
        out=[write(pd.DataFrame(studies),root/'registry/studies.parquet'),write(pd.DataFrame(rows).drop_duplicates('asset_id',keep='last'),root/'registry/assets.parquet')]
        atomic_json(root/'registry/search_log.json',searches); out.append(root/'registry/search_log.json')
        conflicts=[dict(conflict_id='S01-taxonomy',entity_id='S01',field='species',value_a='Bacteroides fragilis',source_a='PXD011378 metadata',value_b='Bacteroides thetaiotaomicron ATCC 29148/VPI-5482',source_b='paper and search reference',resolution_status='UNRESOLVED',resolution_evidence='Must verify methods and reference IDs before inclusion')]
        out.append(write(pd.DataFrame(conflicts),root/'registry/conflicts.parquet'))
        r.update(summary=f'Inventoried {len(studies)} seeds, {len(rows)} assets; raw-MS assets excluded; source-specific failures retained',outputs=out,metrics={'studies':len(studies),'assets':len(rows),'raw_ms_bytes_downloaded':0,'searches':searches})
    return {'studies':len(studies),'assets':len(rows)}

def acquire(c,a=None):
    root=pathlib.Path(c['_root']); s=Storage(root); path=root/getattr(a,'manifest','registry/assets.parquet'); df=pd.read_parquet(path); results=[]
    snapshot=root/'state/input_snapshots'/('assets_'+sha256(path)+'.parquet'); snapshot.parent.mkdir(parents=True,exist_ok=True)
    if not snapshot.exists(): shutil.copyfile(path,snapshot)
    with stage(c,'P1','omvseq acquire --config configs/project.yaml',inputs=[snapshot]) as r:
        for ix,row in df.iterrows():
            if is_raw_ms(row['source_url'],role=row['asset_role']): continue
            if row['status']=='DOWNLOAD_VERIFIED':
                if not (root/row['local_path']).is_file() or sha256(root/row['local_path'])!=row['sha256']: raise RuntimeError('Asset cache checksum mismatch')
                if row['local_path'].endswith('.zip'): extract(s,row['local_path'],pathlib.Path(row['local_path']).with_suffix(''),limit=3_000_000_000)
                continue
            if not row['approved_for_download'] or row['asset_role']=='raw_ms': continue
            try:
                d=download(s,row['source_url'],row['local_path'],limit=int(row['byte_limit']),role=row['asset_role'])
                for k,v in {'sha256':d['sha256'],'size_bytes':d['bytes'],'status':'DOWNLOAD_VERIFIED','resolved_url':d['resolved_url'],'reason':None,'retrieved_at':datetime.datetime.now(datetime.timezone.utc).isoformat()}.items(): df.at[ix,k]=v
                if row['local_path'].endswith('.zip'): extract(s,row['local_path'],pathlib.Path(row['local_path']).with_suffix(''),limit=3_000_000_000)
                results.append(dict(asset_id=row['asset_id'],status='DOWNLOAD_VERIFIED',bytes=d['bytes']))
            except Exception as e:
                df.at[ix,'status']='UNAVAILABLE'; df.at[ix,'reason']=str(e); results.append(dict(asset_id=row['asset_id'],status='UNAVAILABLE',reason=str(e)))
        out=write(df,path); atomic_json(root/'reports/acquisition.json',results)
        out_snapshot=root/'registry/snapshots'/('assets_'+sha256(out)+'.parquet'); out_snapshot.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(out,out_snapshot)
        r.update(summary=f"Acquisition audited; {int((df.status=='DOWNLOAD_VERIFIED').sum())} verified assets; raw MS 0 bytes",outputs=[out_snapshot,root/'registry/studies.parquet',root/'registry/search_log.json',root/'reports/acquisition.json'],metrics={'results':results,'raw_ms_bytes_downloaded':0})
    return results
