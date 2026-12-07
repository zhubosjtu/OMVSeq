"""Source-specific public supplement adapters; no localization annotations as inputs."""
import json,pathlib,re
import numpy as np,pandas as pd
from .sequence import normalize,map_group
from ..storage import sha256

def extend_public(c,tables,sequences,parser_reports,quarantined):
    root=pathlib.Path(c['_root']); assets=root/'registry/archived_reference_assets.json'
    if not assets.exists(): return
    available={r['name'].split('_')[0]:r for r in json.loads(assets.read_text()) if r['status']=='DOWNLOAD_VERIFIED'}
    for sid,upid,genus,species,strain in [('S09','UP000232113','Aeromonas','Aeromonas salmonicida','search: M22710-11; culture: JF2267'),('S10','UP000464068','Pectobacterium','Pectobacterium brasiliense','1692')]:
        if sid not in available: continue
        asset=available[sid]; refpath=pathlib.Path(asset['derived_path']); reference=pd.read_csv(refpath,sep='\t'); aliases={}; refhashes=set(); refid=f'{sid}_{upid}_UniParc_snapshot'
        for _,row in reference.iterrows():
            obj=normalize(row['Sequence']); h=obj['sequence_sha256']; sequences.setdefault(h,obj); refhashes.add(h)
            for versioned in str(row.aliases_versioned).split(';'):
                bits=versioned.rsplit('.',1)
                if len(bits)==2 and bits[1]=='1': aliases.setdefault(bits[0],set()).add(h)
            tables['memberships'].append(dict(sequence_sha256=h,reference_id=refid,protein_id=row.uniparc_id,taxid=29491 if sid=='S09' else 180957,genus=genus,species=species,strain=strain))
        tables['references'].append(dict(reference_id=refid,organism=species,strain=strain,assembly_or_proteome_accession=upid,version='UniParc immutable sequences and historical accession.version aliases',source_url=asset['source_url'],fasta_sha256=sha256(refpath),is_original_search_reference=False))
        positives=set(); reports=[]; included=0
        if sid=='S09':
            path=root/'data/source_tables/S09/supplement/Supplement_table_S2.xlsx'; book=pd.ExcelFile(path)
            sheets=['Quant_Ctrl_OMV','Quant_FeLim_OMV','Quant_Temp_OMV','Quant_AB_OMV']
            if not set(sheets).issubset(book.sheet_names): raise RuntimeError('S09 OMV sheet mapping not found')
        else: path=root/'data/source_tables/S10/supplement/Table S1.xlsx'; sheets=['Sheet1']
        for sh in sheets:
            d=pd.read_excel(path,sheet_name=sh,header=4 if sid=='S09' else 0); sample=f'{sid}_{sh}'; eligible_rows=0; quarantined_rows=0
            tables['samples'].append(dict(sample_id=sample,study_id=sid,sample_label_original=sh,fraction='OMV',organism_paper=species,strain_paper='JF2267' if sid=='S09' else '1692',organism_repository=species,reference_proteome_id=refid,reference_version='archived target proteome; only exact stable accession versions accepted',purification_note='Density-purified OMV preparations; source-specific protocols in article XML',sample_map_evidence=f'{sid} article and explicit OMV worksheet label; localization annotation fields excluded from all model inputs'))
            abundance=[x for x in d.columns if 'LFQ intensity' in str(x) and '_OMV log2' in str(x)]
            if sid=='S09' and len(abundance)!=4: raise RuntimeError('S09 expected exactly four OMV replicate columns')
            for i,row in d.iterrows():
                original=str(row['Protein IDs']) if sid=='S09' else str(row['Protein_ID']); ids=original.split(';') if sid=='S09' else re.findall(r'(?:sp|tr)\|([^|]+)\|',original)
                status,hs=map_group(ids,aliases); h=next(iter(hs)) if len(hs)==1 else None; reason=[]; pg=f'{sid}_{sh}_row{i+(6 if sid=="S09" else 2)}'
                if status!='UNIQUE_SEQUENCE': reason.append(status)
                if h and (not sequences[h]['valid'] or sequences[h]['ambiguous_fraction']>.01): reason.append('SEQUENCE_QUALITY')
                if sid=='S09':
                    if pd.isna(row['Q-value']) or float(row['Q-value'])>.01: reason.append('FDR_THRESHOLD')
                    if float(row['Peptides'])<2 or float(row['Unique peptides'])<1 or float(row['MS/MS count'])<1: reason.append('INSUFFICIENT_IDENTIFICATION_SUPPORT')
                    if not pd.to_numeric(row[abundance],errors='coerce').notna().any(): reason.append('NO_REPORTED_OMV_QUANTIFICATION')
                    limitation='B: global MS/MS counts are available; sample-specific direct-versus-MBR identification is unresolved. S2 log2 LFQ before S3 t-test imputation only; no localization fields used.'
                else:
                    sv=re.search(r'\bSV=(\d+)\b',str(row['Description']))
                    if not sv or sv.group(1)!='1': reason.append('SEQUENCE_VERSION_NOT_VERIFIED')
                    limitation='B: limited published OMV summary; original wider species search reference and full group/spectrum output not supplied. Included only exact sequence matches within the cited target proteome.'
                tier='Q' if reason else 'B'
                tables['protein_groups'].append(dict(protein_group_id=pg,study_id=sid,original_ids=original,id_namespace='UniProt accession with archived sequence-version evidence',reference_id=refid,mapping_status=status,mapping_cardinality=len(hs),source_asset_id=sid+'_supp',sheet=sh,row=i+(6 if sid=='S09' else 2)))
                tables['evidence'].append(dict(evidence_id=pg+'_evidence',protein_group_id=pg,sample_id=sample,detection_status='OBSERVED_OMV_REPORTED' if not reason else 'QUARANTINED',evidence_type='source-specific processed OMV identification table',mbr_status='enabled; direct versus MBR unresolved' if sid=='S09' else 'not reported',imputation_status='S2 pre-statistical-imputation table' if sid=='S09' else 'not reported',quality_tier=tier,topology_evidence='OMV preparation association; lumen not proven',primary_eligible=False,exclusion_reason=';'.join(reason) if reason else limitation,sequence_sha256=h))
                if not reason and h: positives.add(h); eligible_rows+=1; included+=1
                else: quarantined.append(dict(protein_group_id=pg,sequence_sha256=h,reason=';'.join(reason),original_ids=original)); quarantined_rows+=1
            reports.append(dict(sheet=sh,original_rows=len(d),parsed_rows=len(d),eligible_B_rows=eligible_rows,quarantined_rows=quarantined_rows,sample_columns=abundance))
        for h in refhashes: tables['observations'].append(dict(sequence_sha256=h,reference_id=refid,study_id=sid,study_group='PXD034641' if sid=='S09' else 'S10',genus=genus,observed_omv_A=0,observed_omv_AB=int(h in positives)))
        parser_reports.append(dict(study_id=sid,unique_B_positive_sequences=len(positives),background_unique_sequences=len(refhashes),eligible_rows=included,grade_A_rows=0,sheets=reports,reference_provenance=asset['source_url'],limitations='Exact stable versions only; qualified as B, not automatically upgraded to reach an A-tier gate. Experimental strain and search reference strain remain separate.'))
