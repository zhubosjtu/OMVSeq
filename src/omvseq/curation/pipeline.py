from __future__ import annotations
import hashlib,json,pathlib,re
import numpy as np,pandas as pd
from ..storage import Storage,atomic_json,sha256
from ..stages import stage
from ..tables import write
from .sequence import normalize,map_group

TABLE_COLUMNS={
'samples':['sample_id','study_id','sample_label_original','fraction','organism_paper','strain_paper','organism_repository','reference_proteome_id','reference_version','purification_note','sample_map_evidence'],
'protein_groups':['protein_group_id','study_id','original_ids','id_namespace','reference_id','mapping_status','mapping_cardinality','source_asset_id','sheet','row'],
'evidence':['evidence_id','protein_group_id','sample_id','detection_status','evidence_type','mbr_status','imputation_status','quality_tier','topology_evidence','primary_eligible','exclusion_reason','sequence_sha256'],
'memberships':['sequence_sha256','reference_id','protein_id','taxid','genus','species','strain'],
'references':['reference_id','organism','strain','assembly_or_proteome_accession','version','source_url','fasta_sha256','is_original_search_reference'],
'observations':['sequence_sha256','reference_id','study_id','study_group','genus','observed_omv_A','observed_omv_AB']}

def curate(c,a=None):
    if c.get('project',{}).get('version')=='0.2.0':
        from .public_v2 import curate_v2
        return curate_v2(c,a)
    root=pathlib.Path(c['_root'])
    if (root/'runs/outer_unsealed.json').exists(): raise RuntimeError('Public outer tests are already unsealed. Preserve this dataset/split/model/report snapshot and create an explicitly versioned successor under the same storage accounting before curating new evidence.')
    s=Storage(root)
    from .provenance import verify_public_inputs
    verify_public_inputs(root)
    tables={k:[] for k in TABLE_COLUMNS}; sequences={}; aliases={}; metadata={}; parser_reports=[]; quarantined=[]
    with stage(c,'P2','omvseq curate --config configs/project.yaml',inputs=[root/'registry/assets.parquet',root/'data/source_tables/S06_Pst.xlsx',root/'data/reference_proteomes/Pst_UP000002515.tsv',root/'registry/archived_reference_assets.json',root/'data/source_tables/S09/supplement/Supplement_table_S2.xlsx',root/'data/source_tables/S10/supplement/Table S1.xlsx']) as result:
        path=root/'data/reference_proteomes/Pst_UP000002515.tsv'; ref=pd.read_csv(path,sep='\t'); refid='Pst_UP000002515_current_sequence_history_verified'; year_cutoff='2022-01-01'
        for _,row in ref.iterrows():
            n=normalize(row['Sequence']); h=n['sequence_sha256']; sequences[h]=n; metadata[h]=row.to_dict()
            for alias in str(row['Gene Names (ordered locus)']).split()+[str(row['Entry'])]: aliases.setdefault(alias,set()).add(h)
            tables['memberships'].append(dict(sequence_sha256=h,reference_id=refid,protein_id=row['Entry'],taxid=int(row['Organism (ID)']),genus='Pseudomonas',species='Pseudomonas syringae',strain='ATCC BAA-871 / DC3000'))
        refurl=next(x['source_url'] for x in json.loads((root/'registry/reference_assets.json').read_text()) if x['name']=='Pst_UP000002515')
        tables['references'].append(dict(reference_id=refid,organism='Pseudomonas syringae',strain='ATCC BAA-871 / DC3000',assembly_or_proteome_accession='UP000002515',version='current snapshot with per-sequence historical dates',source_url=refurl,fasta_sha256=sha256(path),is_original_search_reference=False))
        data=pd.read_excel(root/'data/source_tables/S06_Pst.xlsx'); sampleid='S06_Pst_OMV_all'; positives=set(); mapped=0
        tables['samples'].append(dict(sample_id=sampleid,study_id='S06',sample_label_original='Pst complete/minimal OMV preparations; QC separately recorded',fraction='OMV',organism_paper='Pseudomonas syringae pv. tomato',strain_paper='DC3000',organism_repository='Pseudomonas syringae pv. tomato',reference_proteome_id=refid,reference_version='snapshot plus sequence modification dates',purification_note='Author reports purified vesicles; possible mixed OMV/OIMV populations noted in paper',sample_map_evidence='10.1128/aem.01686-22 methods; fixed author repository commit 13005d02af372717a1230047b054aa75e4f78dea'))
        abundance=[x for x in data.columns if x.startswith('Abundance: ') and ('minimal' in x.lower() or 'complete' in x.lower())]
        if len(abundance)!=6: raise RuntimeError(f'S06 parser sample-column count mismatch: {abundance}')
        for i,row in data.iterrows():
            original=str(row['Accession']); ids=[x.strip().removesuffix(' ref') for x in original.split(';')]; status,hs=map_group(ids,aliases); pg=f'S06_Pst_row{i+2}'; h=next(iter(hs)) if len(hs)==1 else None
            reason=[]
            if status!='UNIQUE_SEQUENCE': reason.append(status)
            if h:
                m=metadata[h]; seq=sequences[h]
                if seq['length']!=int(row['# AAs']): reason.append('REPORTED_LENGTH_MISMATCH')
                if str(m['Date of last sequence modification'])>=year_cutoff: reason.append('SEQUENCE_HISTORY_POSTDATES_SEARCH')
                if not seq['valid'] or seq['ambiguous_fraction']>.01: reason.append('SEQUENCE_QUALITY')
            detected=pd.to_numeric(row[abundance],errors='coerce').fillna(0).gt(0).any()
            if str(row['Protein FDR Confidence: Combined']).lower()!='high': reason.append('NOT_HIGH_CONFIDENCE')
            if str(row['Contaminant']).lower() in ['true','1','+']: reason.append('CONTAMINANT')
            if int(row['# Unique Peptides'])<1 or int(row['# PSMs'])<1: reason.append('NO_UNIQUE_PEPTIDE_OR_PSM')
            if not detected: reason.append('NO_NON_QC_OMV_ABUNDANCE')
            # Master-only summary does not resolve every underlying protein-group member.
            # Keep B, never inflate the A-tier start gate from incomplete group evidence.
            tier='Q' if reason else 'B'
            tables['protein_groups'].append(dict(protein_group_id=pg,study_id='S06',original_ids=original,id_namespace='Pseudomonas Genome Database ordered locus',reference_id=refid,mapping_status=status,mapping_cardinality=len(hs),source_asset_id='S06_Pst',sheet='Table S5. Pst protein',row=i+2))
            tables['evidence'].append(dict(evidence_id=pg+'_evidence',protein_group_id=pg,sample_id=sampleid,detection_status='OBSERVED_OMV_REPORTED' if not reason else 'QUARANTINED',evidence_type='author high-confidence master-protein processed summary',mbr_status='Minora Feature Mapper used; sample-specific direct spectra not available in this table',imputation_status='not established; missing values are not treated as detections',quality_tier=tier,topology_evidence='OMV preparation association; lumen not proven',primary_eligible=False,exclusion_reason=';'.join(reason) if reason else 'B: full group/sample-spectrum evidence unavailable',sequence_sha256=h))
            if not reason and h: positives.add(h); mapped+=1
            elif reason: quarantined.append(dict(protein_group_id=pg,sequence_sha256=h,reason=';'.join(reason),original_ids=original))
        for h in sequences: tables['observations'].append(dict(sequence_sha256=h,reference_id=refid,study_id='S06',study_group='S06',genus='Pseudomonas',observed_omv_A=0,observed_omv_AB=int(h in positives)))
        parser_reports.append(dict(study_id='S06',asset='S06_Pst',original_rows=len(data),parsed_rows=len(data),unique_B_positive_sequences=len(positives),mapped_eligible_rows=mapped,background_unique_sequences=len(sequences),sample_columns=abundance,excluded_or_quarantined_rows=len(quarantined),grade_A_rows=0,limitations='Primary exact sequence source not supplied; present sequences verified by locus, length and pre-search modification date. Master-only and sample-specific spectra limitations retain tier B.'))
        from .extended import extend_public
        extend_public(c,tables,sequences,parser_reports,quarantined)
        all_positives={r['sequence_sha256'] for r in tables['evidence'] if r['quality_tier'] in ['A','B']}
        out=[]
        for name,rows in tables.items(): out.append(write(pd.DataFrame(rows,columns=TABLE_COLUMNS[name]),root/f'data/curated/{name}.parquet'))
        seqdf=pd.DataFrame(sequences.values()); out.append(write(seqdf,root/'data/curated/sequences.parquet'))
        out.append(write(pd.DataFrame(quarantined,columns=['protein_group_id','sequence_sha256','reason','original_ids']),root/'data/quarantine/records.parquet'))
        atomic_json(root/'reports/parser_audit.json',parser_reports); out.append(root/'reports/parser_audit.json')
        snapshot={'sequence_table_sha256':sha256(root/'data/curated/sequences.parquet'),'observation_table_sha256':sha256(root/'data/curated/observations.parquet'),'label_version':'public-snapshot-1','private_accessed':False,'A_positive_sequences':0,'AB_positive_sequences':len(all_positives),'start_gate_passed':False,'AB_study_groups':len({x['study_group'] for x in tables['observations']}),'AB_genera':len({x['genus'] for x in tables['observations']}),'limitations':'Public exact-sequence B-tier development snapshot; A-tier multi-study gate remains unmet; no primary scientific success claim'}
        atomic_json(root/'data/curated/snapshot.json',snapshot); out.append(root/'data/curated/snapshot.json')
        result.update(summary=f'Parsed real public sources: {len(parser_reports)} studies, {len(all_positives)} unique B positives, {len(sequences)} background; A=0. Main evidence gate unmet; full processed-table/manual retrieval pending.',outputs=out,metrics={'parsers':parser_reports,'snapshot':snapshot})
    return snapshot

def audit(c,a=None):
    if c.get('project',{}).get('version')=='0.2.0':
        from .public_v2 import audit_v2
        return audit_v2(c['_root'])
    root=pathlib.Path(c['_root'])
    from .provenance import verify_public_inputs
    verify_public_inputs(root)
    seq=pd.read_parquet(root/'data/curated/sequences.parquet'); ev=pd.read_parquet(root/'data/curated/evidence.parquet'); obs=pd.read_parquet(root/'data/curated/observations.parquet')
    if seq.sequence_sha256.duplicated().any(): raise RuntimeError('Duplicate normalized sequence rows')
    for _,r in seq.iterrows():
        if normalize(r.normalized_sequence)['sequence_sha256']!=r.sequence_sha256: raise RuntimeError('Sequence hash mismatch')
    if not set(ev.sequence_sha256.dropna()).issubset(set(seq.sequence_sha256)): raise RuntimeError('Orphan sequence evidence')
    positives=ev.loc[ev.quality_tier.eq('A') & ev.primary_eligible,'sequence_sha256'].nunique(); studies=ev.loc[ev.quality_tier.eq('A'),'sample_id'].nunique(); genera=obs.loc[obs.observed_omv_A.eq(1),'genus'].nunique()
    report={'unique_sequences':len(seq),'A_positives':int(positives),'AB_positives':int(obs.loc[obs.observed_omv_AB.eq(1),'sequence_sha256'].nunique()),'A_studies':int(studies),'A_genera':int(genera),'AB_studies':int(obs.loc[obs.observed_omv_AB.eq(1),'study_group'].nunique()),'AB_genera':int(obs.loc[obs.observed_omv_AB.eq(1),'genus'].nunique()),'initial_scientific_gate_passed':positives>=200 and studies>=3 and genera>=2,'private_accessed':False,'raw_ms_bytes_downloaded':0,'hash_integrity':'PASS','traceability':'every included evidence links original asset/sheet/row and reference history; tier B limitations retained'}
    groups=pd.read_parquet(root/'data/curated/protein_groups.parquet'); evidence_status=ev.groupby(['quality_tier','detection_status']).size().to_dict()
    report.update(sequence_quality_flag_counts=seq.quality_flags.fillna('').value_counts().to_dict(),high_ambiguity_sequences=int(seq.ambiguous_fraction.gt(.01).sum()),invalid_sequences=int((~seq.valid).sum()),protein_group_mapping_status_counts=groups.mapping_status.value_counts().to_dict(),protein_group_rows=len(groups),evidence_rows=len(ev),qualified_evidence_rows=int(ev.quality_tier.isin(['A','B']).sum()),parser_row_counts=json.loads((root/'reports/parser_audit.json').read_text()),independent_study_groups=sorted(obs.study_group.unique().tolist()),genera=sorted(obs.genus.unique().tolist()))
    if ev.loc[ev.primary_eligible].quality_tier.ne('A').any(): raise RuntimeError('Non-A evidence incorrectly marked primary eligible')
    if groups.loc[groups.mapping_status.eq('AMBIGUOUS_GROUP'),'protein_group_id'].isin(ev.loc[ev.primary_eligible,'protein_group_id']).any(): raise RuntimeError('Ambiguous protein group leaked into primary positives')
    atomic_json(root/'reports/data_audit.json',report); return report
