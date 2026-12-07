"""Source-driven successor curation. No model results or private files are read."""
from __future__ import annotations
import datetime,hashlib,json,pathlib,re
from collections import defaultdict
import numpy as np,pandas as pd
from .sequence import normalize
from ..storage import Storage,atomic_json,sha256
from ..tables import write

POLICY={'version':'0.2.0','protein_FDR_max':.01,'minimum_group_peptides':2,'minimum_group_unique_peptides':1,'direct_sample_requires_unique_peptide_and_MSMS':True,'MBR_only':'B, never A','known_contaminant_or_reverse':'X','ambiguous_group':'Q','sequence_ambiguity_training_warning':.01,'S01_OMV_experiments':[9,10,11,12],'S01_excluded_fractions':['IM','OM','post-OMV-pelleting supernatant'],'S09_bare_ID_rule':'UniSave evidence at cited 2021-06-25 search date; primary requires a sequence-version-1 history without any observed sequence changes and an exact immutable UniParc alias/reference match','S03_rule':'Full processed table recovered, but original CMR June-2008 search FASTA not recovered; locus/length alone does not promote it to A','prior_public_pilot':'Preserve and disclose v0.1 exposure; model candidates/search remain those preregistered in the original plan. Successor dataset is a public development benchmark, not private independent validation.'}

def jsonread(p):return json.loads(pathlib.Path(p).read_text())
def number(v,default=0):
 try:return float(v) if pd.notna(v) else default
 except (ValueError,TypeError):return default

def current_reference(path,source_date=None):
    d=pd.read_csv(path,sep='\t');aliases=defaultdict(set);sequences={};proof={}
    for _,row in d.iterrows():
        obj=normalize(row.Sequence);h=obj['sequence_sha256'];sequences.setdefault(h,obj);acc=str(row.Entry);aliases[acc].add(h);proof[acc]={'sequence_version':int(row['Sequence version']),'last_sequence_update':str(row['Date of last sequence modification']),'h':h}
    return d,aliases,sequences,proof

def resolve_current(ids,headers,aliases,proof,source_date):
    header_versions=defaultdict(set)
    for acc,version in re.findall(r'(?:sp|tr)\|([^|;]+)\|[^;]*?\bSV=(\d+)',str(headers)):header_versions[acc].add(int(version))
    resolved=[];reasons=[]
    for acc in ids:
        if acc not in proof:reasons.append('UNMAPPED_CURRENT_ACCESSION');continue
        p=proof[acc];versions=header_versions.get(acc,set())
        if versions:
            if versions!={p['sequence_version']}:reasons.append('EXPLICIT_SEQUENCE_VERSION_MISMATCH');continue
        elif not source_date or p['last_sequence_update']>source_date:
            reasons.append('HISTORICAL_SEQUENCE_IDENTITY_UNPROVEN');continue
        resolved.extend(aliases[acc])
    if reasons:return 'Q',None,sorted(set(reasons))
    hs=set(resolved)
    if len(hs)!=1:return 'Q',None,['MULTISEQUENCE_GROUP' if hs else 'EMPTY_MAPPING']
    return 'EXACT_SEQUENCE',next(iter(hs)),[]

def parameter_map(path):
    d=pd.read_csv(path,sep='\t',header=None,dtype=str);return {str(x).strip().lower():str(y).strip() for x,y in d.iloc[:,:2].itertuples(index=False,name=None)}

def build(root,out,*,allow_history_pending=False):
    root=pathlib.Path(root).resolve();out=pathlib.Path(out).resolve()
    if not out.is_relative_to(root):raise ValueError('Output outside project')
    out.mkdir(parents=True,exist_ok=True);s=Storage(root)
    histories=root/'registry/S09_source_date_sequence_versions.json';complete=histories.exists();versions={x['accession']:x for x in jsonread(histories)} if complete else {}
    if not complete and not allow_history_pending:raise RuntimeError('Complete S09 historical-version audit required')
    if complete:
        for x in versions.values():
            if x.get('status')=='VERSION_AT_SEARCH_DATE_VERIFIED' and (not pathlib.Path(x['history_path']).is_file() or sha256(x['history_path'])!=x['history_sha256']):raise RuntimeError('Historical accession source checksum mismatch')
    if not complete:
        for p in (root/'data/staging/S09_accession_history').glob('*.json'):
            try:
                raw=jsonread(p)['results'];dated=[x for x in raw if datetime.datetime.strptime(x['firstReleaseDate'],'%d-%b-%Y').date()<=datetime.date(2021,6,25)];chosen=max(dated,key=lambda x:(datetime.datetime.strptime(x['firstReleaseDate'],'%d-%b-%Y'),int(x['entryVersion']))) if dated else None
                if chosen:versions[p.stem]={'status':'VERSION_AT_SEARCH_DATE_VERIFIED','sequence_version_at_search_date':int(chosen['sequenceVersion']),'observed_sequence_versions':sorted({int(x['sequenceVersion']) for x in raw}),'history_sha256':sha256(p)}
            except (KeyError,ValueError):continue
    tables={x:[] for x in ['samples','references','memberships','protein_groups','evidence','observations_extended']};seqs={};audits=[];source_inputs={};uniparc_aliases=defaultdict(set)
    raw=jsonread(root/'data/reference_proteomes/S09_UP000232113_uniparc.json')['results'];aero_seqs={}
    for name in ['S01','S09']:
        for filename in ['parameters.txt','summary.txt']:
            p=root/'data/staging/original_methods'/name/filename;source_inputs[str(p.relative_to(root))]=sha256(p)
    if complete:source_inputs[str(histories.relative_to(root))]=sha256(histories)
    for row in raw:
        obj=normalize(row['sequence']['value']);h=obj['sequence_sha256'];aero_seqs[h]=obj
        for acc in row.get('uniProtKBAccessions',[]):
            if str(acc).endswith('.1'):uniparc_aliases[str(acc)[:-2]].add(h)
            elif '.' not in str(acc):uniparc_aliases[str(acc)].add(h)
    configurations=[('S01','UP000001414','Bacteroides','Bacteroides thetaiotaomicron','VPI-5482','2017-05-20',root/'data/reference_proteomes/Btheta_UP000001414.tsv'),('S08','UP000000576','Xanthomonas','Xanthomonas citri pv. citri','306','2021-01-31',root/'data/reference_proteomes/S08_UP000000576.tsv'),('S09','UP000232113','Aeromonas','Aeromonas salmonicida subsp. salmonicida','culture JF2267; search reference M22710-11','2021-06-25',root/'data/reference_proteomes/S09_UP000232113_uniparc.json')]
    with s.reserve('v2-public-source-curation',1_000_000_000,[out]):
      for sid,upid,genus,species,strain,date,refpath in configurations:
        if sid=='S09':reference=None;aliases=uniparc_aliases;local=aero_seqs;proof={}
        else:reference,aliases,local,proof=current_reference(refpath,date)
        if sid=='S08':
            historical=root/'registry/S08_historical_sequence_aliases.json'
            if not historical.exists():raise RuntimeError('S08 historical conversion audit must finish before final curation')
            archive=jsonread(historical)
            if archive['reference_sha256']!=sha256(refpath):raise RuntimeError('Historical conversion reference changed')
            source_inputs[str(historical.relative_to(root))]=sha256(historical)
            for item in archive['records']:
                if item['status']!='EXACT_HISTORICAL_SV1_IN_CURRENT_REFERENCE':continue
                for kind in ['history','fasta']:
                    path=(root/item[kind+'_path']).resolve()
                    if not path.is_relative_to(root) or sha256(path)!=item[kind+'_sha256']:raise RuntimeError('Historical sequence proof integrity failed')
                h=item['sequence_sha256'];acc=item['accession']
                if h not in local or acc in proof or item['sequence_version']!=1:raise RuntimeError('Unsafe historical accession alias')
                aliases[acc].add(h);proof[acc]={'sequence_version':1,'last_sequence_update':item['first_release_date'],'h':h,'historical_entry_version':1}
        seqs.update(local);refid=f'{sid}_{upid}_audited_v2';group='PXD011378' if sid=='S01' else 'PXD025405' if sid=='S08' else 'PXD034641';source_inputs[str(refpath.relative_to(root))]=sha256(refpath)
        tables['references'].append(dict(reference_id=refid,organism=species,strain=strain,assembly_or_proteome_accession=upid,version='current immutable retrieval; exact historical positives verified individually',source_url='https://rest.uniprot.org/uniparc/stream?query=proteome:'+upid if sid=='S09' else 'https://rest.uniprot.org/uniprotkb/stream?query=proteome:'+upid,fasta_sha256=sha256(refpath),is_original_search_reference=False,complete_reference_background=True,reference_scope='Corresponding complete strain/reference proteome; not falsely claimed identical to the unavailable original FASTA file'))
        member_rows=[(str(row.Entry),normalize(row.Sequence)['sequence_sha256']) for _,row in reference.iterrows()] if reference is not None else [(row['uniParcId'],normalize(row['sequence']['value'])['sequence_sha256']) for row in raw]
        for protein_id,h in member_rows:tables['memberships'].append(dict(sequence_sha256=h,reference_id=refid,protein_id=protein_id,taxid=226186 if sid=='S01' else 1203463 if sid=='S08' else 29491,genus=genus,species=species,strain=strain))
        files=[root/'data/staging/archive_members'/sid/'proteinGroups.txt'] if sid!='S08' else [root/'data/staging/protocol_retries'/('S08_http_Protein_groups_'+x+'.txt') for x in ['insolution','ingel']]
        positive_A=set();positive_AB=set();parser=[]
        for path in files:
          d=pd.read_csv(path,sep='\t',low_memory=False);source_inputs[str(path.relative_to(root))]=sha256(path);columns={str(c).casefold():c for c in d};msms={str(c)[len('MS/MS count '):]:c for c in d if str(c).casefold().startswith('ms/ms count ')}
          if not msms:
            identification_samples=[str(c)[len('Identification type '):] for c in d if str(c).startswith('Identification type ')]
            if len(identification_samples)==1 and 'ms/ms count' in columns:msms[identification_samples[0]]=columns['ms/ms count']
          if sid=='S01':
            summary=pd.read_csv(root/'data/staging/original_methods/S01/summary.txt',sep='\t');mapping={str(int(x.Experiment)):str(x['Raw file']) for _,x in summary.loc[summary.Experiment.notna()].iterrows()};sample_names=[str(x) for x in POLICY['S01_OMV_experiments']]
            if not all('_OMV_pellet_' in mapping.get(x,'') for x in sample_names):raise RuntimeError('S01 sample mapping unresolved')
          elif sid=='S09':mapping={x:x for x in msms};sample_names=sorted(x for x in msms if x.endswith('_OMV'))
          else:mapping={x:x for x in msms};sample_names=sorted(msms)
          if not sample_names:raise RuntimeError('No directly mapped OMV identification samples')
          if sid in ['S01','S09']:
            pm=parameter_map(root/'data/staging/original_methods'/sid/'parameters.txt')
            if float(pm['protein fdr'])>.01 or float(pm['psm fdr'])>.01:raise RuntimeError('Original FDR settings fail policy')
          elif 'q-value' not in columns:raise RuntimeError('S08 original group q-values required')
          for name in sample_names:
            sample=f'{sid}_{path.stem}_{name}';tables['samples'].append(dict(sample_id=sample,study_id=sid,sample_label_original=mapping[name],fraction='OMV',organism_paper=species,strain_paper='JF2267' if sid=='S09' else strain,organism_repository=species,reference_proteome_id=refid,reference_version=date+' search date; exact identities checked',purification_note='Original paper and processed archive; preparation association, lumen not proven',sample_map_evidence='Original MaxQuant summary maps experiments 9–12 to OMV_pellet only; IM, OM and OMV_sup excluded' if sid=='S01' else 'Only experiment suffix _OMV, excluding Cyt/Extra/IM/OM' if sid=='S09' else 'PXD025405 OMV preparations; in-solution and in-gel source tables; no invented replicate independence'))
          count_A=count_B=count_Q=count_X=0
          for i,row in d.iterrows():
            original=str(row['Protein IDs']);ids=[x.strip() for x in original.split(';') if x.strip()];known_bad=any(str(row.get(c,''))=='+' for c in ['Reverse','Potential contaminant','Contaminant','Only identified by site']) or any(x.startswith(('REV__','CON__')) for x in ids);reason=[]
            if known_bad:status='EXCLUDED';h=None;reason=['REVERSE_CONTAMINANT_OR_SITE_ONLY']
            elif sid=='S09':
              resolved=[]
              for acc in ids:
                v=versions.get(acc)
                if not v or v.get('status')!='VERSION_AT_SEARCH_DATE_VERIFIED':reason.append('HISTORY_PENDING_OR_UNAVAILABLE');continue
                if v.get('observed_sequence_versions')!=[1] or v['sequence_version_at_search_date']!=1:reason.append('CHANGED_SEQUENCE_REQUIRES_COMPLETE_CROSSREF_HISTORY');continue
                if not uniparc_aliases.get(acc):reason.append('UNMAPPED_ARCHIVED_ACCESSION');continue
                resolved.extend(uniparc_aliases[acc])
              hs=set(resolved);h=next(iter(hs)) if len(hs)==1 and not reason else None;status='EXACT_SEQUENCE' if h else 'Q'
              if len(hs)>1:reason.append('MULTISEQUENCE_GROUP')
            else:status,h,reason=resolve_current(ids,row.get('Fasta headers',''),aliases,proof,date)
            if h and (not local[h]['valid'] or local[h]['ambiguous_fraction']>.01):reason.append('SEQUENCE_QUALITY');status='Q'
            if h and int(number(row.get('Sequence length'),-1))!=local[h]['length']:reason.append('REPORTED_LENGTH_MISMATCH');status='Q'
            if number(row.get('Peptides'))<2 or number(row.get('Unique peptides'))<1:reason.append('INSUFFICIENT_GROUP_PEPTIDE_SUPPORT')
            q=number(row.get(columns.get('q-value','')),None)
            if 'q-value' in columns and (q is None or q>.01):reason.append('GROUP_Q_VALUE')
            pg=f'{sid}_{path.stem}_row{i+2}';tables['protein_groups'].append(dict(protein_group_id=pg,study_id=sid,original_ids=original,id_namespace='Exact UniProt accession/version or source-date archived conversion',reference_id=refid,mapping_status=status,mapping_cardinality=1 if h else 0,source_asset_id=sid+'_original_proteinGroups' if sid!='S08' else 'S08_pride_'+path.name.split('S08_http_')[-1],sheet=path.name,row=i+2))
            for name in sample_names:
              direct=number(row.get(msms.get(name,'')))>0 and number(row.get('Unique peptides '+name))>0;ident=str(row.get('Identification type '+name,''));signal=number(row.get('Intensity '+name))>0 or number(row.get('LFQ intensity '+name))>0;sample=f'{sid}_{path.stem}_{name}'
              tier='X' if known_bad else 'Q' if reason or not h else 'A' if direct else 'B' if signal else 'Q';detection='DIRECT_MSMS' if direct else 'MBR_OR_QUANTIFIED_WITHOUT_DIRECT_MSMS' if signal else 'NOT_OBSERVED'
              tables['evidence'].append(dict(evidence_id=pg+'_'+name,protein_group_id=pg,sample_id=sample,detection_status=detection,evidence_type='Original MaxQuant group and sample-specific unique-peptide/MSMS counts',mbr_status=ident or ('direct spectrum count available' if direct else 'not directly supported'),imputation_status='Original MaxQuant table before statistical imputation',quality_tier=tier,topology_evidence='OMV preparation association; lumen not proven',primary_eligible=tier=='A',exclusion_reason=';'.join(sorted(set(reason))) if reason else '' if tier=='A' else 'MBR/indirect only' if tier=='B' else 'No sample detection',sequence_sha256=h,group_peptides=number(row.get('Peptides')),group_unique_peptides=number(row.get('Unique peptides')),sample_unique_peptides=number(row.get('Unique peptides '+name)),sample_MSMS_count=number(row.get(msms.get(name,''))),original_q_value=q,original_PEP=number(row.get('PEP'),None)))
              if tier=='A':positive_A.add(h);positive_AB.add(h);count_A+=1
              elif tier=='B':positive_AB.add(h);count_B+=1
              elif tier=='Q':count_Q+=1
              else:count_X+=1
          parser.append(dict(file=str(path.relative_to(root)),original_group_rows=len(d),parsed_group_rows=len(d),mapped_OMV_samples=len(sample_names),A_evidence_rows=count_A,B_evidence_rows=count_B,Q_evidence_rows=count_Q,X_evidence_rows=count_X))
        for h in local:tables['observations_extended'].append(dict(sequence_sha256=h,reference_id=refid,study_id=sid,study_group=group,genus=genus,observed_omv_A=int(h in positive_A),observed_omv_AB=int(h in positive_AB)))
        audits.append(dict(study_id=sid,study_group=group,genus=genus,A_unique_sequences=len(positive_A),AB_unique_sequences=len(positive_AB),reference_sequences=len(local),files=parser))
      # Preserve explicitly limited B sources from the immutable pilot, excluding S09 now superseded by the original full table.
      legacy=root/'versions/v0.1.0/data/curated'
      if not legacy.exists():legacy=root/'data/curated'
      old_samples=pd.read_parquet(legacy/'samples.parquet');old_samples=old_samples.loc[old_samples.study_id.isin(['S06','S10'])];old_refs=set(old_samples.reference_proteome_id);old_groups=pd.read_parquet(legacy/'protein_groups.parquet');old_groups=old_groups.loc[old_groups.study_id.isin(['S06','S10'])]
      for name,frame in [('samples',old_samples),('protein_groups',old_groups),('references',pd.read_parquet(legacy/'references.parquet').loc[lambda x:x.reference_id.isin(old_refs)]),('memberships',pd.read_parquet(legacy/'memberships.parquet').loc[lambda x:x.reference_id.isin(old_refs)]),('evidence',pd.read_parquet(legacy/'evidence.parquet').loc[lambda x:x.sample_id.isin(old_samples.sample_id)]),('observations_extended',pd.read_parquet(legacy/'observations.parquet').loc[lambda x:x.study_id.isin(['S06','S10'])])]:tables[name].extend(frame.to_dict('records'))
      old_hashes={x['sequence_sha256'] for x in tables['memberships']};old_seq=pd.read_parquet(legacy/'sequences.parquet')
      for row in old_seq.loc[old_seq.sequence_sha256.isin(old_hashes)].to_dict('records'):seqs.setdefault(row['sequence_sha256'],row)
      extended=pd.DataFrame(tables.pop('observations_extended'));eligible_studies={a['study_id'] for a in audits if a['A_unique_sequences']>0};primary=extended.loc[extended.study_id.isin(eligible_studies)].copy();tables['observations']=primary.to_dict('records');tables['observations_extended']=extended.to_dict('records')
      outputs=[]
      fasta_folder=out/'references';fasta_folder.mkdir(exist_ok=True)
      for ref in tables['references']:
        fasta=fasta_folder/(ref['reference_id']+'.faa')
        with fasta.open('w') as f:
          for member in tables['memberships']:
            if member['reference_id']==ref['reference_id']:f.write('>'+str(member['protein_id'])+'\n'+seqs[member['sequence_sha256']]['normalized_sequence']+'\n')
        ref['reference_source_file_sha256']=ref['fasta_sha256'];ref['fasta_sha256']=sha256(fasta);ref['reference_fasta_path']=str(fasta.relative_to(out));outputs.append(fasta)
      for name,rows in tables.items():outputs.append(write(pd.DataFrame(rows),out/(name+'.parquet')))
      active=set(extended.sequence_sha256);sequence_df=pd.DataFrame([x for h,x in seqs.items() if h in active]);outputs.append(write(sequence_df,out/'sequences.parquet'))
      evidence=pd.DataFrame(tables['evidence']);labels=[]
      for scope,col in [('PUBLIC_A','observed_omv_A'),('PUBLIC_AB','observed_omv_AB')]:
        base=primary if scope=='PUBLIC_A' else extended
        evidence_by_sequence=evidence.loc[evidence.quality_tier.isin(['A'] if scope=='PUBLIC_A' else ['A','B'])].groupby('sequence_sha256').evidence_id.agg(list).to_dict()
        for h,part in base.groupby('sequence_sha256'):
          ids=evidence_by_sequence.get(h,[]);labels.append(dict(sequence_sha256=h,benchmark_scope=scope,observed_omv=int(part[col].max()),positive_evidence_ids=json.dumps(ids),label_status='P' if ids else 'U',label_version='public-snapshot-0.2.0'))
      outputs.append(write(pd.DataFrame(labels),out/'labels.parquet'))
      a_ids=set(evidence.loc[evidence.quality_tier.eq('A'),'sequence_sha256'].dropna());ab_ids=set(evidence.loc[evidence.quality_tier.isin(['A','B']),'sequence_sha256'].dropna());a_studies={x['study_group'] for x in audits if x['A_unique_sequences']};a_genera={x['genus'] for x in audits if x['A_unique_sequences']};gate=len(a_ids)>=200 and len(a_studies)>=3 and len(a_genera)>=2 and complete
      snapshot={'label_version':'public-snapshot-0.2.0','sequence_table_sha256':sha256(out/'sequences.parquet'),'observation_table_sha256':sha256(out/'observations.parquet'),'extended_observation_sha256':sha256(out/'observations_extended.parquet'),'private_accessed':False,'A_positive_sequences':len(a_ids),'AB_positive_sequences':len(ab_ids),'A_study_groups':len(a_studies),'A_genera':len(a_genera),'AB_study_groups':int(extended.study_group.nunique()),'AB_genera':int(extended.genus.nunique()),'start_gate_passed':gate,'source_version_audit_complete':complete,'primary_reference_count':int(primary.reference_id.nunique()),'source_driven_successor_to':'v0.1.0 engineering pilot, preserved separately','source_inputs':source_inputs,'policy':POLICY}
      atomic_json(out/'snapshot.json',snapshot);atomic_json(out/'parser_audit.json',audits);atomic_json(out/'curation_policy.json',POLICY);print(json.dumps({'A':len(a_ids),'A_studies':len(a_studies),'A_genera':len(a_genera),'AB':len(ab_ids),'sequence_pool':len(sequence_df),'history_complete':complete,'start_gate':gate,'per_study':[(x['study_id'],x['A_unique_sequences'],x['AB_unique_sequences']) for x in audits]},indent=2),flush=True)
    return snapshot

def audit_v2(root):
    root=pathlib.Path(root);base=root/'data/curated';snap=jsonread(base/'snapshot.json');seq=pd.read_parquet(base/'sequences.parquet');ev=pd.read_parquet(base/'evidence.parquet');obs=pd.read_parquet(base/'observations.parquet');extended=pd.read_parquet(base/'observations_extended.parquet');groups=pd.read_parquet(base/'protein_groups.parquet');samples=pd.read_parquet(base/'samples.parquet');refs=pd.read_parquet(base/'references.parquet')
    for rel,h in snap['source_inputs'].items():
        if sha256(root/rel)!=h:raise RuntimeError('Public source changed: '+rel)
    if seq.sequence_sha256.duplicated().any():raise RuntimeError('Duplicate sequence')
    for item in seq.itertuples(index=False):
        if normalize(item.normalized_sequence)['sequence_sha256']!=item.sequence_sha256:raise RuntimeError('Normalized sequence identity')
    if not set(ev.sequence_sha256.dropna()).issubset(set(seq.sequence_sha256)):raise RuntimeError('Evidence orphan')
    if not ev.evidence_id.is_unique or not groups.protein_group_id.is_unique or not samples.sample_id.is_unique:raise RuntimeError('Duplicate provenance identity')
    if not set(ev.sample_id).issubset(set(samples.sample_id)) or not set(ev.protein_group_id).issubset(set(groups.protein_group_id)):raise RuntimeError('Provenance orphan')
    a=ev.loc[ev.quality_tier.eq('A')];a_hash=set(a.sequence_sha256)
    if a.primary_eligible.ne(True).any() or a.sequence_sha256.isna().any() or not a.detection_status.eq('DIRECT_MSMS').all():raise RuntimeError('A evidence rule failed')
    if ev.loc[ev.primary_eligible].quality_tier.ne('A').any():raise RuntimeError('Non-A primary eligibility')
    for reference in refs.itertuples(index=False):
        path=base/reference.reference_fasta_path
        if sha256(path)!=reference.fasta_sha256:raise RuntimeError('Reference FASTA identity')
    if set(obs.loc[obs.observed_omv_A.eq(1),'sequence_sha256'])!=a_hash:raise RuntimeError('Primary observations/evidence disagree')
    joined=a.merge(samples[['sample_id','study_id']],on='sample_id',validate='many_to_one');a_studies=int(joined.study_id.nunique());a_genera=int(obs.loc[obs.observed_omv_A.eq(1),'genus'].nunique());gate=len(a_hash)>=200 and a_studies>=3 and a_genera>=2
    if gate!=snap['start_gate_passed']:raise RuntimeError('Start gate disagreement')
    report=dict(label_version=snap['label_version'],unique_sequences=len(seq),A_positives=len(a_hash),AB_positives=int(extended.loc[extended.observed_omv_AB.eq(1),'sequence_sha256'].nunique()),A_studies=a_studies,A_genera=a_genera,AB_studies=int(extended.loc[extended.observed_omv_AB.eq(1),'study_group'].nunique()),AB_genera=int(extended.loc[extended.observed_omv_AB.eq(1),'genus'].nunique()),initial_scientific_gate_passed=gate,primary_reference_count=int(obs.reference_id.nunique()),private_accessed=False,raw_ms_bytes_downloaded=0,hash_integrity='PASS',sequence_quality_flag_counts=seq.quality_flags.fillna('').value_counts().to_dict(),high_ambiguity_sequences=int(seq.ambiguous_fraction.gt(.01).sum()),invalid_sequences=int((~seq.valid).sum()),protein_group_mapping_status_counts=groups.mapping_status.value_counts().to_dict(),protein_group_rows=len(groups),evidence_rows=len(ev),qualified_evidence_rows=int(ev.quality_tier.isin(['A','B']).sum()),parser_row_counts=jsonread(base/'parser_audit.json'),independent_study_groups=sorted(obs.study_group.unique().tolist()),genera=sorted(obs.genus.unique().tolist()),evidence_tier_counts=ev.quality_tier.value_counts().to_dict(),quarantine_reasons=ev.loc[ev.quality_tier.eq('Q'),'exclusion_reason'].value_counts().head(30).to_dict(),prior_public_exposure='v0.1 pilot disclosed and preserved; successor public development, not an independent private test')
    atomic_json(root/'reports/data_audit.json',report);atomic_json(root/'reports/parser_audit.json',jsonread(base/'parser_audit.json'));return report

def curate_v2(c,a=None):
    from ..stages import stage
    root=pathlib.Path(c['_root'])
    if (root/'runs/outer_unsealed.json').exists():raise RuntimeError('Cannot recurate unsealed public evaluation')
    inputs=[root/'registry/S09_source_date_sequence_versions.json',root/'registry/S08_historical_sequence_aliases.json',root/'versions/v0.1.0/SNAPSHOT.json']
    with stage(c,'P2','omvseq curate --config configs/project.yaml',inputs=inputs) as result:
        snapshot=build(root,root/'data/curated');report=audit_v2(root)
        fixed=pd.read_parquet(root/'data/staging/v2_fixed_sequence_pool/sequences.parquet').set_index('sequence_sha256').normalized_sequence.to_dict();actual=pd.read_parquet(root/'data/curated/sequences.parquet').set_index('sequence_sha256').normalized_sequence.to_dict()
        if fixed!=actual:raise RuntimeError('Label revision changed the fixed encoder amino-acid pool')
        result.update(summary=f"Source/version audited primary A={report['A_positives']}; {report['A_studies']} independent studies, {report['A_genera']} genera; start gate={snapshot['start_gate_passed']}",outputs=[p for p in (root/'data/curated').rglob('*') if p.is_file()]+[root/'reports/data_audit.json',root/'reports/parser_audit.json'],metrics=report)
    return report
