from pathlib import Path
import sys,json,hashlib,collections,os,re
import pandas as pd,numpy as np
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
U=Path(__file__).resolve().parents[1];O=U/'private';P=R/'external_private/PXO99A_v0.2_blind';sys.path.insert(0,str(R/'extensions/pxo99a_private_validation'));from peptide_map import clean_peptide,map_peptides
assert (U/'models/PUBLIC_MODEL_FREEZE.json').exists(),'Freeze public model before private assessment';assert (O/'predictions/PREDICTIONS_LOCK.json').exists(),'Freeze predictions before scoring labels'
source=next((P/'data/ms_extracted').rglob('*.xlsx'));pr=pd.read_excel(source,sheet_name='Protein_quant').fillna('');pep=pd.read_excel(source,sheet_name='Peptide_quant');targets=pd.read_parquet(O/'data/target_sequences.parquet');seqs=dict(zip(targets.sequence_sha256,targets.normalized_sequence));pep['clean_sequence']=pep.Sequence.map(clean_peptide);pep['PEP_numeric']=pd.to_numeric(pep.PEP,errors='coerce');pep['canonical']=pep.clean_sequence.map(lambda x:x.replace('L','I') if x else None);pep=pep.loc[pep.clean_sequence.notna() & pep.clean_sequence.str.len().eq(pd.to_numeric(pep.Length,errors='coerce'))].copy();assert set(pep.Experiment.astype(str))<=set(['Pre','After']);mapping=map_peptides(pep.clean_sequence,seqs)
def tokens(text):return [x for x in re.split(r'[;,\s]+',str(text)) if x and x!='nan']
byacc=collections.defaultdict(list)
for row in pep.to_dict('records'):
 for acc in tokens(row['Protein accession']):byacc[acc].append(row)
annotations=pd.read_parquet(O/'data/RefSeq_gene_annotations.parquet');ref=pd.read_parquet(O/'data/RefSeq_reference_memberships.parquet');uref=pd.read_parquet(O/'data/UniProt_reference_memberships.parquet');aliases={};a=collections.defaultdict(set)
for row in annotations.itertuples(index=False):
 for value in [row.protein_id,row.protein_id.rsplit('.',1)[0],row.locus_tag,*str(row.old_locus_tags).split(';')]:
  if value:a[value].add(row.sequence_sha256)
aliases['RefSeq']=a;a=collections.defaultdict(set)
for row in pd.read_parquet(P/'data/aliases.parquet').itertuples(index=False):
 if row.source=='UniProt':a[row.alias].add(row.sequence_sha256)
for row in pd.read_parquet(P/'data/RefSeq_public_identity_bridge.parquet').itertuples(index=False):
 if row.sequence_sha256 in set(uref.sequence_sha256):a[row.protein_id].add(row.sequence_sha256)
aliases['UniProt']=a;panels=[];audits=[];evidence=[];mapping_summaries=[]
for refname,refs in [('RefSeq',ref),('UniProt',uref)]:
 allowed=set(refs.sequence_sha256);alias=aliases[refname];strict=collections.defaultdict(lambda:collections.defaultdict(set));author=collections.defaultdict(lambda:collections.defaultdict(set));reported_rows=0;mapped_rows=0;strict_rows=0
 for rownum,row in pr.iterrows():
  accessions=tokens(row['Protein accession']);text=' '.join(accessions)+' '+str(row['Protein description'])
  if re.search(r'REV__|CON__|REVERSE|contaminant',text,re.I):continue
  reported_rows+=1;direct=set().union(*(alias.get(acc,set()) for acc in accessions))&allowed;psms=[p for acc in accessions for p in byacc.get(acc,[])];support=collections.defaultdict(lambda:collections.defaultdict(set));uniques=collections.defaultdict(lambda:collections.defaultdict(set));authorsupport=collections.defaultdict(lambda:collections.defaultdict(set));authorunique=collections.defaultdict(lambda:collections.defaultdict(set))
  for p in psms:
   if not np.isfinite(p['PEP_numeric']) or p['PEP_numeric']>.01:continue
   matches=mapping.get(p['canonical'],set())&allowed;condition=str(p['Experiment'])
   for h in matches:
    if len(p['clean_sequence'])>=6:
     authorsupport[h][condition].add(p['canonical'])
     if len(matches)==1:authorunique[h][condition].add(p['canonical'])
    if len(p['clean_sequence'])>=7:
     support[h][condition].add(p['canonical'])
     if len(matches)==1:uniques[h][condition].add(p['canonical'])
  qualified={h for h in support if len(set().union(*support[h].values()))>=2 and len(set().union(*uniques[h].values()))>=1};authorqualified={h for h in authorsupport if len(set().union(*authorsupport[h].values()))>=1 and len(set().union(*authorunique[h].values()))>=1}
  if len(direct)==1:identity=next(iter(direct));method='EXACT_VERSIONED_ACCESSION_OR_LOCUS'
  elif len(qualified)==1:identity=next(iter(qualified));method='TWO_DIRECT_PEPTIDES_WITH_UNIQUE_REFERENCE_MAPPING'
  else:identity=None;method='AMBIGUOUS_OR_UNMAPPED'
  source_two=pd.to_numeric(row['Peptides'],errors='coerce')>=2 and pd.to_numeric(row['Unique Peptides'],errors='coerce')>=1;source_one=pd.to_numeric(row['Unique Peptides'],errors='coerce')>=1;accepted=identity is not None and identity in qualified and source_two and not (qualified-{identity});accepted_author=identity is not None and identity in authorqualified and source_one and not (authorqualified-{identity})
  if identity is not None:mapped_rows+=1
  if accepted:
   strict_rows+=1
   for condition in ['Pre','After']:
    strict[identity][condition]|=support[identity][condition]
    for p in psms:
     if str(p['Experiment'])==condition and p['canonical'] in support[identity][condition] and p['PEP_numeric']<=.01:evidence.append(dict(reference=refname,source_row=int(rownum),sequence_sha256=identity,condition=condition,peptide=p['clean_sequence'],peptide_IL=p['canonical'],PEP=float(p['PEP_numeric']),independently_unique_in_reference=len(mapping[p['canonical']]&allowed)==1))
  if accepted_author:
   for condition in ['Pre','After']:author[identity][condition]|=authorsupport[identity][condition]
  audits.append(dict(reference=refname,source_row=int(rownum),accessions=str(row['Protein accession']),direct_reference_targets=len(direct),identity_method=method,mapped_sequence_sha256=identity or '',source_reported_two_peptides=bool(source_two),strict_accepted=bool(accepted),author_sensitivity_accepted=bool(accepted_author)))
 base=refs[['sequence_sha256']].drop_duplicates().copy();base['reference']=refname
 for condition in ['Pre','After']:
  def qualified_condition(h):
   ps=strict[h][condition];unique={p for p in ps if len(mapping[p]&allowed)==1};return int(len(ps)>=2 and len(unique)>=1)
  base['observed_'+condition]=base.sequence_sha256.map(qualified_condition).astype(int)
  base['author_'+condition]=base.sequence_sha256.map(lambda h:int(any(len(mapping[p]&allowed)==1 for p in author[h][condition]))).astype(int)
 base['observed_union']=base.sequence_sha256.map(lambda h:int(len(set().union(*strict[h].values()))>=2 and any(len(mapping[p]&allowed)==1 for p in set().union(*strict[h].values())))).astype(int);base['author_union']=base.sequence_sha256.map(lambda h:int(bool(set().union(*author[h].values())))).astype(int);panels.append(base);mapping_summaries.append(dict(reference=refname,N=len(base),strict_union=int(base.observed_union.sum()),strict_pre=int(base.observed_Pre.sum()),strict_after=int(base.observed_After.sum()),author_union=int(base.author_union.sum()),reported_source_rows=reported_rows,mapped_source_rows=mapped_rows,mapping_coverage=mapped_rows/reported_rows,strict_accepted_source_rows=strict_rows))
with Storage(R).reserve('PXO99A-author-reference-private-label-reconstruction',500_000_000,[O/'labels']):
 panel=pd.concat(panels,ignore_index=True);panel.to_parquet(O/'labels/panels.parquet',index=False);pd.DataFrame(audits).to_parquet(O/'labels/protein_mapping_audit.parquet',index=False);pd.DataFrame(evidence).drop_duplicates().to_parquet(O/'labels/direct_peptide_evidence.parquet',index=False);atomic_json(O/'labels/LABELS_LOCK.json',dict(status='LABELS_RECONSTRUCTED_AFTER_MODEL_AND_PREDICTION_FREEZE',public_model_freeze_sha256=sha256(U/'models/PUBLIC_MODEL_FREEZE.json'),predictions_lock_sha256=sha256(O/'predictions/PREDICTIONS_LOCK.json'),source_MS_sha256=sha256(source),author_methods_sha256=sha256(U/'methods/author_Materials_and_Methods_20261208.docx'),primary='RefSeq',summaries=mapping_summaries,strict='Two direct>=7aa peptides,PEP<=.01,atleastone independentlyunique;source Peptides>=2/Unique>=1;protein source acceptanceFDR1% as reported in author methods',sensitivity='>=1unique direct>=6aa accepted peptide;author-reported identification criteria',files={p.name:sha256(p) for p in (O/'labels').glob('*.parquet')},model_training_or_selection_used_private_labels=False));print('PRIVATE_LABELS_RECONSTRUCTED',json.dumps(mapping_summaries),flush=True)
