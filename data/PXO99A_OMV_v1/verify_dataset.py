from pathlib import Path
import csv,json,math,hashlib,zipfile
D=Path(__file__).resolve().parent;H=lambda b:hashlib.sha256(b).hexdigest()
for line in (D/'SHA256SUMS').read_text().splitlines():
 sha,name=line.split('  ',1);assert H((D/name).read_bytes())==sha,name
with zipfile.ZipFile(D/'original/PXO99A_OMV_identification_reports_original.zip') as z:assert z.testzip() is None
read=lambda name:list(csv.DictReader((D/name).open(newline=''),delimiter='\t'))
assert len(read('reports/Protein_quant.tsv'))==564;assert len(read('reports/Peptide_quant.tsv'))==9577
panel=read('processed/primary_panel.tsv');assert len(panel)==4566;assert sum(int(r['observed_omv']) for r in panel)==361
assert sum(int(r['condition_Pre']) for r in panel)==289 and sum(int(r['condition_After']) for r in panel)==222
reserved=[r for r in panel if r['partition']=='holdout']
if not reserved:reserved=[r for r in panel if r['partition'] in ['reserved','reserved_families']]
assert len(reserved)==949,sorted(set(r['partition'] for r in panel));assert sum(int(r['observed_omv']) for r in reserved)==93
ordered=sorted(reserved,key=lambda r:(-float(r['association_score']),r['sequence_sha256']));K=math.ceil(.05*len(reserved));T=sum(int(r['observed_omv']) for r in ordered[:K]);assert K==48 and T==34
whole=sorted(panel,key=lambda r:(-float(r['association_score']),r['sequence_sha256']));assert sum(int(r['observed_omv']) for r in whole[:math.ceil(.05*len(panel))])==139
sequences={};key=None;parts=[]
for line in (D/'references/sequence_union.faa').read_text().splitlines()+['>END']:
 if line.startswith('>'):
  if key is not None:
   seq=''.join(parts);assert H(seq.encode())==key,key;sequences[key]=seq
  key=line[1:].split()[0];parts=[]
 else:parts.append(line.strip())
assert len(sequences)==4583 and all(r['sequence_sha256'] in sequences for r in panel)
print(json.dumps({'status':'PASS','protein_report_rows':564,'peptide_report_rows':9577,'primary_sequences':4566,'observed_positives':361,'reserved_N':949,'reserved_M':93,'top5_K':K,'top5_T':T,'EF5':(T/K)/(93/949),'all_payload_hashes_verified':True,'sequence_hashes_verified':len(sequences)},indent=2))
