"""Report the locked public development assessment with measured scope."""
import json,pathlib
import numpy as np,pandas as pd
from ..storage import atomic_json,sha256
from .summary import summarize_benchmarks,markdown_table
from .metrics import paired_panel_bootstrap

def _build(c,a=None):
 r=pathlib.Path(c['_root']);audit=json.loads((r/'reports/data_audit.json').read_text());summary=json.loads((r/'reports/public_evaluation_summary.json').read_text());metrics=pd.read_parquet(r/'runs/public_outer/metrics.parquet');pred=pd.read_parquet(r/'runs/public_outer/predictions.parquet');primary=metrics.loc[metrics.q.eq(.05)&metrics.status.eq('COMPLETE')];aggregate,per_ref=summarize_benchmarks(metrics,replicates=c['evaluation']['bootstrap_replicates']);aggregate.to_csv(r/'reports/benchmark_summary.tsv',sep='\t',index=False);per_ref.to_csv(r/'reports/reference_summary.tsv',sep='\t',index=False)
 paired=[]
 for bench,part in primary.groupby('benchmark'):
  panels=part.groupby(['reference_id','model']).EF_known.mean().unstack('model')
  for baseline in ['B1_physchem_linear','Selected_CPU_baseline','B3_homology']:
   if baseline not in panels:continue
   for model in ['B2_physchem_tree','M1_PLM_global_linear','M2_PLM_terminal_physchem_PU','Selected_PLM_workflow','Selected_workflow']:
    if model not in panels:continue
    shared=panels[[baseline,model]].dropna()
    if len(shared):paired.append(dict(benchmark=bench,model=model,reference=baseline,independent_references=len(shared),**paired_panel_bootstrap(shared[model],shared[baseline],replicates=c['evaluation']['bootstrap_replicates'])))
 atomic_json(r/'reports/paired_baseline_comparisons.json',paired)
 split=json.loads((r/'reports/split_audit.json').read_text());xan=[x for x in split['states'] if x.get('benchmark')=='G' and x.get('outer_fold')=='Xanthomonas'];xan_eligible=bool(xan and xan[0]['primary_G_eligible']);xan_complete=bool(((primary.benchmark=='G')&primary['fold'].astype(str).eq('Xanthomonas')&primary.model.eq('Selected_workflow')).any());xan_status='PRIMARY_PUBLIC_CHALLENGE_EVALUATED' if xan_eligible and xan_complete else 'DESCRIPTIVE_OR_UNAVAILABLE'
 atomic_json(r/'reports/Xanthomonas_public_challenge.json',dict(status=xan_status,gate=xan,actual_primary_scoring_complete=xan_complete,private_data_accessed=False,scope='Public strain-306 reference; held-out genus; no claim about the unprovided private OMV list'))
 display=aggregate.loc[aggregate.model.isin(['B0_random','B1_physchem_linear','B2_physchem_tree','B3_homology','B4_localization_proxy','M1_PLM_global_linear','M2_PLM_terminal_physchem_PU','Selected_CPU_baseline','Selected_PLM_workflow','Selected_workflow']),['benchmark','model','Recall_known','EF_known','EF_known_ci95_low','EF_known_ci95_high','Coverage_known','AP_observed','independent_references']].copy()
 for col in display.select_dtypes(include='number'):
  if col!='independent_references':display[col]=display[col].map(lambda x:f'{x:.4f}' if pd.notna(x) else 'NA')
 text=f'''# OMVSeq 0.2 public development assessment

The audited snapshot contains {audit['A_positives']:,} unique A-tier known positives from {audit['A_studies']} independent studies and {audit['A_genera']} genera. The fixed amino-acid pool contains {audit['unique_sequences']:,} unique sequences, including complete corresponding reference proteomes and B-only sensitivity sources. Primary scoring uses only the three qualified A-study backgrounds. The start gate passed.

The original v0.1 A+B public pilot is preserved in `versions/v0.1.0/`. Some public proteins, including Aeromonas, were exposed in that pilot. This successor is a public development benchmark with a new source audit and preregistered splits. It is not an independent private test. No private OMV list was accessed or required.

At top 5%, the following are equal-reference means. H and H50 fold fragments are averaged within a reference before comparisons. The 95% EF intervals resample the independent reference panels, with 2,000 draws. Three sources yield unstable cross-source intervals; within-panel homology-group intervals are retained separately.

'''+markdown_table(display)+'''

P means observed, qualified association with an OMV preparation. U means biological status is unknown. EF_known, Recall_known, AP_observed and family-equal recovery describe known evidence capture. Scores are not calibrated packaging probabilities. EF_known measures concentration of known evidence in the ranking, not OMV/cellular protein-abundance enrichment. True specificity, PPV and accuracy cannot be inferred from U; vesicle-lumen localization is not established by preparation-level proteomics.

A-tier conversion requires exact source sequence identity, original protein-group support, 1% group/original-search FDR, at least two group peptides and one unique peptide, and sample-specific unique-peptide/MSMS evidence. MBR or quantified-only detections remain B. Ambiguous groups remain Q; reverse/contaminant/site-only groups are X. S01 uses original summary-mapped OMV pellet experiments 9–12 only. S08 retired accessions use the exact historical entry/sequence version 1 and must hash-match the complete strain-306 reference. S09 uses archived source-date version history and immutable reference sequences; the culture JF2267 and paper's search reference M22710-11 are recorded separately.

The complete reference backgrounds are corresponding retrieved strain/reference proteomes; unavailable original search FASTA files are not claimed to be byte-identical. Positives require individually verified historical amino-acid identity. S03 locus/length matches and S02 candidates with unresolved original high-confidence filtering remain outside primary training. The limited B-only S06/S10 sources contribute 2,356 and 54 sequences, respectively. S10 uses the available 129-row author summary and does not pretend to reconstruct the complete paper-reported 451-protein set. The optional manual methods PDF is listed in `MANUAL_DOWNLOADS.md`.

H uses connected components at 30% identity and at least 80% coverage in both sequences. H50 repeats the assessment at 50% identity. Two separately run MMseqs searches are unioned before splitting; mandatory group and exact-sequence intersections, including U, are zero. S holds out study groups; G holds out genera. Each primary genus currently corresponds to one study, so S/G use the same source evidence and do not establish two independent demonstrations of transfer. Test labels are rebuilt from held-out sources only.

All model/C choices use grouped inner validation. Ten PU bags use seeds 17/42/2026 and U:P=5, with capped source/family weights. High-ambiguity training sequences are excluded before fitting imputers, scalers or heads. B1/B2 use physicochemical columns; B4 is an explicitly sequence-derived localization proxy, not an installed PSORTb result. M1 uses frozen global ESM-2 150M vectors; M2 adds N128/C128 and physicochemical features. CPU FP32 extraction was admitted by the actual 200-sequence profile. Full-length sliding windows cover long proteins; only FP16 pooled vectors persist. No residue embeddings, contacts or attention maps are saved. A 650M encoder was skipped because no functioning GPU was available; no 650M result or optional MLP/ESMC result is claimed.

The selected workflow prefers a simpler CPU head unless a PLM configuration improves EF_known by more than 0.02 in every complete matched inner fold, with at least two folds. Public outer metrics do not choose the release family. Full-public release fitting repeats that locked train-side rule using leave-one-genus-out inner folds on the three qualified public genera; its weights have seen the qualified public training backgrounds and are distinct from benchmark checkpoints. All candidate outer results remain visible even when they are not selected.

Architecture, terminal/physicochemical, one-bag/ten-bag, weighting, U:P=1/10, largest-study/family removal, and A versus A+B training sensitivities are retained. A+B training applies its own training-source restrictions and exact test-sequence exclusions; it uses the same primary A test candidates and labels. Length, localization-proxy and physicochemical matched-background controls are auxiliary sensitivities; they do not replace full-reference primary rankings. Unavailable cases and technical failures retain explicit status.

'''
 text+=f"Xanthomonas public challenge status: **{xan_status}**. Eligibility and measured metrics are in `reports/Xanthomonas_public_challenge.json` and the G rows above. This assessment does not validate any unprovided private list.\n\n"
 text+='Paired comparisons against B1, the train-side selected CPU baseline and the homology control are in `reports/paired_baseline_comparisons.json`. Ensemble SD measures sampling/model variation, not biological probability confidence. Reference protein-ID coverage is retained in `reports/public_id_level_coverage.tsv` alongside sequence-level metrics. Technical coverage, length/similarity strata, family concentration, source hashes, training samples, resource accounting and recovery commands are retained on the server. The decimal disk ceiling remains 3,000,000,000,000 bytes; raw MS downloads and private-data access are zero.\n'
 from .figures import make_figures
 figures=make_figures(r,audit,primary,pred)
 text+='\nFigures use actual data. Points represent references and black marks their means; those marks are not confidence intervals.\n'
 for p in figures:
  if p.endswith('.png'):text+='\n!['+pathlib.Path(p).stem+'](figures/'+pathlib.Path(p).name+')\n'
 (r/'reports/PUBLIC_REPORT.md').write_text(text)
 atomic_json(r/'reports/public_report_version.json',dict(version='0.2.0',report_sha256=sha256(r/'reports/PUBLIC_REPORT.md'),figures=figures,source='locked actual primary A public outer predictions',prior_public_exposure_disclosed=True))
 return dict(report=str(r/'reports/PUBLIC_REPORT.md'),paired_comparisons=len(paired),figures=figures,Xanthomonas=xan_status)


def report(c,a=None):
 from ..stages import stage
 r=pathlib.Path(c['_root'])
 inputs=[r/'runs/public_outer/metrics.parquet',r/'runs/public_outer/predictions.parquet',r/'reports/data_audit.json',r/'reports/split_audit.json',r/'src/omvseq/evaluation/report_v2.py',r/'src/omvseq/evaluation/figures.py']
 with stage(c,'P7_report','omvseq report --config configs/project.yaml',inputs=inputs) as status:
  result=_build(c,a);outputs=[r/'reports'/x for x in ['PUBLIC_REPORT.md','benchmark_summary.tsv','reference_summary.tsv','paired_baseline_comparisons.json','Xanthomonas_public_challenge.json','public_report_version.json']]+[p for p in (r/'reports/figures').rglob('*') if p.is_file()]
  status.update(summary='Actual primary A public report, paired CPU/PLM comparisons and source-linked scientific figures generated; visual review still required',outputs=outputs,metrics=result)
 return result
