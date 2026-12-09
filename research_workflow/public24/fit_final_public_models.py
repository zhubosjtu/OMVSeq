from pathlib import Path
import os,sys,json
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd
R=Path('/data/workbench/zhubo/OMVa包裹蛋白预测/omvseq');sys.path.insert(0,str(R/'src'));from omvseq.storage import Storage,atomic_json,sha256
U=Path(__file__).resolve().parents[1];sys.path.insert(0,str(U/'source'));from evaluate_public_development import training_frame,fit_cell,CONFIGS,fingerprint
def main():
 selection=json.loads((U/'models/public_selection_lock.json').read_text());assert not selection['private_outcomes_used'];obs=pd.read_parquet(U/'data/observations.parquet').merge(pd.read_parquet(U/'data/homology_groups.parquet')[['sequence_sha256','homology_group']],on='sequence_sha256',validate='many_to_one');names=json.loads((U/'features/feature_spec.json').read_text())['names'];X=np.load(U/'features/features.npy',mmap_mode='r');idx={h:i for i,h in enumerate(pd.read_parquet(U/'features/feature_index.parquet').sequence_sha256)};chosen=selection['selected_config'];configs=[dict(chosen,name='public24_selected'),next(c for c in CONFIGS if c['name']=='A12_clean'),next(c for c in CONFIGS if c['name']=='AB_PC050')];
 if chosen['features']=='fusion':configs.append(dict(name='AB_global_same_weight',scope='AB',B=chosen['B'],features='global'))
 fits={};context=fingerprint(dict(selection=sha256(U/'models/public_selection_lock.json'),data=sha256(U/'data/sequence_snapshot.json'),features=sha256(U/'features/dataset_manifest.json'),driver=sha256(Path(__file__))))
 with Storage(R).reserve('public24-final-fits-before-private-assessment',2_000_000_000,[U/'models']):
  for cfg in configs:
   tr=training_frame(obs,cfg);rec=fit_cell(U/'models'/cfg['name'],tr,X,idx,names,cfg,context);fits[cfg['name']]=rec
  # Already trained, more stringent public Xanthomonas-heldout/family-purged model.
  held=U/'evaluation/public_development/Xanthomonas'/chosen['name'];fit=json.loads((held/'fit.json').read_text());assert sha256(held/'model.joblib')==fit['model_sha256'];fits['public24_Xanthomonas_heldout']=dict(fit,path=str(held/'model.joblib'),scope='All Xanthomonas source rows and all homology30/coverage80 groups in the public Xanthomonas full reference panel removed')
  trained_ids=pd.read_parquet(U/'models/public24_selected/train.parquet');manifest=json.loads((U/'data/sequence_snapshot.json').read_text());assert set(';'.join(trained_ids.source_studies).split(';'))==set(manifest['public24_studies']);freeze=dict(status='PUBLIC_ONLY_MODELS_FROZEN_BEFORE_NEW_PRIVATE_PREDICTIONS',selected='public24_selected',selection_sha256=sha256(U/'models/public_selection_lock.json'),source_studies=24,source_genera=19,source_positive_sequences=15441,training_corpus_sha256=sha256(U/'data/sequence_snapshot.json'),feature_manifest_sha256=sha256(U/'features/dataset_manifest.json'),implementation_sha256=sha256(U/'source/evidence_pu.py'),encoder_pin_sha256=sha256(R/'locks/esm2_150m_native.json'),models=fits,private_labels_used=False,private_predictions_for_this_version_seen=False,prior_private_evaluations_acknowledged=True,default_pointer_changed=False);p=U/'models/PUBLIC_MODEL_FREEZE.json'
  if p.exists():assert json.loads(p.read_text())==freeze
  else:atomic_json(p,freeze)
  print('PUBLIC24_FINAL_MODELS_FROZEN',json.dumps(freeze),flush=True)

if __name__=='__main__':main()
