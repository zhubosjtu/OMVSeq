"""Re-fit the released public24 learner from bundled frozen public features."""
from pathlib import Path
import argparse,json,os,sys
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd,joblib
from evidence_pu import ConfidencePUEnsemble
from omvseq.storage import sha256,atomic_json

def main():
 p=argparse.ArgumentParser();p.add_argument('--package',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=8);a=p.parse_args();root=a.package.resolve();out=a.out.resolve()
 if out.is_relative_to(root):raise ValueError('Choose an output directory outside the frozen training package')
 lock=json.loads((root/'TRAINING_FREEZE.json').read_text())
 for name,h in lock['files'].items():
  path=(root/name).resolve()
  if not path.is_relative_to(root) or sha256(path)!=h:raise RuntimeError('Training package checksum mismatch: '+name)
 cfg=json.loads((root/'selected_training_config.json').read_text());idx=pd.read_parquet(root/'features/feature_index.parquet');positions={h:i for i,h in enumerate(idx.sequence_sha256)};train=pd.read_parquet(root/'data/selected_train.parquet');X=np.load(root/'features/features.npy',mmap_mode='r');names=json.loads((root/'features/feature_spec.json').read_text())['names'];columns=[i for i,n in enumerate(names) if n.startswith('esm_global_')]
 if cfg['features']=='fusion':columns=list(range(486))+columns
 elif cfg['features']=='physicochemical':columns=list(range(486))
 model=ConfidencePUEnsemble(kind='linear',C=.01,bags=10,ratio=5,seeds=[17,42,2026],balanced=True,columns=columns,workers=a.workers,quality_column=names.index('ambiguous_fraction')).fit(X[[positions[h] for h in train.sequence_sha256]],train.training_positive.to_numpy(dtype=int),train,train.sequence_sha256.tolist());out.mkdir(parents=True,exist_ok=True);pd.DataFrame(model.samples_).to_parquet(out/'sampling.parquet',index=False);del model.samples_;joblib.dump(model,out/'model.joblib',compress=3);atomic_json(out/'training_receipt.json',dict(training_package_sha256=sha256(root/'TRAINING_FREEZE.json'),model_sha256=sha256(out/'model.joblib'),sampling_sha256=sha256(out/'sampling.parquet'),training_rows=len(model.training_ids_),positive_rows=len(model.positive_ids_),private_data_used=False))
if __name__=='__main__':main()
