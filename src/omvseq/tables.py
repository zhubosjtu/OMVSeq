import os,pathlib
import pandas as pd
from .storage import sha256

def write(df,path,tsv=True):
    path=pathlib.Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    part=path.with_name(path.name+'.partial'); df.to_parquet(part,index=False); os.replace(part,path)
    if tsv: df.to_csv(path.with_suffix('.tsv'),sep='\t',index=False)
    return path

def read(root,name): return pd.read_parquet(pathlib.Path(root)/name)
