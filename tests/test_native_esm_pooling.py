import numpy as np
import pytest
torch=pytest.importorskip('torch');esm=pytest.importorskip('esm')
from omvseq.features.native_esm import NativeESM
from omvseq.features.pooling import windows,pool

class ExplicitUnitModel:
 def __call__(self,tokens,repr_layers,return_contacts):
  assert return_contacts is False
  positions=torch.arange(tokens.shape[1]).repeat(tokens.shape[0],1)
  return {'representations':{30:torch.stack([tokens.float(),positions.float()],dim=-1)}}

def encoder():
 e=object.__new__(NativeESM);e.torch=torch;e.dim=2;e.layer=30;e.model=ExplicitUnitModel();e.alphabet=esm.data.Alphabet.from_architecture('ESM-1b');e.converter=e.alphabet.get_batch_converter();return e

def test_special_padding_exclusion_and_short_terminal_identity():
 e=encoder();a=e.encode(['ACD','WY'],batch_size=2)
 for i,s in enumerate(['ACD','WY']):
  expected=np.array([np.mean([e.alphabet.get_idx(c) for c in s]),(len(s)+1)/2])
  np.testing.assert_allclose(a[i],np.tile(expected,(3,1)),atol=1e-6)

def test_full_long_window_contributions_and_J_token_mapping():
 e=encoder();length=1001;seq='A'*length;a=e.encode([seq],batch_size=4)[0];vectors=[(start,end,np.stack([np.full(end-start,e.alphabet.get_idx('A')),np.arange(1,end-start+1)],axis=1)) for start,end in windows(length)]
 np.testing.assert_allclose(a,pool(length,vectors),rtol=1e-6,atol=1e-5)
 np.testing.assert_allclose(e.encode(['J']),e.encode(['X']))
