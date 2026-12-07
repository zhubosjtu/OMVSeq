import importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location('screen',Path(__file__).resolve().parents[1]/'scripts/omvseq_screen.py');screen=importlib.util.module_from_spec(spec);spec.loader.exec_module(screen)

def test_unique_sequence_ranking_preserves_aliases_and_excludes_unscored():
 rows=[dict(protein_id='b',sequence_sha256='h2',association_score='.8',status='OK'),dict(protein_id='a2',sequence_sha256='h1',association_score='.8',status='OK'),dict(protein_id='a1',sequence_sha256='h1',association_score='.8',status='OK'),dict(protein_id='bad',sequence_sha256='h3',association_score='',status='INVALID_SEQUENCE')]
 ordered,invalid=screen.select_unique(rows)
 assert [x['sequence_sha256'] for x in ordered]==['h1','h2']
 assert ordered[0]['protein_ids']=='a1;a2' and ordered[0]['rank']==1 and len(invalid)==1

def test_same_sequence_cannot_receive_two_different_scores():
 import pytest
 rows=[dict(protein_id='a',sequence_sha256='h',association_score='.2',status='OK'),dict(protein_id='b',sequence_sha256='h',association_score='.8',status='OK')]
 with pytest.raises(ValueError):screen.select_unique(rows)
