import os,pytest
from molecular_jigsaw.causal import load_library,query
from molecular_jigsaw.probability_tree import MODELS,evaluate
from molecular_jigsaw.probability_materials import export

def test_materials(tmp_path):
    export('quality_control',tmp_path)
    assert len(list((tmp_path/'teacher/stl').glob('*.stl')))==8
    assert (tmp_path/'student/worksheet.html').exists()

@pytest.mark.skipif(not os.getenv('MOLJ_PTREE_LIBRARY'),reason='External reference library not supplied')
def test_reference():
    lib=load_library(os.environ['MOLJ_PTREE_LIBRARY'])
    for name,(tree,ref,_) in MODELS.items():
        assert query(lib,name)==pytest.approx({k:float(v) for k,v in evaluate(tree,ref).items()})
    assert query(lib,'quality_control','misfolding=yes')['Aggregated']==pytest.approx(.08)
    assert query(lib,'grb2',intervene='phosphorylation=no')['Recruited']==0
    assert query(lib,'grb2','outcome=Recruited','phosphorylation=no',True)['Recruited']==0
