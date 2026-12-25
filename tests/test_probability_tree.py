from fractions import Fraction as F
import pytest
from molecular_jigsaw.probability_tree import MODELS,evaluate,shapley,report
@pytest.mark.parametrize('name',MODELS)
def test_conservation(name):
 t,r,a=MODELS[name]; x,y=evaluate(t,r),evaluate(t,a); p=shapley(t,r,a)
 assert sum(x.values())==sum(y.values())==1
 assert all(sum(row.values())==0 for row in p.values())
 assert all(sum(row[k] for row in p.values())==y[k]-x[k] for k in x)
def test_quality():
 r=report('quality_control'); assert r['reference']['Aggregated']==F('0.024'); assert r['alternative']['Aggregated']==F('0.336')
def test_grb2():
 r=report('grb2'); assert r['reference']['Recruited']==F('0.48'); assert r['alternative']['Recruited']==0
 def_unused=0
def test_invalid():
 with pytest.raises(ValueError): report('grb2',{'binding':2})
