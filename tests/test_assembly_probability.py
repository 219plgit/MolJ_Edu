import os
from collections import defaultdict
from fractions import Fraction as F
import pytest
from molecular_jigsaw.assembly_probability import AssemblyTree, attribution, MODES, INCOMPLETE
from molecular_jigsaw.assembly_probability_materials import export
from molecular_jigsaw.model import EduModel, Piece
from molecular_jigsaw.causal import load_library

PAIR=("SNAP25","Synaptophysin")
@pytest.fixture
def model(): return EduModel.builtin("vamp2")

@pytest.mark.parametrize("mode",MODES)
def test_paths_match_exact_engine(model,mode):
    t=AssemblyTree(model,PAIR,mode)
    paths=t.paths()
    assert len(paths)==t.g["total"]==252 and len(t.g["states"])==40
    assert len({path for path,_,_ in paths})==252
    counts=defaultdict(F)
    for path,p,o in paths: counts[o]+=p
    assert all(t.distribution()[o]==counts[o] for o in t.outcomes)
    assert sum(counts.values())==1
    if mode=="complete": assert {p for _,p,_ in paths}=={F(1,252)}

def test_different_measures(model):
    a=AssemblyTree(model,PAIR)
    b=AssemblyTree(model,PAIR,"complete")
    assert a.distribution()[a.outcomes[0]]==F(1,2)
    assert b.distribution()[b.outcomes[0]]==F(5,6)
    assert a.report()["first_event"]["SNAP25"]==F(1,3)
    assert b.report()["first_event"]["SNAP25"]==F(5,7)

def test_shapley_and_block(model):
    changes={"SNAP25":"2","Synaptophysin":"1/2"}
    data=attribution(model,PAIR,changes)
    o=list(data["reference"])[0]
    assert data["alternative"][o]==F(4,5)
    assert all(v[o]==F(3,20) for v in data["shapley"].values())
    for name,v in data["shapley"].items(): assert sum(v.values())==0
    for o in data["reference"]: assert sum(v[o] for v in data["shapley"].values())==data["alternative"][o]-data["reference"][o]
    assert AssemblyTree(model,PAIR,weights={"SNAP25":0}).distribution()[INCOMPLETE]==1

def test_genuine_dead_end():
    # A and B compete; either arrival prevents completion.
    m=EduModel("competition",[Piece(n) for n in "RAB"],[("R","A"),("R","B")],competitions=[("A","B")],nucleus="R")
    assert AssemblyTree(m,("A","B")).distribution()[INCOMPLETE]==1
    with pytest.raises(ValueError,match="No complete paths"): AssemblyTree(m,("A","B"),"complete")

def test_bad_inputs(model):
    with pytest.raises(ValueError): AssemblyTree(model,PAIR,weights={"SNAP25":-1})
    with pytest.raises(ValueError): AssemblyTree(model,PAIR,"complete",{"SNAP25":2})
    with pytest.raises(ValueError): AssemblyTree(model,("VAMP2","SNAP25"))
    with pytest.raises(ValueError,match="exceeds"): AssemblyTree(model,PAIR).paths(1)

def test_pack(model,tmp_path):
    export(model,PAIR,tmp_path)
    assert len(list((tmp_path/"teacher/stl").glob("*.stl")))==9
    assert (tmp_path/"teacher/first_events.pdf").exists()
    assert (tmp_path/"teacher/paths_complete.csv").exists()
    assert "252" not in (tmp_path/"student/activity.txt").read_text()

@pytest.mark.skipif(not os.getenv("MOLJ_PTREE_LIBRARY"),reason="External reference library not supplied")
@pytest.mark.parametrize("mode",MODES)
def test_reference(model,mode):
    t=AssemblyTree(model,PAIR,mode)
    lib=load_library(os.environ["MOLJ_PTREE_LIBRARY"])
    pt=t.genewein(lib)
    for n,p in t.report()["first_event"].items():
        assert pt.prob(pt.prop("step1="+n))==pytest.approx(float(p))
        result=t.compare_library(lib,observe="step1="+n)
        assert result["query"]==pytest.approx({o:float(p) for o,p in t.distribution(first=n).items()})
    assert t.compare_library(lib,intervene="step1=SNAP25")["query"][t.outcomes[0]]==1
    assert t.compare_library(lib,"step1=SNCA","step1=SNAP25",True)["query"][t.outcomes[0]]==1
    with pytest.raises(ValueError): t.compare_library(lib,intervene="step1=Complexin")
