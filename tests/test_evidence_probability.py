import os
import math
from pathlib import Path
import pytest
from molecular_jigsaw.evidence_probability import DirichletMixture, EvidenceModel, read_observations,run,write_report, Observation
from molecular_jigsaw.model import EduModel
from molecular_jigsaw.causal import load_library

CSV=Path(__file__).resolve().parents[1]/"examples/evidence/vamp2_measurements.csv"
COND="Matched VAMP2 teaching assay"
PAIR=("SNAP25","Synaptophysin")

def test_dirichlet_perfect_labels():
    d=DirichletMixture(1,("a","b","c"),{"a":[(60,1)],"b":[(20,1)],"c":[(20,1)]})
    assert d.mean==pytest.approx((61/103,21/103,21/103),abs=1e-12)

def test_single_noisy_binary_observation_analytic():
    # uniform prior; likelihood 0.2+0.6*p. Integral = .5; first moment = .3.
    d=DirichletMixture(1,("a","b"),{"a":[(1,.8)]})
    assert d.mean==pytest.approx((.6,.4),abs=1e-12)
    d=DirichletMixture(1,("a","b"),{"a":[(25,.5)]})
    assert d.mean==pytest.approx((.5,.5),abs=1e-12)

def test_calibrated_posterior_against_independent_quadrature():
    # Integrate a nontrivial binary likelihood over p using a midpoint grid.
    d=DirichletMixture(1,("a","b"),{"a":[(5,.8),(2,1)],"b":[(3,.8)]})
    grid=[(i+.5)/20000 for i in range(20000)]
    w=[(.2+.6*p)**5*(.8-.6*p)**3*p**2 for p in grid]
    q=sum(p*v for p,v in zip(grid,w))/sum(w)
    assert d.mean[0]==pytest.approx(q,abs=1e-7)

@pytest.fixture
def model(): return EduModel.builtin("vamp2")

def test_vamp2_demo(model,tmp_path):
    r=run(model,PAIR,CSV,COND,draws=400,seed=17)
    key=r["pair"][0]+" before "+r["pair"][1]
    assert r["complete_orders"]==252
    assert r["reference"]["outcomes"][key]==pytest.approx(.5)
    assert r["source_only"]["A"]["outcomes"][key]==pytest.approx(71.5/103)
    assert r["source_only"]["B"]["outcomes"][key]==pytest.approx(.260648082214,abs=1e-10)
    assert r["pooled"]["outcomes"][key]==pytest.approx(.608202136147,abs=1e-10)
    for s in [r["reference"],r["pooled"],*r["source_only"].values()]:
        assert sum(s["outcomes"].values())==pytest.approx(1)
        assert all(sum(x["next_event"].values())==pytest.approx(1) for x in s["transitions"])
        for lo,hi in s["credible_95"].values(): assert 0<=lo<=hi<=1.000000000001
    for o,v in r["pooled"]["outcomes"].items():
        assert sum(r["shapley"][s][o] for s in r["shapley"])==pytest.approx(v-r["reference"]["outcomes"][o],abs=1e-12)
    for src,vs in r["shapley"].items(): assert sum(vs.values())==pytest.approx(0,abs=1e-12)
    assert r["nonoverlap_flags"]; assert r["data_kind"]=="simulated"
    write_report(r,tmp_path)
    assert all((tmp_path/f).exists() for f in ("evidence_report.json","evidence_report.html","evidence_comparison.pdf"))

def test_reproducibility_and_prior(model):
    a=run(model,PAIR,CSV,COND,unmeasured="prior",draws=200,seed=29)
    b=run(model,PAIR,CSV,COND,unmeasured="prior",draws=200,seed=29)
    assert a==b
    lo,hi=a["reference"]["credible_95"]["SNAP25 before Synaptophysin"]
    assert lo<.5<hi

def test_invalid_rows_and_conditions(model):
    rows=read_observations(CSV,COND)
    with pytest.raises(ValueError,match="condition"): read_observations(CSV,"wrong")
    with pytest.raises(ValueError,match="every legal event"): EvidenceModel(model,PAIR,rows[:-1])
    from dataclasses import replace
    with pytest.raises(ValueError,match="conditions"): EvidenceModel(model,PAIR,[replace(rows[0],condition="different"),*rows[1:]])
    with pytest.raises(ValueError,match="metadata"): EvidenceModel(model,PAIR,[replace(rows[0],technique="wrong"),*rows[1:]])
    with pytest.raises(ValueError,match="unreachable|Unreachable"): EvidenceModel(model,PAIR,[replace(rows[0],state=("SNAP25",)),*rows[1:]])
    with pytest.raises(ValueError,match="accuracy"): EvidenceModel(model,PAIR,[replace(r,accuracy=.1) if r.source=="B" else r for r in rows])

@pytest.mark.skipif(not os.getenv("MOLJ_PTREE_LIBRARY"),reason="optional reference library")
def test_genewein(model):
    lib=load_library(os.environ["MOLJ_PTREE_LIBRARY"])
    r=run(model,PAIR,CSV,COND,draws=200,library=lib)
    assert r["library_comparison"]["reference_matches_exact"]
    for o,v in r["pooled"]["outcomes"].items():
        assert r["library_comparison"]["baseline"][o]==pytest.approx(v)
