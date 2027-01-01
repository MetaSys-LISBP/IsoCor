"""Regression tests for the specialized matrix evaluation.

The direct evaluator predates these algorithms and enumerates every isotope
cluster and transition without using the optimized kernels. It is an
independent numerical reference on small ions. Larger fixtures below have
analytical answers and exercise previously prohibitive calculations.
"""
import math
from copy import copy
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import binom

from isocor import GeneralizedMetaboliteCorrector, correct_file
from isocor.correctors.generalized_matrix import MatrixBuilder, MatrixCache
from isocor.numerics.isotope_clusters import Peaks


def label(name, precursor, product, response=1):
    return dict(fragment=name, precursor=precursor, product=product, response=response)


def detector(mz, charge=1):
    return dict(mz=mz, charge=charge, resolution=1e6, model="constant", reference=200)


def compare(e, rows):
    actual = e.matrix(rows)
    expected = e._matrix_reference(rows)
    np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=2e-14)
    # Structural zeros determine whether a measured channel is impossible.
    np.testing.assert_array_equal(actual == 0, expected == 0)


@pytest.mark.parametrize("natural", [False, True])
@pytest.mark.parametrize("purity", [1., .94])
@pytest.mark.parametrize("q_mode,p_mode", [
    ("all","nominal"), ("all","exact"), ("nominal","nominal"),
    ("nominal","exact"), ("exact","nominal"), ("exact","exact"),
    ("exact","all"), ("nominal","all"), ("all","all"),
])
def test_specialized_reference(natural, purity, q_mode, p_mode):
    """Two tracer elements, non-tracer oxygen, independent product/loss and charges."""
    tracers={t:dict(natural=natural,purity=[1-purity,purity]) for t in ("13C","15N")}
    e=GeneralizedMetaboliteCorrector("C3H2N2O",tracers, precursor=detector(90,2),
         fragments={"F":dict(formula="C2HN",atoms="C1-2,N1",**detector(35,-1))})
    def channels(mode,f=None):
        if mode=="all":return ["all"]
        if mode=="nominal":return ["M+"+str(i) for i in range(6 if f is None else 4)]
        return e.targets(f)
    qs,ps=channels(q_mode),channels(p_mode,"F")
    rows=[label("F",q,p,1+0.05*i) for i,(q,p) in enumerate(
        (q,p) for q in qs for p in ps)]
    compare(e,rows)


@pytest.mark.parametrize("selected",[False,True])
@pytest.mark.parametrize("high",[False,True])
@pytest.mark.parametrize("tracer",["18O","34S"])
def test_multistable_tracer_and_derivative(selected,high,tracer):
    """Multi-isotope tracer purity, derivative atoms and nonconsecutive nominal shifts."""
    cfg={"18O":dict(purity=[.05,.05,.90],natural=True),
         "34S":dict(purity=[.01,.02,.96,0.,.01],natural=True)}
    spec=detector(120) if high else {}
    frag=detector(50) if high else {}
    e=GeneralizedMetaboliteCorrector("C2O2S2",{tracer:cfg[tracer]},derivative="H2O",
            precursor=spec, fragments={"F":dict(formula="COS",derivative="H",**frag)})
    compare(e,list(e.template(selected)))


@pytest.mark.parametrize("kind",["interval","profile"])
@pytest.mark.parametrize("q_mode",["nominal","exact"])
def test_overlapping_windows_and_profiles(kind,q_mode):
    """Overlapping explicit windows are valid: a peak may contribute to several rows."""
    q=detector(100,2)
    f=detector(40,-1)
    if kind=="profile":
        q["profiles"]={"a":[[99.99,.1],[100.1,1.],[101.7,.3],[104.,0.]]}
        f["profiles"]={"b":[[39.9,0.],[40.1,.7],[41.1,1.],[44.,.2]]}
        p_labels=["~b","39.9:44"]
        q_labels=["~a","100:103"] if q_mode=="exact" else ["M+0","M+2","M+4"]
    else:
        p_labels=["39.99:41.5","40.5:43","M+1"]
        q_labels=["99.99:101","100.4:103"] if q_mode=="exact" else ["M+0","M+2","M+4"]
    e=GeneralizedMetaboliteCorrector("C3N",{"13C":{"purity":[.03,.97]},"15N":{}},
            precursor=q, fragments={"F":dict(formula="C2",**f)})
    compare(e,[label("F",q,p) for q in q_labels for p in p_labels])


@pytest.mark.parametrize("charge",[1,-2,3])
def test_exact_window_boundary(charge):
    """The lower endpoint is included and the upper endpoint is excluded,
    including an exact isotope peak at the floating-point boundary."""
    e=GeneralizedMetaboliteCorrector("C2",{"13C":{"purity":[.03,.97]}},
                                  precursor=detector(100,charge))
    x=100+e.delta["C"]/e.mass_scale/abs(charge)
    rows=[label("MS","all",f"99:{x}"),
          label("MS","all",f"{x}:{np.nextafter(x,math.inf)}"),
          label("MS","all",f"{np.nextafter(x,math.inf)}:105"),
          label("MS","all",f"{np.nextafter(x,-math.inf)}:{x}")]
    compare(e,rows)


def test_overlapping_atom_maps():
    """State compression by fragment memberships preserves distinct columns."""
    e=GeneralizedMetaboliteCorrector("C4H2N2",{"13C":{"purity":[.01,.99]},"15N":{}},
        precursor=detector(100,2),
        fragments={"F1":dict(formula="C2HN",atoms="C1-2,N1",**detector(40)),
                   "F2":dict(formula="C2N",atoms="C2-3,N2",**detector(43,-1))})
    rows=[label("F1","M+2","M+1"), label("F2","M+2","M+1"),
          label("F1","100:103","40:43"), label("F2","all","43:44"),
          label("F2","100:102","M+1"), label("F1","M+2","40:42")]
    compare(e,rows)


def test_positive_range_sum_does_not_cancel_tail():
    """Interior and tail peaks far below machine epsilon remain positive."""
    peaks=Peaks([0,1,2,3,4],[0,1,2,3,4],[.5,1e-80,.5,1e-60,1e-100])
    np.testing.assert_allclose(
        peaks.ranges((np.array([1,3,4,0,9]),np.array([1,3,4,2,10]))),
        [1e-80,1e-60,1e-100,1.,0.],rtol=1e-14,atol=0.)


def test_very_small_exact_transition():
    e=GeneralizedMetaboliteCorrector("C20",{"13C":{"natural":False,"purity":[1e-5,1-1e-5]}},
        precursor=detector(250),fragments={"F":dict(formula="C10",**detector(120))})
    row=label("F","249.999:250.001","119.999:120.001")
    a=e.matrix([row]); j=e.states.index((10,10))
    assert a[0,j]>0
    assert a[0,j]==pytest.approx((1e-5)**20,rel=1e-12,abs=0)


@pytest.mark.parametrize("high",[False,True])
def test_large_intact_analytical(high):
    """Previously oversized exact cluster; M0 has an analytical probability
    because only the lightest isotope of each atom can reach this window."""
    formula="C30H50N4O10"
    e=GeneralizedMetaboliteCorrector(formula,
        {"13C":{"natural":True,"purity":[.01,.99]},
         "15N":{"natural":True,"purity":[.02,.98]}},
        precursor=detector(626) if high else {})
    rows=list(e.template())
    A=e.matrix(rows)
    # No heavy contribution is possible at M0 for this resolution and formula.
    background=e.nat["H"][0]**50*e.nat["O"][0]**10
    expected=[background*.01**c*e.nat["C"][0]**(30-c)*
              .02**n*e.nat["N"][0]**(4-n) for c,n in e.states]
    np.testing.assert_allclose(A[0],expected,atol=0,rtol=1e-12)
    assert np.isfinite(A).all()


def test_large_nominal_selected_analytical():
    """C30N4, two tracers and 2,304 columns: independently evaluate
    a transition using binomial distributions of retained and lost counts."""
    e=GeneralizedMetaboliteCorrector("C30N4",
        {"13C":{"natural":False,"purity":[.01,.99]},
         "15N":{"natural":False,"purity":[.02,.98]}},
        fragments={"F":{"formula":"C15N2","atoms":"C1-15,N1-2"}})
    rows=list(e.template(True)); A=e.matrix(rows)
    idx=next(i for i,r in enumerate(rows)
             if r["precursor"]=="M+15" and r["product"]=="M+7")
    # Each block consists of intended tracer atoms or deterministic light
    # atoms. For q=15 and p=7, the loss must contain exactly 8 heavy atoms.
    for j in np.linspace(0,len(e.states)-1,37,dtype=int):
        s=e.states[j]; c,n=e.counts(s,"F")
        C,N=e.counts(s); cl,nl=C-c,N-n
        def prob(k,c,n):
            return sum(binom.pmf(a,c,.99)*binom.pmf(k-a,n,.98)
                       for a in range(c+1))
        assert A[idx,j]==pytest.approx(prob(7,c,n)*prob(8,cl,nl),abs=1e-14)
    assert A.shape==(630,2304)


def test_large_exact_selected_subset():
    """Large high-resolution measured channel subset, below the dense limit.
    The fully labelled precursor gives a fully labelled half fragment with
    a probability computed directly from the independent tracer purities."""
    e=GeneralizedMetaboliteCorrector("C30H50N4O10",
        {"13C":{"natural":False,"purity":[.01,.99]},
         "15N":{"natural":False,"purity":[.02,.98]}},
        precursor=dict(mz=626,charge=1,resolution=1e11,model="constant",reference=200),
        fragments={"F":dict(formula="C15H25N2O5",atoms="C1-15,N1-2",
                            mz=313,charge=1,resolution=1e11,model="constant",reference=200)})
    q=e.targets()[-1]; p=e.targets("F")[-1]
    row=label("F",q,p); A=e.matrix([row])
    j=e.states.index(tuple(max(s[i] for s in e.states) for i in range(len(e.blocks))))
    expected=.99**30*.98**4*e.nat["H"][0]**50*e.nat["O"][0]**10
    assert A[0,j]==pytest.approx(expected,rel=1e-11,abs=0)


def test_cache_areas_and_returned_matrix(monkeypatch):
    e=GeneralizedMetaboliteCorrector("C3",{"13C":{}})
    rows=list(e.template()); calls=[]
    original=MatrixBuilder.build
    def counted(self,rows):
        calls.append(len(rows))
        return original(self,rows)
    monkeypatch.setattr(MatrixBuilder,"build",counted)
    a=e.matrix(rows); a[:]=99
    b=e.matrix([dict(r,area=10,sample="new") for r in rows])
    assert len(calls)==1 and np.max(b)<99
    # Response calibration and state order are matrix-dependent.
    assert e.matrix([dict(r,response=2) for r in rows])[0,0]==pytest.approx(b[0,0]*2)
    other=copy(e);other.states=list(reversed(other.states))
    np.testing.assert_allclose(other.matrix(rows),b[:,::-1])
    assert len(calls)==3


def test_cache_detector_change():
    e=GeneralizedMetaboliteCorrector("CN",{"13C":{}},precursor=detector(100))
    rows=[label("MS","all",e.targets()[1])]
    a=e.matrix(rows)
    e.fragments["MS"]["resolution"]=1000
    b=e.matrix(rows)
    np.testing.assert_allclose(b,e._matrix_reference(rows),atol=1e-14)
    assert np.max(np.abs(b-a))>0


def test_cache_method_batch(tmp_path,monkeypatch):
    method=tmp_path/"Method.dat"; method.write_text("name\tformula\tcharge\nX\tC2\t1\n")
    data=tmp_path/"Measurements.tsv"
    data.write_text("sample\tmetabolite\tisotopologue\tarea\n"+
                    "".join(f"S{s}\tX\t{i}\t{1+i+s}\n" for s in range(5) for i in range(3)))
    calls=[]; original=MatrixBuilder.build
    def counted(self,rows):
        calls.append(len(rows)); return original(self,rows)
    monkeypatch.setattr(MatrixBuilder,"build",counted)
    out=correct_file(data,tracers={"13C":{"natural":False}})
    assert len(out["X"])==5
    assert calls==[3]


def test_bounded_template_response(monkeypatch):
    import isocor.correctors.generalized as module
    e=GeneralizedMetaboliteCorrector("C3N",{"13C":{},"15N":{}},
             fragments={"F":{"formula":"C2"}})
    rows=list(e.template(True)); A=e.matrix(rows)
    monkeypatch.setattr(module,"MATRIX_ENTRIES",len(e.states)*2)
    with pytest.raises(ValueError,match="oversized"):
        e.matrix(rows)
    np.testing.assert_array_equal(e._template_response(rows),A.any(axis=1))
    pop=e.example_composition()
    np.testing.assert_allclose(e._template_response(rows,pop),A@pop,atol=1e-14)


def test_byte_bounded_cache():
    cache=MatrixCache(budget=80)
    for k in range(10):
        cache.put(k,np.ones((2,2)))
    assert cache.bytes<=80 and cache.get(0) is None
    assert cache.get(9) is not None


def test_large_exact_template_analytical():
    """Generate the complete theoretical list even when the candidate
    matrix exceeds the dense limit. Pure tracers and a C15N2 fragment
    give 48 independent retained and 48 independent lost counts."""
    e=GeneralizedMetaboliteCorrector("C30N4",
        {"13C":{"natural":False},"15N":{"natural":False}},
        precursor=detector(416),fragments={"F":dict(formula="C15N2",
                    atoms="C1-15,N1-2",**detector(208))})
    rows=list(e.template(True))
    assert len(rows)*len(e.states)>5000000
    support=e._template_response(rows)
    assert support.sum()==48*48
    areas=e._template_response(rows,e.example_composition())
    assert np.all(areas[~support]==0)
    assert areas.sum()==pytest.approx(1.,abs=1e-14)
    # Fully labelled precursor and product: all 34 sites labeled.
    assert areas[-1]==pytest.approx(2.**-34,abs=1e-20)


def test_support_keeps_subnormal_impurity():
    e=GeneralizedMetaboliteCorrector("O",
        {"18O":{"purity":[0.,np.nextafter(0.,1.),1.],"natural":False}})
    assert e._template_response([label("MS","all","M+1")])[0]


def test_arbitrary_template_population_chunked(monkeypatch):
    import isocor.correctors.generalized as module
    e=GeneralizedMetaboliteCorrector("C3N",{"13C":{},"15N":{}},
             fragments={"F":{"formula":"C2"}})
    rows=list(e.template(True)); A=e.matrix(rows)
    x=np.zeros(len(e.states));x[0]=1
    monkeypatch.setattr(module,"MATRIX_ENTRIES",len(e.states)*2)
    np.testing.assert_allclose(e._template_response(rows,x),A@x,atol=1e-14)
