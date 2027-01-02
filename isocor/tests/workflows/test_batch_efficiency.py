"""Numerical and file-processing regression tests for repeated corrections.

The acceleration must not alter the forward model, constrained objective,
identifiability test, or the interpretation of missing and invalid areas.
"""
from copy import copy
from types import SimpleNamespace
import csv
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import linprog as reference_linprog, nnls

from isocor import MetaboliteCorrectorFactory, GeneralizedMetaboliteCorrector
from isocor.numerics.least_squares import PreparedLeastSquares, direct_solution
from isocor.correctors import composition as gc
from isocor.numerics import identifiability as ident
from isocor.acquisition.correction_method import annotations, _build_annotations
from isocor.ui.isocordb import EnvComputing, legacy_results_frame


@pytest.mark.parametrize("A", [
    [[.9, 0, 0], [.1, .9, 0], [0, .1, 1]],
    [[1, .1, 0], [0, .9, .1], [0, 0, .9]],
    [[.9, .1, .02], [.09, .8, .03], [.01, .1, .95]],
    [[.8, .1, .05], [.1, .7, .05], [.05, .1, .8], [.05, .1, .1]],
])
@pytest.mark.parametrize("scale", [1e-200, 1e-6, 1., 1e8, 1e200])
def test_direct_interior_solution(A, scale):
    """The analytically specified population is recovered at every intensity scale."""
    A = np.array(A)
    expected = np.array([.15, .55, .30])
    prepared = PreparedLeastSquares(A)
    actual = prepared.solve((A @ expected)*scale)
    assert actual is not None
    np.testing.assert_allclose(actual/scale, expected, rtol=2e-13, atol=1e-15)


def test_overdetermined_interior_noisy_data():
    A = np.array([[.9, .1], [.2, .8], [.4, .4]])
    x = np.array([.35, .65])
    # Noise orthogonal to the columns does not change the LS solution.
    noise = np.cross(A[:,0], A[:,1]) * .015
    y = A @ x + noise
    np.testing.assert_allclose(PreparedLeastSquares(A).solve(y), x, rtol=1e-13)
    np.testing.assert_allclose(nnls(A, y)[0], x, rtol=1e-13)


@pytest.mark.parametrize("A,y", [
    ([[1., 0.], [1., 0.]], [1., 1.]),  # rank deficient
    ([[1., 1e-6], [0., 1e-6]], [1., 1.]),  # poorly conditioned
    ([[1., 1.]], [1.]),  # underdetermined
    ([[1., .3], [0., 1.]], [0., 1.]),  # negative unconstrained component
    ([[1., 0.], [0., 1.]], [0., 1.]),  # active constraint
    ([[1., 0.], [0., 1.]], [1e-16, 1.]),  # too close to the constraint
    ([[1., 0.], [0., 1.]], [0., 0.]),
    ([[1., 0.], [0., 1.]], [np.nan, 1.]),
    ([[1., 0.], [0., 1.]], [np.inf, 1.]),
    ([[1., 0.], [0., 1.]], [-1., 1.]),
])
def test_direct_solution_defers_to_constrained_solver(A, y):
    assert PreparedLeastSquares(A).solve(y) is None


def test_factorization_invalidated_by_matrix_changes():
    A = np.array([[.9,.1],[.1,.9]])
    x = np.array([.4,.6])
    owner = SimpleNamespace()
    np.testing.assert_allclose(direct_solution(owner,A,A@x),x)
    first = owner._prepared_least_squares
    np.testing.assert_allclose(direct_solution(owner,A.copy(),A@x),x)
    assert owner._prepared_least_squares is first
    A[0,0] = .8
    np.testing.assert_allclose(direct_solution(owner,A,A@x),x)
    assert owner._prepared_least_squares is not first
    A[:] = .5
    assert direct_solution(owner,A,A@x) is None


@pytest.mark.parametrize("resolution", [None, 1e5])
@pytest.mark.parametrize("natural", [True, False])
def test_single_tracer_interior_uses_direct_solution(resolution,natural,monkeypatch):
    opts = dict(tracer_purity=[.03,.97],correct_NA_tracer=natural)
    if resolution:
        opts.update(resolution=resolution,mz_of_resolution=200,charge=1)
    c = MetaboliteCorrectorFactory("C4H8O2","13C",**opts)
    population = np.array([.1,.2,.3,.25,.15])
    y = c.correction_matrix @ population
    def forbidden(*args):
        pytest.fail("A safely interior solution should not need NNLS")
    monkeypatch.setattr(c,"_correct_with_nnls",forbidden)
    areas, fractions, residual, enrichment = c.correct(y)
    np.testing.assert_allclose(areas,population,rtol=1e-12)
    np.testing.assert_allclose(fractions,population,rtol=1e-12)
    np.testing.assert_allclose(residual,0,atol=1e-14)
    assert enrichment == pytest.approx(population@np.arange(5)/4,abs=1e-14)


def test_single_tracer_negative_unconstrained_uses_constrained_solver(monkeypatch):
    c = MetaboliteCorrectorFactory("C3","13C",correct_NA_tracer=True)
    y = np.array([.3,0.,.5,.2])
    expected = c._correct_with_nnls(y)
    calls = []
    original = c._correct_with_nnls
    def solve(v):
        calls.append(True)
        return original(v)
    monkeypatch.setattr(c,"_correct_with_nnls",solve)
    actual = c.correct(y)
    assert calls == [True]
    for v,w in zip(actual,expected):
        np.testing.assert_array_equal(v,w)


def dense_minimum(c, A, b):
    """Independent form of the original LP sequence, with dense constraints."""
    options = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}

    def accepted(result, margin):
        # Independently verify the returned primal point before using its
        # objective as the reference bound.
        if not result.success or not np.isfinite(result.fun):
            return False
        return (np.all(np.isfinite(result.x)) and min(result.x) >= -1e-10
                and max(abs(A @ result.x - b)) <= margin + 2e-10
                and abs(result.fun - c @ result.x) <= 1e-10 * max(1., abs(result.fun)))

    lp = reference_linprog(c,A_eq=A,b_eq=b,method="highs",options=options)
    if accepted(lp,0.):
        return lp.fun, "computed"
    for margin in (1e-9,1e-8,1e-7,1e-6):
        lp = reference_linprog(c,A_ub=np.vstack([A,-A]),b_ub=np.r_[b+margin,margin-b],
                               method="highs",options=options)
        if accepted(lp,margin):
            return lp.fun, "relaxed"
    return None, "conservative"


@pytest.mark.parametrize("p", [.01,.37,.9])
def test_bounds_duplicate_cache_and_sample_specific_constraints(p,monkeypatch):
    A = np.array([[1.,1.,1.,1.],[1.,1.,0.,0.]])
    b = np.array([1.,p])
    calls = []
    def track(*args,**kwargs):
        calls.append(True)
        return reference_linprog(*args,**kwargs)
    monkeypatch.setattr(ident,"linprog",track)
    lp = gc.PreparedBounds(A,b)
    for sign, value in [(1., 0.),(-1., -p)]:
        c = np.array([sign,0.,0.,0.])
        for _ in range(3):
            actual = lp.minimum(c,details=True)
            assert actual[1]=="computed"
            assert actual[0]==pytest.approx(value,abs=1e-13)
            assert actual==dense_minimum(c,A,b)
    assert len(calls)==2
    # Similar but different objective vectors must not share a result.
    lp.minimum(np.array([1.,0.,1e-11,0.]))
    assert len(calls)==3
    another = gc.PreparedBounds(A,np.array([1.,1-p]))
    assert another.minimum(np.array([-1.,0.,0.,0.]))==pytest.approx(-(1-p))
    assert len(calls)==4


@pytest.mark.parametrize("error", [2e-8, 2e-5])
def test_bounds_relaxation_and_conservative_fallback(error):
    # Contradictory constraints exercise the original relaxation sequence.
    A=np.array([[1.,1.],[1.,1.]])
    b=np.array([1.,1.+error])
    c=np.array([1.,0.])
    expected=dense_minimum(c,A,b)
    assert gc.PreparedBounds(A,b).minimum(c,details=True)==expected


def make_model(kind):
    tracers={"13C":{"purity":[.02,.98],"natural":True},
             "15N":{"purity":[.03,.97],"natural":True}}
    settings=dict(charge=1,resolution=1e6,model="constant",reference=200)
    if kind=="high":
        return GeneralizedMetaboliteCorrector("C3H6N2O",tracers,precursor=settings),False
    if kind=="nominal":
        return GeneralizedMetaboliteCorrector("C3H6N2O",tracers),False
    return GeneralizedMetaboliteCorrector("C4H8N2O",tracers,
        fragments={"F1":{"formula":"C2H4N","atoms":"C1-2,N1"},
                   "F2":{"formula":"C2H4N","atoms":"C3-4,N2"}}),kind=="selected"


def compare_nested(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a: compare_nested(a[k],b[k])
    elif isinstance(a,(list,tuple)):
        assert len(a)==len(b)
        for v,w in zip(a,b): compare_nested(v,w)
    elif isinstance(a,(float,np.floating)):
        assert a==pytest.approx(b,rel=2e-8,abs=2e-9)
    else:
        assert a==b


@pytest.mark.parametrize("kind", ["high","nominal","selected","all"])
@pytest.mark.parametrize("noise", [0.,.001])
def test_complete_results_against_existing_constrained_fit_and_dense_lp(kind,noise,monkeypatch):
    """Compare every numerical output and status, including incomplete channels."""
    e,selected=make_model(kind)
    rows=list(e.template(selected))
    A=e.matrix(rows)
    rng=np.random.default_rng(128)
    x=rng.random(A.shape[1])+0.1
    x/=x.sum()
    y=A@x
    y *= 1 + noise*rng.standard_normal(len(y))
    first=[dict(r,area=float(v)) for r,v in zip(rows,y)]
    second=[dict(r,area=float(v),response=1.03) for r,v in zip(rows,y*(1.01+.03*rng.random(len(y))))]
    # Missing channels have no constraint; a zero is an observed area.
    if len(second)>3:
        second[1]["area"]=""
        second.reverse()
    actual=[e.correct(r,bounds=True) for r in (first,second)]
    class DenseBounds:
        def __init__(self,A,b,feasible=None):
            self.A,self.b=A,b
        def minimum(self,c,details=False):
            value,quality=dense_minimum(c,self.A,self.b)
            return (value,quality) if details else value
    monkeypatch.setattr(gc,"PreparedBounds",DenseBounds)
    monkeypatch.setattr(gc,"direct_solution",lambda *a: None)
    reference,_=make_model(kind)
    expected=[reference.correct(r,bounds=True) for r in (first,second)]
    for a,b in zip(actual,expected):
        compare_nested(a,b)


def test_quantity_and_inchi_cache_invalidated_and_protected():
    e,_=make_model("selected")
    cached=list(e.quantities())
    cached[0][1][:]=99
    expected=list(e._iter_quantities())
    for (n,v),(m,w) in zip(e.quantities(),expected):
        assert n==m
        np.testing.assert_array_equal(v,w)
    other=copy(e)
    other.states=list(reversed(other.states))
    for (n,v),(m,w) in zip(other.quantities(),other._iter_quantities()):
        assert n==m
        np.testing.assert_array_equal(v,w)
    x=np.arange(1,len(other.states)+1,dtype=float);x/=x.sum()
    actual=list(other._conditionals(x))
    for name,value,vector,den in actual:
        assert np.isfinite(value) and np.isfinite(vector).all()
        assert den@x>0
    inchis={None:"Parent","F1":"Fragment1","F2":"Fragment2"}
    labels=annotations(e,inchis)
    labels[next(iter(labels))]["isotopic_inchi"]="changed"
    assert annotations(e,inchis)==_build_annotations(e,inchis)
    inchis["F2"]="Different InChI"
    assert annotations(e,inchis)==_build_annotations(e,inchis)
    assert annotations(other,inchis)==_build_annotations(other,inchis)


def test_absolute_diagnostics_cache_does_not_expose_mutable_values():
    e,_=make_model("high")
    A=e.matrix(list(e.template(False)))
    basis,diagnostic=e._absolute_space(A)
    diagnostic["singular_values"][0]=123
    _,again=e._absolute_space(A)
    assert again["singular_values"][0]!=123
    A[:,1]=A[:,0]
    _,actual=e._absolute_space(A)
    _,expected=gc.space(A)
    compare_nested(actual,expected)


@pytest.mark.parametrize("useformula",[False,True])
def test_group_index_matches_original_sorted_iteration(tmp_path,useformula):
    path=tmp_path/"measurements.tsv"
    rows=[]
    for metabolite in ("B","A","C"):
        for sample in ("S3","S1","S2"):
            for i in (2,0,1):
                rows.append(dict(sample=sample,metabolite=metabolite,derivative="",
                                 resolution=100000 if sample!="S2" else 200000,
                                 isotopologue=str(i),area=str(i+1)))
    rows[3]["area"]="bad"
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,rows[0].keys(),delimiter="\t")
        writer.writeheader();writer.writerows(rows)
    env=EnvComputing();env.registerDatafile(path,useformula)
    from isocor.acquisition.measurements import area_vector,isotopologue_index
    for label in env.getLabelsList(useformula):
        n=len(label);valid=[];errors=[]
        for key,frame in env._groupbyDatafile:
            if key[:n]!=label: continue
            raw=list(zip(frame.isotopologue,frame.area))
            try:
                pairs=sorted((isotopologue_index(i),v) for i,v in raw)
                valid.append([key[n],area_vector([v for _,v in pairs])])
            except ValueError as exc:
                errors.append((key[n],str(exc),raw))
        result,failed=env.getDataSerie(label,useformula)
        assert failed==errors
        assert [x[0] for x in result]==[x[0] for x in valid]
        for x,y in zip(result,valid): np.testing.assert_equal(x[1],y[1])
    env.registerDatafile(path,useformula)
    assert len(env._data_series_keys)==len(env.getLabelsList(useformula))


def test_batched_result_table_preserves_invalid_rows_and_order():
    names=['sample','metabolite','derivative','isotopologue','isotopic_inchi']
    columns=['area','corrected_area','isotopologue_fraction','residuum','mean_enrichment']
    indices=[('S2','B','','1.5',''),('S2','B','','2',''),('S1','A','',0,'id'),('S1','A','',1,'id')]
    values=[('bad',np.nan,np.nan,np.nan,np.nan),('2',np.nan,np.nan,np.nan,np.nan),
            (1.,.6,.6,0.,.4),(2.,.4,.4,0.,.4)]
    expected=pd.DataFrame()
    for i,v in zip(indices,values):
        expected=pd.concat((expected,pd.DataFrame([v],index=pd.MultiIndex.from_tuples([i],names=names),columns=columns)))
    actual=legacy_results_frame(indices,values)
    assert actual.to_csv(sep="\t")==expected.to_csv(sep="\t")


def test_exact_zero_bound_requires_a_feasible_witness(monkeypatch):
    A = np.array([[1.,1.,1.],[1.,0.,0.]])
    x = np.array([.4,.6,0.])
    b = A @ x
    calls=[]
    def track(*args,**kwargs):
        calls.append(True)
        return reference_linprog(*args,**kwargs)
    monkeypatch.setattr(ident,"linprog",track)
    c=np.array([0.,0.,1.])
    # The known feasible composition proves a zero lower bound.
    assert gc.PreparedBounds(A,b,feasible=x).minimum(c,details=True)==(0.,"computed")
    assert not calls
    assert gc.PreparedBounds(A,b,feasible=x).minimum(-c)==pytest.approx(-.6)
    assert len(calls)==1
    # A non-feasible witness must never justify skipping an optimization.
    assert gc.PreparedBounds(A,b,feasible=np.array([0.,1.,0.])).minimum(c)==0.
    assert len(calls)==2
    # A tiny positive contribution is not silently treated as zero.
    x=np.array([.4,.6-1e-14,1e-14])
    assert gc.PreparedBounds(A,A@x,feasible=x).minimum(c)==0.
    assert len(calls)==3


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("tracer_order", [["13C", "15N"], ["15N", "13C"]])
@pytest.mark.parametrize("large", [False, True])
def test_transition_and_conditional_weights_against_enumeration(reverse, tracer_order, large):
    """Compare every reported coefficient with explicit state-count enumeration."""
    formula = "C20H35N4O8" if large else "C4H8N2O"
    fragments = ({"F": {"formula": "C10H18N2O4", "atoms": "C1-10,N1-2"}}
                 if large else {"F": {"formula": "C2H4N", "atoms": "C1-2,N1"},
                                "G": {"formula": "C2H4N", "atoms": "C2-3,N2"}})
    e = GeneralizedMetaboliteCorrector(formula, {t: {} for t in tracer_order},
                                       fragments=fragments)
    if reverse:
        e.states = list(reversed(e.states))

    def label(counts):
        return ",".join("%s=%d" % (t, n) for t, n in zip(tracer_order, counts))

    def count(state, fragment):
        return tuple(sum(n for n, (el, members) in zip(state, e.blocks)
                         if el == t.lstrip("0123456789")
                         and (fragment is None or fragment in members))
                     for t in tracer_order)

    actual = dict(e.quantities())
    conditionals = {name: (num, den) for name, num, den in e._conditional_masks()}
    names = []
    for fragment in fragments:
        parents = [count(s, None) for s in e.states]
        products = [count(s, fragment) for s in e.states]
        pairs = list(zip(parents, products))
        for a, b in sorted(set(pairs)):
            numerator = np.array([int(p == (a, b)) for p in pairs])
            denominator = np.array([int(p == a) for p in parents])
            name = "transition/" + fragment + "/" + label(a) + " -> " + label(b)
            names.append(name)
            np.testing.assert_array_equal(actual[name], numerator)
            num, den = conditionals[f"conditional/{fragment}/{b} given {a}"]
            np.testing.assert_array_equal(num, numerator)
            np.testing.assert_array_equal(den, denominator)
    assert names == [name for name in actual if name.startswith("transition/")]


def test_repeated_channels_preserve_validation(monkeypatch):
    """Each distinct stage/channel is validated, including invalid regions."""
    from isocor.correctors import generalized
    settings = dict(charge=1, resolution=1e6, model="constant", reference=200)
    model = GeneralizedMetaboliteCorrector(
        "C3H6N2O", {"13C": {}, "15N": {}}, precursor=settings,
        fragments={"F": dict(formula="C2H4N", atoms="C1-2,N1", **settings)})
    rows = list(model.template(True))
    calls = []
    original = generalized.response

    def track(label, mass, nominal, spec):
        calls.append((label, id(spec)))
        return original(label, mass, nominal, spec)

    monkeypatch.setattr(generalized, "response", track)
    model._validate_channels(rows + rows)
    expected = {(r["precursor"], id(model.q)) for r in rows}
    expected.update((r["product"], id(model.fragments[r["fragment"]])) for r in rows)
    assert set(calls) == expected
    assert len(calls) == len(expected)
    with pytest.raises(ValueError, match="Unknown transmission profile"):
        model._validate_channels(rows + [dict(rows[-1], product="~missing")])
    with pytest.raises(ValueError, match="Overlapping @ regions"):
        label = "@" + repr(float(rows[0]["product"][1:]) + 1e-8)
        model._validate_channels(rows + [dict(rows[0], product=label)])
