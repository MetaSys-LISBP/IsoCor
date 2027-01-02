"""Analytical checks of numerical robustness, independent of solver tolerances."""
from types import SimpleNamespace
import numpy as np
import pytest

from isocor import MetaboliteCorrectorFactory, GeneralizedMetaboliteCorrector
from isocor.numerics import least_squares
from isocor.numerics import identifiability
from isocor.reports.quality_control import legacy_record


@pytest.mark.parametrize("scale", [1e-200, 1e-14, 1., 1e14, 1e200])
@pytest.mark.parametrize("resolution", [None, 1e6])
@pytest.mark.parametrize("truth", [[.3, 0., .7], [0., 1., 0.], [1., 0., 0.]])
def test_boundary_distribution_at_any_intensity_scale(scale, resolution, truth):
    """Pure tracer and no natural-abundance correction give the identity matrix."""
    options = dict(correct_NA_tracer=False)
    if resolution is not None:
        options.update(resolution=resolution, mz_of_resolution=200, charge=1)
    corrector = MetaboliteCorrectorFactory("C2", "13C", **options)
    areas, fractions, residual, enrichment = corrector.correct(np.array(truth) * scale)
    np.testing.assert_allclose(areas / scale, truth, atol=1e-14)
    np.testing.assert_allclose(fractions, truth, atol=1e-14)
    np.testing.assert_allclose(residual, 0., atol=1e-14)
    assert enrichment == pytest.approx((truth[1] + 2 * truth[2]) / 2)


@pytest.mark.parametrize("scale", [1e-14, 1., 1e14])
def test_inconsistent_peak_areas_constrained_analytical_solution(scale):
    """If the unconstrained solution is negative, the first fraction is zero.

    For y=(0,1), and A having columns (1,0) and (1/2,1/2),
    projection onto the second column gives x=(0,1).
    """
    c = MetaboliteCorrectorFactory("C", "13C", tracer_purity=[.5,.5])
    area, fraction, residual, enrichment = c.correct([0., scale])
    np.testing.assert_allclose(area / scale, [0., 1.], atol=1e-14)
    np.testing.assert_allclose(fraction, [0.,1.], atol=1e-14)
    np.testing.assert_allclose(residual, [-.5,.5], atol=1e-14)
    assert enrichment == pytest.approx(1.)


def test_solver_checks_invalid_nnls_result(monkeypatch):
    """An apparently successful but inaccurate active-set result is rejected."""
    A = np.array([[1., .5], [0., .5]])
    monkeypatch.setattr(least_squares, "nnls", lambda *a, **k: (np.ones(2), 0.))
    np.testing.assert_allclose(least_squares._nnls(A, np.array([0.,1.]), 200, check_optimality=True),
                               [0., 1.], atol=1e-13)


def test_solver_restores_bvls_active_bound(monkeypatch):
    """For y=(0,1), projection onto the second column gives x=(0,1).

    An active bound can contain a small positive roundoff error even though
    the gradient is positive there. Such a solution must not be rejected.
    """
    A = np.array([[1., .5], [0., .5]])
    monkeypatch.setattr(least_squares, "nnls", lambda *a, **k: (np.ones(2), 0.))
    monkeypatch.setattr(least_squares, "lsq_linear", lambda *a, **k:
                       SimpleNamespace(success=True, x=np.array([4e-16, 1.]),
                                       active_mask=np.array([-1, 0])))
    np.testing.assert_array_equal(
        least_squares._nnls(A, np.array([0., 1.]), 200, check_optimality=True),
        [0., 1.])


def test_solver_preserves_small_free_variable(monkeypatch):
    """A genuinely positive free component is not an active bound."""
    truth = np.array([4e-16, 1.])
    monkeypatch.setattr(least_squares, "lsq_linear", lambda *a, **k:
                       SimpleNamespace(success=True, x=truth.copy(),
                                       active_mask=np.array([0, 0])))
    np.testing.assert_array_equal(
        least_squares._nnls(np.eye(2), truth, 200, prefer_bvls=True, check_optimality=True),
        truth)


def test_solver_rejects_nonroundoff_active_bound(monkeypatch):
    """A materially inaccurate BVLS result must still fail the check."""
    A = np.array([[1., .5], [0., .5]])
    monkeypatch.setattr(least_squares, "lsq_linear", lambda *a, **k:
                       SimpleNamespace(success=True, x=np.array([.01, 1.]),
                                       active_mask=np.array([-1, 0])))
    with pytest.raises(least_squares.FitError):
        least_squares._nnls(A, np.array([0., 1.]), 200, prefer_bvls=True, check_optimality=True)


@pytest.mark.parametrize("formula,tracers,n", [
    ("C150", {"13C":{"natural":False}}, 150),
    ("N170", {"15N":{"natural":False}}, 170),
    ("CN180", {"13C":{"natural":False}, "15N":{"natural":False}}, 181),
])
def test_large_nominal_templates_use_additive_isotope_increments(formula, tracers, n):
    """Pure M+k ions belong to nominal channel k, even if exact shifts
    differ from k by more than half a dalton.
    """
    e = GeneralizedMetaboliteCorrector(formula, tracers)
    rows = list(e.template())
    assert [r["product"] for r in rows] == ["M+" + str(k) for k in range(n+1)]
    A = e.matrix(rows)
    expected = np.zeros_like(A)
    for i, state in enumerate(e.states):
        expected[sum(e.counts(state)), i] = 1.
    np.testing.assert_array_equal(A, expected)


def test_template_evaluates_each_target_list_once(monkeypatch):
    e = GeneralizedMetaboliteCorrector("C3N", {"13C":{}, "15N":{}},
          fragments={"F1":{"formula":"C2","atoms":"C1-2"},
                     "F2":{"formula":"CN","atoms":"C3,N1"}})
    precursors = e.targets()
    expected = [(f,q,p) for f in e.fragments for q in precursors for p in e.targets(f)]
    calls = []
    original = e.targets
    def track(f=None):
        calls.append(f)
        return original(f)
    monkeypatch.setattr(e,"targets",track)
    assert [(r["fragment"],r["precursor"],r["product"]) for r in e.template(True)] == expected
    assert calls == [None, "F1", "F2"]


def test_feasible_range_with_weak_constraint():
    """The maximum x1=1/2 follows from nonnegativity and a weak constraint:
    x0+1e-8*x1=5e-9, x0+x1+x2=1. The maximum of x1 is 1/2.
    """
    A = np.array([[1.,1.,1.],[1.,1e-8,0.]])
    basis, _ = identifiability.space(A)
    point = np.array([0.,.5,.5])
    bounds = identifiability.PreparedBounds(basis, basis @ point)
    value, status = bounds.minimum([0.,-1.,0.], details=True)
    assert status == "computed"
    assert value == pytest.approx(-.5, abs=1e-7)


def test_bounds_reject_infeasible_solutions(monkeypatch):
    """A success flag is insufficient if the returned point violates constraints."""
    monkeypatch.setattr(identifiability,"linprog",
                       lambda *a, **k: SimpleNamespace(success=True, fun=0., x=np.zeros(2)))
    b = identifiability.PreparedBounds(np.array([[1.,1.]]), np.array([1.]))
    assert b.minimum([1.,0.], details=True) == (None, "conservative")


def test_report_reuses_only_matrix_diagnostics(monkeypatch):
    A = np.array([[.9,0.],[.1,1.]])
    original = identifiability.space
    calls = []
    def track(matrix, **kwargs):
        calls.append(matrix.shape)
        return original(matrix, **kwargs)
    monkeypatch.setattr(identifiability, "space", track)
    cache = {}
    records = []
    for x in [np.array([.2,.8]), np.array([.7,.3])]:
        records.append(legacy_record("S", ("X",""), "13C", A @ x,
                       (x,x,None,x[1]), A, matrix_diagnostics=cache))
        assert records[-1]["quantities"][0]["fraction"] == pytest.approx(x[0])
    assert calls == [(2,2), (3,2), (3,2)]
    assert records[0]["matrix"] == records[1]["matrix"]
    records[0]["matrix"]["singular_values"][0] = 0.
    assert records[1]["matrix"]["singular_values"][0] > 0.


@pytest.mark.parametrize("smallest,expected_calls", [
    (1., [False]),
    (1e-4, [False]),
    (1e-7, [False, True]),
    (1e-12, [False, True]),
    (0., [False, True]),
])
def test_full_rank_hint_uses_singular_values_only_when_safe(smallest, expected_calls, monkeypatch):
    """The hint never bypasses the sample's actual rank/conditioning check."""
    A = np.vstack([np.diag([1., .5, smallest]), [.0, .0, .0]])
    basis, diagnostic = identifiability.space(A)
    calls = []
    svd = np.linalg.svd

    def track(*args, **kwargs):
        calls.append(kwargs.get("compute_uv", True))
        return svd(*args, **kwargs)

    monkeypatch.setattr(np.linalg, "svd", track)
    actual, info = identifiability.space(A, full_rank_hint=True)
    assert calls == expected_calls
    assert info["rank"] == diagnostic["rank"]
    assert info["warning"] == diagnostic["warning"]
    np.testing.assert_allclose(info["singular_values"], diagnostic["singular_values"])
    np.testing.assert_allclose(actual.T @ actual, basis.T @ basis, atol=1e-13)


@pytest.mark.parametrize("scale", [1e-100, 1., 1e100])
@pytest.mark.parametrize("difference,rank", [(1e-5, 2), (1e-8, 2), (1e-13, 1), (0., 1)])
def test_nearly_indistinguishable_isotopologues(scale, difference, rank):
    """Two equal columns have rank one; a perturbation adds one singular direction.

    For symmetric stochastic columns, singular values are exactly 1 and
    2*difference before scaling. The rank criterion must not depend on intensity.
    """
    A = scale * np.array([[.5 + difference, .5 - difference],
                          [.5 - difference, .5 + difference]])
    _, diagnostic = identifiability.space(A, full_rank_hint=True)
    assert diagnostic["rank"] == rank
    np.testing.assert_allclose(np.array(diagnostic["singular_values"]) / scale,
                               [1., 2*difference], atol=2e-15, rtol=1e-4)


@pytest.mark.parametrize("fraction", [1e-6, 1e-9, 1e-12])
@pytest.mark.parametrize("scale", [1e-120, 1., 1e120])
def test_rare_isotopologue_fraction(fraction, scale):
    """For perfect tracers and a carbon-only ion, the forward matrix is identity."""
    c = MetaboliteCorrectorFactory("C2", "13C", correct_NA_tracer=False)
    truth = np.array([fraction, .3, .7 - fraction])
    _, estimated, _, enrichment = c.correct(scale * truth)
    np.testing.assert_allclose(estimated, truth, atol=1e-14, rtol=1e-6)
    assert enrichment == pytest.approx((truth[1] + 2 * truth[2]) / 2, abs=1e-12)
