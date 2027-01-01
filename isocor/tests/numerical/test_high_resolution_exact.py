"""Analytical checks of threshold-free single-tracer high-resolution MS.

The independent reference distributes isotopes over individual atoms,
including atoms from derivatives. It does not use isotope blocks, range
trees, or the production correction-matrix algorithm.
"""

from copy import deepcopy
from decimal import Decimal
from fractions import Fraction
from itertools import product
import math

import numpy as np
import pytest

from isocor import HighResMetaboliteCorrector, MetaboliteCorrectorFactory
from isocor.base import LabelledChemical


def corrector(formula, tracer, resolution=100000, model="constant", charge=1, **opts):
    settings = dict(derivative_formula=None, tracer_purity=None,
                    correct_NA_tracer=False, data_isotopes=None)
    settings.update(opts)
    return HighResMetaboliteCorrector(formula, tracer, resolution, 200, model,
                                      charge, **settings)


def analytical_matrix(c):
    """Sum products of independent atomic isotope probabilities in each window."""
    el = c._tracer_el
    count = c.formula[el]
    data = c.data_isotopes
    width = Fraction(float(c.correction_limit))
    step = Fraction(data[el]["mass"][c._idx_tracer]) - Fraction(data[el]["mass"][0])
    centers = [i * step for i in range(count + 1)]

    def atom(e, probabilities):
        # All shifts are relative to the monoisotopic molecule.
        masses = [Fraction(m) for m in data[e]["mass"]]
        return [(m - masses[0], p) for m, p in zip(masses, probabilities) if p]

    bg = []
    for e, n in c.correction_formula.items():
        bg.extend([atom(e, data[e]["abundance"])] * n)
    base = data[el]["abundance"] if c.correct_NA_tracer else [1.] + [0.] * (len(data[el]["mass"]) - 1)
    A = np.zeros((count + 1, count + 1))
    for j in range(count + 1):
        atoms = bg + [atom(el, c.tracer_purity)] * j + [atom(el, base)] * (count - j)
        entries = [[] for _ in centers]
        for assignment in product(*atoms):
            mass = sum(m for m, p in assignment)
            probability = 1.
            for _, p in assignment:
                probability *= p
            for i, center in enumerate(centers):
                if abs(mass - center) <= width:
                    entries[i].append(probability)
        A[:, j] = [math.fsum(v) for v in entries]
    return A


@pytest.mark.parametrize("formula,tracer,derivative,purity", [
    ("C2H2NO", "13C", None, [.03, .97]),
    ("C2H2N2", "15N", "C1N1", [.07, .93]),
    ("C1H3NO", "2H", "H1", [.02, .98]),
    ("C2O2", "17O", "O1", [.03, .96, .01]),
    ("C1N1O2", "18O", None, [.02, .01, .97]),
    ("C1Si2", "29Si", "C1", [.02, .97, .01]),
    ("C1Si2", "30Si", "Si1", [.03, .02, .95]),
    ("C1H1S2", "33S", None, [.01, .96, .02, 0., .01]),
    ("C1S2", "34S", "S1", [.01, .02, .96, 0., .01]),
    ("C1S2", "36S", None, [.01, .02, .03, 0., .94]),
    ("C3", "13C", None, [0., 1.]),
    ("O2", "18O", None, [0., 0., 1.]),
])
@pytest.mark.parametrize("natural", [False, True])
@pytest.mark.parametrize("resolution,model,charge", [
    (10000, "constant", 1), (100000, "orbitrap", -2),
    (1000000, "ft-icr", 2), (1e42, "constant", 1),
])
def test_exact_matrix_against_independent_atomic_assignments(
        formula, tracer, derivative, purity, natural, resolution, model, charge):
    """Resolved/unresolved peaks, natural abundance, derivatives and every tracer isotope."""
    c = corrector(formula, tracer, resolution, model, charge, derivative_formula=derivative,
                  tracer_purity=purity, correct_NA_tracer=natural)
    np.testing.assert_allclose(c.compute_correction_matrix(), analytical_matrix(c),
                               rtol=2e-12, atol=1e-30)


@pytest.mark.parametrize("n_phosphorus", [0, 20, 40])
@pytest.mark.parametrize("rare", [1e-9, 1e-11, 1e-20, 1e-100])
def test_rare_background_probabilities_independent_of_molecular_weight(n_phosphorus, rare):
    """A fixed monoisotopic element changes mass but not isotope probabilities."""
    data = deepcopy(LabelledChemical.DEFAULT_ISODATA)
    data["H"] = {"mass": [Decimal("1"), Decimal("2")], "abundance": [1.-rare, rare]}
    data["C"]["mass"] = [Decimal("12"), Decimal("13")]
    f = "C1H1" + (f"P{n_phosphorus}" if n_phosphorus else "")
    c = corrector(f, "13C", data_isotopes=data)
    assert c.threshold_p is None
    np.testing.assert_allclose(c.compute_correction_matrix(),
                               [[1.-rare, 0.], [rare, 1.-rare]], rtol=1e-14, atol=0)
    assert c.get_mass_distribution_vector()[1] == pytest.approx(rare, rel=1e-14, abs=0)
    assert min(c.get_isotopic_cluster().values()) == rare


@pytest.mark.parametrize("shift,expected", [
    ("0.96875", True), ("1.03125", True),
    ("0.968749999999999999999999", False),
    ("0.968750000000000000000001", True),
    ("1.031249999999999999999999", True),
    ("1.031250000000000000000001", False),
])
def test_closed_window_at_custom_decimal_precision(shift, expected):
    """Masses at either limit are included; distinguish sub-nanodalton differences."""
    data = deepcopy(LabelledChemical.DEFAULT_ISODATA)
    data["C"]["mass"] = [Decimal("12"), Decimal("13")]
    data["H"] = {"mass": [Decimal("1"), Decimal("1") + Decimal(shift)],
                 "abundance": [.75, .25]}
    c = corrector("C2H1", "13C", data_isotopes=data,
                  resolution_formula=lambda mw, res, ref: .03125)
    A = c.compute_correction_matrix()
    assert A[1, 0] == (.25 if expected else 0.)
    np.testing.assert_allclose(A, analytical_matrix(c), rtol=1e-14, atol=0)


def test_several_small_peaks_sum_in_a_window():
    """Several very weak exact-mass peaks may give a measurable total probability."""
    data = deepcopy(LabelledChemical.DEFAULT_ISODATA)
    data["C"]["mass"] = [Decimal("12"), Decimal("13")]
    data["H"] = {"mass": [Decimal("1"), Decimal("1.999")], "abundance": [1.-6e-11, 6e-11]}
    data["N"] = {"mass": [Decimal("14"), Decimal("15.001")], "abundance": [1.-6e-11, 6e-11]}
    c = corrector("C1H1N1P20", "13C", data_isotopes=data)
    A = c.compute_correction_matrix()
    np.testing.assert_allclose(A, analytical_matrix(c), rtol=1e-14, atol=0)
    assert A[1, 0] > 1e-10
    # A caller explicitly setting the historical cutoff still gets truncation.
    c.threshold_p = 1e-10
    assert c.compute_correction_matrix()[1, 0] == 0.


def test_resource_limit_raises_instead_of_truncating():
    c = MetaboliteCorrectorFactory("C2H4O4", "13C", resolution=1e5,
                                   mz_of_resolution=200, charge=1, max_peaks=10)
    with pytest.raises(ValueError, match="max_peaks"):
        c.compute_correction_matrix()
    c.max_peaks = 200000
    np.testing.assert_allclose(c.compute_correction_matrix(), analytical_matrix(c),
                               rtol=2e-12, atol=1e-20)


def test_multinomial_block_on_custom_decimal_grid():
    """A tracer element with three isotopes also preserves high-precision masses."""
    data = deepcopy(LabelledChemical.DEFAULT_ISODATA)
    data["O"]["mass"] = [Decimal("16"), Decimal("17.000000000000000000000001"),
                         Decimal("18.000000000000000000000002")]
    c = corrector("C2H1O2", "18O", data_isotopes=data, correct_NA_tracer=True,
                  tracer_purity=[.01, .01, .98])
    np.testing.assert_allclose(c.compute_correction_matrix(), analytical_matrix(c),
                               rtol=2e-12, atol=1e-30)


@pytest.mark.parametrize("formula,nh,nn,no,nc", [
    ("C30H50N4O10", 50, 4, 10, 30),
    ("C42H82NO8P", 82, 1, 8, 42),
])
def test_large_molecule_against_binomial_and_multinomial_solution(formula, nh, nn, no, nc):
    """Calculate all matrix entries for large C/H/N/O ions at high resolution.

    The analytical solution sums the binomial probabilities of H and N and
    the trinomial probabilities of O within the exact mass windows.
    The number of heavy carbons is independently binomial in the labelled
    and unlabelled populations, with different probabilities.
    """
    c = corrector(formula, "13C", correct_NA_tracer=True, tracer_purity=[.01, .99])
    data = c.data_isotopes
    step = Fraction(data["C"]["mass"][1] - data["C"]["mass"][0])
    width = Fraction(float(c.correction_limit))

    def binomial(n, k, p):
        coefficient = math.factorial(n) // (math.factorial(k) * math.factorial(n-k))
        return coefficient * p**k * (1.-p)**(n-k)

    def shifts(e):
        mass = data[e]["mass"]
        return [Fraction(m - mass[0]) for m in mass]

    h = [(i*shifts("H")[1], binomial(nh, i, data["H"]["abundance"][1]))
         for i in range(nh+1)]
    n = [(i*shifts("N")[1], binomial(nn, i, data["N"]["abundance"][1]))
         for i in range(nn+1)]
    p0, p1, p2 = data["O"]["abundance"]
    o = []
    for i in range(no+1):
        for j in range(no-i+1):
            k = no-i-j
            coefficient = math.factorial(no) // (math.factorial(i)*math.factorial(j)*math.factorial(k))
            o.append((i*shifts("O")[1]+j*shifts("O")[2], coefficient*p0**k*p1**i*p2**j))
    # Since two neighboring tracer windows cannot overlap at this
    # resolution, the nearest integer tracer increment is the only candidate.
    background = [[] for _ in range(nc+1)]
    for (mh, ph), (mn, pn), (mo, po) in product(h, n, o):
        m = mh + mn + mo
        k = round(m/step)
        if k <= nc and abs(m-k*step) <= width:
            background[k].append(ph*pn*po)
    b = [math.fsum(values) for values in background]
    expected = np.zeros((nc+1, nc+1))
    for j in range(nc+1):
        for i in range(nc+1):
            expected[i,j] = math.fsum(
                binomial(j, a, .99) * binomial(nc-j, d, data["C"]["abundance"][1]) * b[i-a-d]
                for a in range(min(i,j)+1)
                for d in range(min(i-a,nc-j)+1))
    np.testing.assert_allclose(c.compute_correction_matrix(), expected, rtol=2e-12, atol=1e-100)

@pytest.mark.parametrize("charge", [-2, 2])
@pytest.mark.parametrize("model,power", [
    ("constant", 0), ("orbitrap", 0.5),
    ("ft-icr", 1), ("datafile", 0),
])
@pytest.mark.parametrize("formula,derivative", [
    ("CN", ""), ("C", "N"),
])
def test_electron_mass_at_resolution_boundary(
        charge, model, power, formula, derivative):
    """The electron mass can change the inclusion of 15N in the 13C peak."""
    data = LabelledChemical.DEFAULT_ISODATA
    c0, c1 = data["C"]["mass"]
    n0, n1 = data["N"]["mass"]

    neutral_mz = float(c0 + n0) / abs(charge)
    separation = float((c1 - c0) - (n1 - n0))

    resolution = (
        1.66 * neutral_mz / (separation / abs(charge))
        * (neutral_mz / 200)**power * (1 - 1e-6)
    )

    c = HighResMetaboliteCorrector(
        formula, "13C", resolution, 200, model, charge,
        derivative_formula=derivative,
        correct_NA_tracer=False,
    )

    p14N, p15N = data["N"]["abundance"]

    # Cations have a smaller m/z and narrower window than anions.
    expected = [
        [p14N, 0.0],
        [p15N if charge < 0 else 0.0, p14N],
    ]

    np.testing.assert_allclose(
        c.compute_correction_matrix(), expected,
        rtol=1e-13, atol=0,
    )