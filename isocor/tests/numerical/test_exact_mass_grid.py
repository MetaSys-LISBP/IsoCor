"""Analytical and regression checks of full-precision mass grids."""
from decimal import Decimal
from copy import deepcopy
from fractions import Fraction
from itertools import product
import numpy as np
import pytest
from isocor import GeneralizedMetaboliteCorrector
from isocor.base import LabelledChemical


def custom():
    d=deepcopy(LabelledChemical.DEFAULT_ISODATA)
    d["H"]={"mass":[Decimal("1"),Decimal("2.000000000123456789012345")],
            "abundance":[.75,.25]}
    return d

@pytest.mark.parametrize("fine", [False, True])
def test_exact_database_precision(fine, monkeypatch):
    data=custom() if fine else LabelledChemical.DEFAULT_ISODATA
    shift=Fraction(data["H"]["mass"][1])-Fraction(data["H"]["mass"][0])
    center=1+float(shift)
    e=GeneralizedMetaboliteCorrector("H",{"2H":{"natural":False}},
        precursor={"mz":1.,"charge":1},isotopes=data)
    rows=[dict(fragment="MS", precursor="all", product="%.15f:%.15f"%(center-2.5e-11,center+2.5e-11))]
    def forbidden(*a,**k):
        pytest.fail("Fine grids must not fall back to the reference evaluator")
    monkeypatch.setattr(e,"_matrix_reference",forbidden)
    np.testing.assert_array_equal(e.matrix(rows),[[0.,1.]])


@pytest.mark.parametrize("q", ["all","M+2","30:32","~p"])
@pytest.mark.parametrize("p", ["all","M+1","15:16","~p"])
@pytest.mark.parametrize("charge", [-2,1])
def test_fine_grid_mixed_gates(q,p,charge,monkeypatch):
    e=GeneralizedMetaboliteCorrector("C2H2N",{"13C":{"purity":[.03,.97]},"15N":{"purity":[.02,.98]}},
      fragments={"F":{"formula":"CH","atoms":"C1,H1","mz":14.,"charge":charge,
                      "profiles":{"p":[[14.,0.],[15.,.8],[16.,.2],[17.,0.]]}}},
      precursor={"mz":29.,"charge":-charge, "profiles":{"p":[[29.,0.],[30.,.3],[31.,.8],[33.,0.]]}},
      isotopes=custom())
    rows=[dict(fragment="F",precursor=q,product=p)]
    # Enumerate individual atoms independently of either cluster algorithm.
    # C1 and H1 are retained; C2, H2 and N1 are lost.
    atoms = ("C", "H", "C", "H", "N")
    db = custom()
    shifts = [[Fraction(m)-Fraction(db[el]["mass"][0])
               for m in db[el]["mass"]] for el in atoms]

    def weight(label, spec, indices, isotopes):
        masses = [shifts[i][isotopes[i]] for i in indices]
        if label == "all":
            return 1.
        if label.startswith("M+"):
            return float(sum(round(m) for m in masses) == int(label[2:]))
        x = spec["mz"] + float(sum(masses))/abs(spec["charge"])
        if label.startswith("~"):
            a, b = zip(*spec["profiles"]["p"])
            return np.interp(x, a, b, left=0, right=0)
        a, b = map(float, label.split(":"))
        return float(a <= x < b)

    expected = []
    for state in e.states:
        c, n = e.counts(state)
        kept_c, _ = e.counts(state, "F")
        tracer = (kept_c, False, c-kept_c, False, n)
        purity = {"C": [.03, .97], "N": [.02, .98]}
        probs = [purity[el] if marked else db[el]["abundance"]
                 for el, marked in zip(atoms, tracer)]
        terms = []
        for iso in product(*(range(len(v)) for v in shifts)):
            terms.append(np.prod([v[k] for v,k in zip(probs,iso)]) *
                         weight(q, e.q, range(5), iso) *
                         weight(p, e.fragments["F"], (0,1), iso))
        expected.append(sum(terms))
    expected = np.array([expected])
    np.testing.assert_allclose(e._matrix_reference(rows), expected, rtol=2e-12, atol=1e-14)
    def forbidden(*a,**k):
        pytest.fail("Fine grids must not fall back to the reference evaluator")
    monkeypatch.setattr(e,"_matrix_reference",forbidden)
    actual=e.matrix(rows)
    np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=1e-14)
    np.testing.assert_array_equal(actual>0,expected>0)


def test_fine_grid_support_with_rare_isotope():
    d=custom()
    d["H"]["abundance"]=[1.,np.nextafter(0.,1.)]
    e=GeneralizedMetaboliteCorrector("CH",{"13C":{"natural":False}},
      precursor={"mz":13.,"charge":1},isotopes=d)
    rows=[dict(fragment="MS",precursor="all",product="14.00000000010:14.00000000015")]
    assert e._template_response(rows)[0]


def test_database_reader_preserves_precision():
    from isocor.file_io import isotope_table
    data = isotope_table([dict(element="H",mass="2.000000000123456789012345",abundance="0.25"),
                          dict(element="H",mass="1",abundance="0.75")])
    assert data["H"]["mass"] == [Decimal("1"),Decimal("2.000000000123456789012345")]
    assert data["H"]["abundance"] == [.75,.25]
    e=GeneralizedMetaboliteCorrector("H",{"2H":{"natural":False}},
        precursor={"mz":1.,"charge":1},isotopes=data)
    rows=[dict(fragment="MS",precursor="all",product="2.00000000010:2.00000000015")]
    np.testing.assert_array_equal(e.matrix(rows),[[0.,1.]])


def test_generated_label_does_not_round_target():
    e=GeneralizedMetaboliteCorrector("C",{"13C":{"natural":False}},
        precursor={"charge":1,"resolution":1e16})
    rows=list(e.template())
    np.testing.assert_array_equal(e.matrix(rows), np.eye(2))


def test_groups_ordered_by_mass_not_nominal_shift():
    from isocor.acquisition.measurements import groups
    # In a sufficiently large multiply labelled ion, actual masses of
    # adjacent nominal classes can be reversed.
    peaks=[(160,160.53,"A"),(161,160.52,"B")]
    g=groups(peaks,{"resolution":1e8})
    assert len(g)==2
    assert g[0][3]==[160.52] and g[1][3]==[160.53]


def test_design_plan_preserves_exact_masses(tmp_path):
    """Exported plans retain the isotope table and can be evaluated again."""
    import json
    from isocor import design_method
    result = design_method(dict(name="X", formula="CH", charge="1"),
                           {"13C": {"natural": False}}, [{"mode": "MS"}],
                           isotopes=custom(), output=tmp_path/"plan")
    plan = json.loads((tmp_path/"plan"/"Design.json").read_text())
    assert plan["isotopes"]["H"]["mass"][1] == "2.000000000123456789012345"
    assert design_method(**plan)["results"] == result["results"]
    # Previous plans stored masses as JSON numbers.
    for data in plan["isotopes"].values():
        data["mass"] = [float(m) for m in data["mass"]]
    np.testing.assert_array_equal(
        design_method(**plan)["results"][0]["retained"],
        result["results"][0]["retained"])
