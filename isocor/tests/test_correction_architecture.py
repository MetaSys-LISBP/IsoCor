"""Common chemical validation, factory selection and file-independent correction.

Synthetic spectra are generated from analytical probabilities rather than
from the correction matrix under test.
"""
from pathlib import Path
from itertools import product

import numpy as np
import pytest

import isocor
from isocor.base import LabelledChemical
from isocor.correctors import (MetaboliteCorrectorFactory, LowResMetaboliteCorrector,
                               HighResMetaboliteCorrector, GeneralizedMetaboliteCorrector)
from isocor.file_io import read, save, isotope_table, reference_table

TRACERS = {"13C": {"natural": False}, "15N": {"natural": False}}


@pytest.mark.parametrize("high", [False, True])
def test_specialized_factory(high):
    settings = dict(resolution=1e5, charge=1, mz_of_resolution=200) if high else {}
    c = MetaboliteCorrectorFactory("C2", "13C", **settings)
    assert isinstance(c, HighResMetaboliteCorrector if high else LowResMetaboliteCorrector)
    assert isinstance(c, LabelledChemical)
    assert c.tracer_elements == {"C": "13C"}
    # Perfect purity, no other atoms and no tracer natural abundance:
    # each label count contributes to exactly one nominal mass.
    np.testing.assert_array_equal(c.correction_matrix, np.eye(3))
    np.testing.assert_allclose(c.correct([20, 50, 30])[1], [.2, .5, .3])


@pytest.mark.parametrize("selected", [False, True])
@pytest.mark.parametrize("two_tracers", [False, True])
def test_generalized_factory(selected, two_tracers):
    tracers = TRACERS if two_tracers else {"13C": {"natural": False}}
    formula = "C2N" if two_tracers else "C2"
    settings = {"fragments": {"F": {"formula": "C2", "atoms": "C1-2"}}} if selected else {}
    c = MetaboliteCorrectorFactory(formula, tracers=tracers, **settings)
    assert isinstance(c, GeneralizedMetaboliteCorrector)
    assert isinstance(c.chemical, LabelledChemical)
    assert c.parent is c.chemical.formula
    assert c.db is c.chemical.data_isotopes
    assert c.tr == c.chemical.tracer_elements
    # Pure labels, no tracer natural abundance. Analytical transmission:
    # a state (i,j) gives precursor M+(i+j), product M+i when N is lost.
    rows = []
    for i, j in product(range(3), range(2 if two_tracers else 1)):
        rows.append(dict(fragment="F" if selected else "MS",
                         precursor=f"M+{i+j}" if selected else "all",
                         product=f"M+{i if selected else i+j}"))
    if not selected:
        rows = list({r["product"]: r for r in rows}.values())
    expected = [[float(r["product"] == f"M+{c.counts(s, 'F')[0] if selected else sum(c.counts(s))}"
                       and (not selected or r["precursor"] == f"M+{sum(c.counts(s))}"))
                 for s in c.states] for r in rows]
    np.testing.assert_array_equal(c.matrix(rows), expected)


@pytest.mark.parametrize("formula", ["", "C0", "13C", "C-1", "C2+", "C2Xx"])
@pytest.mark.parametrize("generalized", [False, True])
def test_common_formula_validation(formula, generalized):
    kwargs = {"tracers": {"13C": {}}} if generalized else {"tracer": "13C"}
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory(formula, **kwargs)


@pytest.mark.parametrize("purity", [[.5], [.1,.8], [-.1,1.1], [float("nan"),1]])
@pytest.mark.parametrize("generalized", [False, True])
def test_common_purity_validation(purity, generalized):
    kwargs = ({"tracers": {"13C": {"purity": purity}}} if generalized
              else {"tracer": "13C", "tracer_purity": purity})
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C", **kwargs)


@pytest.mark.parametrize("masses,abundances", [
    ([12, 12], [.5,.5]), ([13, 12], [.5,.5]), ([12,13], [.4,.4]),
    ([0,13], [.5,.5]), ([12,float("inf")], [.5,.5]), ([12,13],[1]),
])
@pytest.mark.parametrize("generalized", [False, True])
def test_common_database_validation(masses, abundances, generalized):
    data = {"C": {"mass": masses, "abundance": abundances}}
    kwargs = ({"tracers": {"13C": {}}, "isotopes": data} if generalized else
              {"tracer": "13C", "data_isotopes": data})
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C", **kwargs)


def test_matrix_specific_isotope_table_requirements():
    # The general exact-mass model permits a missing mass number; the
    # specialized nominal convolution needs an explicit zero-abundance slot.
    table = {"C": {"mass": [12,14], "abundance": [.9,.1]}}
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C", "14C", data_isotopes=table)
    c = MetaboliteCorrectorFactory("C", tracers={"14C": {"natural": False}}, isotopes=table)
    rows = [dict(fragment="MS", precursor="all", product=f"M+{i}") for i in [0,2]]
    np.testing.assert_array_equal(c.matrix(rows), np.eye(2))


def test_chemical_fragment_mapping_and_identifiers():
    c = LabelledChemical("C2N", tracers=TRACERS, charge=-1, derivative_formula="H2")
    assert c.charge == 1 and c.signed_charge == -1
    assert len(c.isotopic_inchi) == 6
    assert c.isotopic_inchi[-1] == "/a(C2+1),(N1+1)"
    # A product may contain no accessible tracer atoms at all. Derivative
    # conservation is independent of accessible atom conservation.
    parts, kept = c.map_fragments({"F": dict(formula="", derivative="H")})
    assert not parts["F"][0] and parts["F"][1] == {"H": 1}
    assert kept["F"] == set()
    with pytest.raises(ValueError):
        c.map_fragments({"F": dict(formula="C", atoms="C3")})
    with pytest.raises(ValueError):
        c.map_fragments({"F": dict(formula="C", derivative="H3")})


def test_ambiguous_factory_parameters():
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C", "13C", tracers={"13C": {}})
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C")


@pytest.mark.parametrize("natural", [False, True])
@pytest.mark.parametrize("purity", [.93,1.])
def test_in_memory_analytical_correction(tmp_path, natural, purity, monkeypatch):
    # For one carbon the measured heavy fraction is the weighted average of
    # the heavy isotope abundance in unlabelled and tracer-origin populations.
    p = .35
    db = {"C": {"mass": [12.,13.003354835], "abundance": [.9,.1]}}
    heavy = purity*p + (.1 if natural else 0)*(1-p)
    method = [dict(name="X", formula="C", charge=-1)]
    observed = [dict(sample="S1", metabolite="X", isotopologue=i, area=100*v)
                for i,v in enumerate([1-heavy,heavy])]
    options = dict(tracers={"13C": {"natural": natural, "purity": [1-purity,purity]}},
                   bounds=True)
    save(tmp_path/"Method.dat", method)
    save(tmp_path/"Measurements.tsv", observed)
    (tmp_path/"Isotopes.dat").write_text("element,mass,abundance\nC,12,0.9\nC,13.003354835,0.1\n")
    expected = isocor.correct_file(tmp_path/"Measurements.tsv", **options)
    # No call to a reader or exporter is permitted for the records API.
    import isocor.file_io as file_io
    def forbidden(*args, **kwargs):
        pytest.fail("The in-memory correction must not perform file I/O.")
    for name in ("records", "reference_table", "read", "save"):
        monkeypatch.setattr(file_io, name, forbidden)
    result = isocor.correct_records(observed, method, isotopes=db, **options)
    assert result == expected
    q = {r["quantity"]: r["fraction"] for r in result["X"]["S1"]["quantities"]}
    assert q["precursor/13C=1"] == pytest.approx(p, abs=1e-10)
    assert len(isocor.correct_records(None, method, isotopes=db, **options)) == 2


def test_in_memory_joint_correction():
    # C2N: nominal MS conflates C/N substitutions. The product measures C
    # counts with independent scaling. Use a selected Q1 acquisition to
    # disambiguate all six joint values; compare with the file interface.
    folder = Path(__file__).resolve().parents[2]/"examples/Joint_MS_MSMS"
    method = read(folder/"Method.dat")
    _, table = reference_table(folder/"Method.dat", "Isotopes.dat")
    db = isotope_table(table)
    files = [folder/"MS.tsv", folder/"MSMS.tsv"]
    expected = isocor.correct_datasets(files, tracers=TRACERS)
    actual = isocor.correct_record_datasets([
        dict(method=method, measurements=read(path), isotopes=db) for path in files
    ], tracers=TRACERS)
    assert actual == expected
    q = {r["quantity"]:r["fraction"] for r in actual["results"][0]["quantities"]}
    for (c,n), count in zip(product(range(3),range(2)), [1,2,8,10,7,8]):
        assert q[f"precursor/13C={c},15N={n}"] == pytest.approx(count/36, abs=1e-8)
