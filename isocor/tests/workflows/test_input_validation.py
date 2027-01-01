"""Public API, invalid data, CLI and serialization contracts."""

import json, sys, runpy
from pathlib import Path
import numpy as np
import pytest
import isocor
from isocor.file_io import read, save
from isocor.ui.isocorcli import start_cli

C = {"13C": {}}


def channel(**kw):
    return dict(dict(fragment="MS", product="M+0", precursor="all", area=1), **kw)


@pytest.mark.parametrize(
    "cfg",
    [
        dict(formula=x)
        for x in ("", "0C", "C0", "c", "C1.5", "C-1", "C+", "C(OH)", "Cx", "C1 2", "C(OH)2", "13C")
    ]
    + [
        dict(tracers=x)
        for x in (
            {},
            {"12C": {}},
            {"14C": {}},
            {"15N": {}},
            {"C13": {}},
            {"13C": dict(natural=1)},
            {"13C": dict(purty=[0, 1])},
        )
    ]
    + [
        dict(tracers={"13C": dict(purity=p)})
        for p in (
            [],
            [1],
            [1, 1],
            [0, 0],
            [0.5, 0.4],
            [0, 1, 0],
            [0.2, float("nan")],
            [-0.1, 1.1],
        )
    ]
    + [
        dict(precursor=x)
        for x in [
            dict(charge=0),
            dict(charge=1.5),
            dict(mz=-1),
            dict(mz=float("nan")),
            dict(resolution=1),
            dict(mz=10, resolution=0),
            dict(mz=10, resolution=2, reference=0),
            dict(mz=10, resolution=1, model="unknown"),
        ]
    ]
    + [
        dict(fragments=x)
        for x in [
            {},
            {"": dict(formula="C")},
            {"precursor": dict(formula="C")},
            {"F": dict(formula="")},
            {"F": dict(formula="N")},
            {"F": dict(formula="C", derivative="H")},
            {"F": dict(formula="C", atoms=[])},
            {"F": dict(formula="C", atoms=["C1", "C1"])},
            {"F": dict(formula="C", atoms=["C2"])},
            {"F": dict(formula="C"), "G": dict(formula="C")},
        ]
    ]
    + [
        dict(formula="CH", fragments={"F": dict(formula="C", atoms=["C1", "H1"])}),
        dict(formula="O", tracers={"17O": {}, "18O": {}}),
        dict(conditional_fit="blind"),
        dict(isotopes={}),
        dict(max_states=1),
    ],
)
def test_bad_definition(cfg):
    with pytest.raises(ValueError):
        isocor.GeneralizedMetaboliteCorrector(**dict(dict(formula="C", tracers=C), **cfg))


@pytest.mark.parametrize(
    "m,p",
    [
        ([], []),
        ([12, 12], [0.5, 0.5]),
        ([13, 12], [0, 1]),
        ([-1, 12], [1, 0]),
        ([12, np.inf], [1, 0]),
        ([12, 13], [1]),
        ([12, 13], [0.5, 0.4]),
    ],
)
def test_bad_db(m, p):
    with pytest.raises(ValueError):
        isocor.GeneralizedMetaboliteCorrector("C", C, isotopes={"C": dict(mass=m, abundance=p)})


@pytest.mark.parametrize(
    "cfg",
    [dict(response=x) for x in [0, "0", -1, "nan", "inf"]]
    + [dict(area=x) for x in ["", 0, -3, np.inf, "abc", "nan"]]
    + [
        dict(fragment="X"),
        dict(product="M+2"),
        dict(product="M-1"),
        dict(precursor="@100"),
        dict(product="99:101"),
        dict(product=""),
    ],
)
def test_bad_row(cfg):
    with pytest.raises(ValueError):
        isocor.GeneralizedMetaboliteCorrector("C", C).correct([channel(**cfg)])


@pytest.mark.parametrize(
    "points",
    [
        [],
        [[10, 1]],
        [[10, 1], [9, 0]],
        [[1, 1], [1, 0]],
        [[1, -1], [2, 1]],
        [[1, 0], [2, 2]],
        [[1, 0], [np.inf, 0]],
        [[0], [1]],
    ],
)
def test_bad_gate(points):
    e = isocor.GeneralizedMetaboliteCorrector("C", C, precursor=dict(mz=10, profiles={"bad": points}))
    with pytest.raises(ValueError, match="profile"):
        e.matrix([channel(precursor="~bad")])


@pytest.mark.parametrize(
    "label",
    ["100:100", "0:1", "101:100", "1:inf", "~missing", "@100", "100", "unknown"],
)
def test_bad_q_even_if_product_empty(label):
    e = isocor.GeneralizedMetaboliteCorrector("C", C, precursor=dict(mz=100))
    with pytest.raises(ValueError):
        e.matrix([channel(product="M+7", precursor=label)])


def test_max_peaks():
    with pytest.raises(ValueError, match="max_peaks"):
        isocor.GeneralizedMetaboliteCorrector("C", C, max_peaks=1).matrix([channel()])


@pytest.mark.parametrize("field", ["precursor", "product"])
def test_overlap_guard(field):
    e = isocor.GeneralizedMetaboliteCorrector("C", C, precursor=dict(mz=100, resolution=10000))
    with pytest.raises(ValueError, match="Overlapping"):
        e.matrix([channel(**{field: x}) for x in ["@100", "@100.01"]])


@pytest.fixture
def config(tmp_path):
    p = tmp_path / "Method.dat"
    (tmp_path / "Isotopes.dat").write_text(
        "element,mass,abundance\nC,12,0.8\nC,13.003354835,0.2\nN,14,1\n",
        encoding="utf-8-sig",
    )
    p.write_text("name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\t"
                 "atoms\tfragment_mz\tfragment_model\tfragment_resolution\n"
                 "X\tCN\t1\tF\tC\t-1\tC1\t30\tconstant\t60000\n")
    return p


OPTIONS = dict(tracers={"13C": {"natural": True}})


@pytest.mark.parametrize("text", ["", "name\tformula\tcharge\n\tC\t1\n",
    "name\tformula\tcharge\nX\tC\t1\nX\tC\t1\n"])
def test_bad_method_table(config, text):
    config.write_text(text)
    with pytest.raises(ValueError):
        isocor.measurements_template(config, **OPTIONS)


@pytest.mark.parametrize("text", ["", "sample\tarea\na\t1\n",
    "sample\tmetabolite\tfragment\tisotopologue\nS1\tX\tF\t0\n",
    "sample\tmetabolite\tfragment\tisotopologue\tarea\nS1\tX\tF\t0\t1\t2\n"])
def test_invalid_table(config, text):
    p = config.parent / "bad.tsv"
    p.write_text(text)
    with pytest.raises(ValueError):
        isocor.correct_file(p, **OPTIONS)


@pytest.mark.parametrize("mode", ["template", "selected", "assess", "json", "tsv", "usage", "module"])
def test_cli(config, monkeypatch, mode):
    source = config.parent / "in.tsv"
    dest = config.parent / ("out.tsv" if mode in ("tsv", "template", "selected") else "out.json")
    rows = isocor.measurements_template(config, **OPTIONS)
    assert len(rows) == 2 and float(rows[0]["mz"]) == pytest.approx(30.)
    save(source, [dict(r, sample="S1", area=v) for r,v in zip(rows,[40,60])])
    args = ["isocorcli", str(source), "--natural", "13C", "-t", "13C", "-o", str(dest)]
    if mode == "usage":
        monkeypatch.setattr(sys, "argv", args + ["--selected"])
        with pytest.raises(SystemExit) as ex:
            start_cli()
        assert ex.value.code == 2
        return
    if mode in ("template", "selected"):
        args[1] = str(config)
        args += ["--template"]
        if mode == "selected":
            args += ["--selected"]
    else:
        args += ["--assess" if mode == "assess" else "--bounds"]
    monkeypatch.setattr(sys, "argv", args)
    if mode == "module":
        runpy.run_module("isocor", run_name="__main__")
    else:
        start_cli()
    if mode in ("template", "selected"):
        actual = read(dest)
        assert len(actual) == 2  # The N atom is monoisotopic in this custom database.
        if mode == "selected":
            assert {r["precursor_isotopologue"] for r in actual} == {"0", "1"}
    elif mode == "assess":
        assert json.loads(dest.read_text())["X"]["S1"]["rank"] == 2
    else:
        data = read(dest) if mode == "tsv" else json.loads(dest.read_text())["X"]["S1"]["quantities"]
        q = next(r for r in data if r["quantity"] == "precursor/13C=1")
        assert float(q["fraction"]) == pytest.approx(0.5)


def test_samples(config):
    rows = []
    for s, values in [("Étalon", [80,20]), ("test 2", [0,10])]:
        for r,v in zip(isocor.measurements_template(config, **OPTIONS), values):
            rows.append(dict(r, sample=s, area=v))
    p = config.parent / "test.tsv"
    save(p, rows[::-1])
    assert set(isocor.correct_file(p, assess=True, **OPTIONS)["X"]) == {"Étalon", "test 2"}
    data = isocor.correct_file(p, **OPTIONS)["X"]
    for k,f in [("Étalon",0),("test 2",1)]:
        assert next(q["fraction"] for q in data[k]["quantities"]
                    if q["quantity"] == "precursor/13C=1") == pytest.approx(f)


@pytest.mark.parametrize("formula", ["C4 H3 O4", "C4H3O4N0", " C4 H3 O4 ", "C4H3O4C0"])
@pytest.mark.parametrize("mode", ["nominal", "high", "generalized"])
def test_compatible_formula_syntax(formula, mode):
    """Spaces and absent elements must not change any matrix coefficient."""
    if mode == "generalized":
        def matrix(f, d):
            c = isocor.GeneralizedMetaboliteCorrector(f, C, derivative=d)
            return c.matrix([dict(fragment="MS", product=f"M+{i}", precursor="all")
                             for i in range(5)])
    else:
        def matrix(f, d):
            kwargs = dict(resolution=60000, mz_of_resolution=200, charge=1) if mode == "high" else {}
            return isocor.MetaboliteCorrectorFactory(
                f, "13C", derivative_formula=d, **kwargs).correction_matrix
    np.testing.assert_array_equal(matrix(formula, " H2 C0 N0 "), matrix("C4H3O4", "H2"))


@pytest.mark.parametrize("generalized", [False, True])
def test_missing_tracer_names_the_element(generalized):
    with pytest.raises(ValueError, match="N.*C2H4"):
        if generalized:
            isocor.GeneralizedMetaboliteCorrector("C2H4", {"15N": {}})
        else:
            isocor.MetaboliteCorrectorFactory("C2H4", "15N")
