"""Public API, invalid data, CLI and serialization contracts."""

import json, sys, runpy
from pathlib import Path
import numpy as np
import pytest
import isocor.advanced as a

C = {"13C": {}}


def channel(**kw):
    return dict(dict(fragment="MS", product="M+0", precursor="all", area=1), **kw)


@pytest.mark.parametrize(
    "cfg",
    [
        dict(formula=x)
        for x in ("", "0C", "C0", "c", "C1.5", "C-1", "C+", "C(OH)", "Cx", "C2 ", "13C")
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
        a.Experiment(**dict(dict(formula="C", tracers=C), **cfg))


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
        a.Experiment("C", C, isotopes={"C": dict(mass=m, abundance=p)})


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
        a.Experiment("C", C).correct([channel(**cfg)])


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
    e = a.Experiment("C", C, precursor=dict(mz=10, profiles={"bad": points}))
    with pytest.raises(ValueError, match="profile"):
        e.matrix([channel(precursor="~bad")])


@pytest.mark.parametrize(
    "label",
    ["100:100", "0:1", "101:100", "1:inf", "~missing", "@100", "100", "unknown"],
)
def test_bad_q_even_if_product_empty(label):
    e = a.Experiment("C", C, precursor=dict(mz=100))
    with pytest.raises(ValueError):
        e.matrix([channel(product="M+7", precursor=label)])


def test_max_peaks():
    with pytest.raises(ValueError, match="max_peaks"):
        a.Experiment("C", C, max_peaks=1).matrix([channel()])


@pytest.mark.parametrize("field", ["precursor", "product"])
def test_overlap_guard(field):
    e = a.Experiment("C", C, precursor=dict(mz=100, resolution=10000))
    with pytest.raises(ValueError, match="Overlapping"):
        e.matrix([channel(**{field: x}) for x in ["@100", "@100.01"]])


@pytest.fixture
def config(tmp_path):
    p = tmp_path / "experiment.json"
    (tmp_path / "table.csv").write_text(
        "element,mass,abundance\nC,12,0.8\nC,13.003354835,0.2\nN,14,1\n",
        encoding="utf-8-sig",
    )
    (tmp_path / "fragments.dat").write_text(
        "fragment\tformula\tatoms\tmz\tcharge\tmodel\tresolution\tderivative\nF\tC\tC1\t30\t-1\tconstant\t60000\t\n",
        encoding="utf-8",
    )
    p.write_text(
        json.dumps(
            dict(
                formula="CN", tracers=C, isotopes="table.csv", fragments="fragments.dat"
            )
        )
    )
    return p


@pytest.mark.parametrize(
    "text", ["", "fragment\tformula\n\tC\n", "fragment\tformula\nF\tC\nF\tC\n"]
)
def test_bad_fragment_table(config, text):
    (config.parent / "fragments.dat").write_text(text)
    with pytest.raises(ValueError):
        a.load(config)


@pytest.mark.parametrize(
    "text",
    [
        "",
        "sample\tarea\na\t1\n",
        "fragment\tprecursor\tproduct\nF\tall\tM+0\n",
        "fragment\tprecursor\tproduct\tarea\nF\tall\tM+0\t1\t2\n",
    ],
)
def test_invalid_table(config, text):
    p = config.parent / "bad.tsv"
    p.write_text(text)
    with pytest.raises(ValueError):
        a.run(config, p)


@pytest.mark.parametrize(
    "mode", ["template", "selected", "assess", "json", "tsv", "usage", "module"]
)
def test_cli(config, monkeypatch, mode):
    p = config.parent / "in.tsv"
    dest = config.parent / ("out.tsv" if mode == "tsv" else "out.json")
    args = ["isocor3", str(config), "-o", str(dest)]
    t = a.run(config, template=True)
    assert len(t) == 2 and t[0]["product"] == "@30.0000000000"
    for r, v in zip(t, [40, 60]):
        r.update(area=v)
    a.save(p, t)
    if mode == "usage":
        monkeypatch.setattr(sys, "argv", args)
        with pytest.raises(SystemExit) as ex:
            a.main()
        assert ex.value.code == 2
        return
    if mode in ["template", "selected"]:
        args += ["--template"]
        if mode == "selected":
            args += ["--selected"]
    else:
        args.insert(2, str(p))
        args += ["--assess" if mode == "assess" else "--bounds"]
    monkeypatch.setattr(sys, "argv", args)
    if mode == "module":
        monkeypatch.delitem(sys.modules, "isocor.advanced")
        runpy.run_module("isocor.advanced", run_name="__main__")
    else:
        a.main()
    if mode in ["template", "selected"]:
        rows = a.read(dest)
        assert [r["precursor"] for r in rows] == (
            ["all", "all"] if mode == "template" else ["M+0", "M+1"]
        )
    elif mode == "assess":
        data = json.loads(dest.read_text())
        assert data["diagnostics"]["rank"] == 2
        assert data["calibrated_linear_quantities"]["precursor/13C=1"]
        np.testing.assert_allclose(data["operator"], [[0.8, 0], [0.2, 1]])
    else:
        data = (
            a.read(dest)
            if mode == "tsv"
            else json.loads(dest.read_text())["S1"]["quantities"]
        )
        q = next(r for r in data if r["quantity"] == "precursor/13C=1")
        assert float(q["fraction"]) == pytest.approx(0.5)


def test_samples(config):
    rows = []
    for s, values in [("Étalon", [80, 20]), ("test 2", [0, 10])]:
        for r, v in zip(a.run(config, template=True), values):
            rows.append(dict(r, sample=s, area=v))
    p = config.parent / "test.tsv"
    a.save(p, rows[::-1])
    with pytest.raises(ValueError, match="one sample"):
        a.run(config, p, assess=True)
    data = a.run(config, p)
    for k, f in [("Étalon", 0), ("test 2", 1)]:
        assert next(
            q["fraction"]
            for q in data[k]["quantities"]
            if q["quantity"] == "precursor/13C=1"
        ) == pytest.approx(f)
