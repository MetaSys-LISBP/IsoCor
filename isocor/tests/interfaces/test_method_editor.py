"""Regression tests for the method editor's calculation and file operations."""
import math

import pytest

from isocor.workflows.method_editor import MethodFile, simulate


def ion(key="A", **kwargs):
    return dict(name=key, formula="C2N", charge="1", **kwargs)


@pytest.mark.parametrize("selected", [False, True])
@pytest.mark.parametrize("multiple", [False, True])
@pytest.mark.parametrize("high", [False, True])
def test_fragment_draft(selected, multiple, high):
    rows = [ion(fragment="F", fragment_formula="CN", fragment_charge="1", atoms="C2,N1")]
    opts = dict(selected=selected, tracers=["13C", "15N"] if multiple else ["13C"])
    if high:
        opts.update(product={"resolution": 100000}, precursor={"resolution": 100000})
    template = simulate(rows, opts)
    assert all(not r["area"] for r in template)
    assert any("precursor_mz" in r or "precursor_isotopologue" in r for r in template) == selected
    assert any("mz" in r for r in template) == high
    result = simulate(rows, opts, [100] * len(template))
    assert any(r["fraction"] is not None for r in result)


def test_pure_carbon():
    rows = [dict(name="Carbon", formula="C2", charge="1")]
    q = simulate(rows, {}, [60, 30, 10])
    fractions = {item["quantity"]: item["fraction"] for item in q}
    assert [fractions[f"precursor/13C={i}"] for i in range(3)] == pytest.approx([.6,.3,.1])


@pytest.mark.parametrize("value", ["", "abc", -1, math.inf, math.nan])
def test_bad_area(value):
    with pytest.raises(ValueError, match="row 2"):
        simulate([ion()], {}, [1, value, 0])


def test_duplicate_and_concurrent_edit(tmp_path):
    path = tmp_path / "Method.dat"
    db = MethodFile()
    db.write([ion()], path)
    db = MethodFile(path)
    with pytest.raises(ValueError, match="already exists"):
        db.merged(None, [ion("a")])
    with pytest.raises(ValueError, match="Duplicate"):
        db.merged("A", [ion(), ion()])
    path.write_text("changed")
    with pytest.raises(ValueError, match="changed on disk"):
        db.write(db.rows, path)
    assert path.read_text() == "changed"


def test_retain_other_rows_and_headers(tmp_path):
    path = tmp_path / "Method.dat"
    path.write_text("metabolite\tformula\tcharge\tinchi\nA\tC2N\t1\tXYZ\n")
    db = MethodFile(path)
    new = dict(metabolite="B", formula="C", charge="-1", fragment="F", fragment_formula="C",
               fragment_charge="-1", atoms="C1")
    db.write(db.merged(None,[new]),path)
    db = MethodFile(path)
    assert db.rows[0]["inchi"] == "XYZ"
    assert db.rows[1]["atoms"] == "C1"
    db.write(db.merged("B",[]),path)
    assert MethodFile(path).rows == db.rows[:1]
