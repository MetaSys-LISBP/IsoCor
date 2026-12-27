import csv, sys
import pytest
import isocor
from isocor.file_io import save, read
from isocor.ui.isocorcli import start_cli


@pytest.fixture
def method(tmp_path):
    p = tmp_path / "Method.dat"
    p.write_text(
        "name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms\tinchi\tfragment_inchi\nX\tCN\t1\tF\tC\t1\tC1\tparent\tfragment\n"
    )
    return p


@pytest.mark.parametrize("mode", ["MS", "all", "selected"])
@pytest.mark.parametrize("dual", [False, True])
@pytest.mark.parametrize("high", [False, True])
def test_acquisition(method, mode, dual, high):
    if mode == "MS":
        method.write_text("name\tformula\tcharge\tinchi\nX\tCN\t1\tparent\n")
    t = {"13C": {"natural": False}}
    if dual:
        t["15N"] = {"natural": False}
    opts = dict(tracers=t, product={"resolution": 60000} if high else {})
    rows = isocor.measurements_template(method, selected=mode == "selected", **opts)
    assert all(not r["sample"] and not r["area"] for r in rows)
    assert all(("precursor_isotopologue" in r) == (mode == "selected") for r in rows)
    assert all(("mz" in r) == high for r in rows)
    for r in rows:
        r.update(sample="S1", area=1)
    file = method.parent / "test.tsv"
    save(file, rows)
    out = method.parent / "test_res.tsv"
    result = isocor.correct_file(file, output=out, **opts)["X"]["S1"]
    assert (method.parent / "test_Method.dat").read_bytes() == method.read_bytes()
    assert (method.parent / "test_Isotopes.dat").is_file()
    assert (method.parent / "test.log").is_file()
    quantities = {r["quantity"]: r for r in result["quantities"]}
    if dual and mode == "MS" and not high:
        assert " | " in quantities["precursor/M+1"]["isotopic_inchi"]
        assert quantities["precursor/13C=1,15N=0"]["fraction"] is None
    elif dual and mode == "all":
        assert quantities["precursor/enrichment/15N"]["fraction"] is None
    elif dual:
        assert quantities["precursor/13C=1,15N=1"]["fraction"] == pytest.approx(0.25)
        assert (
            quantities["precursor/13C=1,15N=1"]["isotopic_inchi"]
            == "parent/a(C1+1),(N1+1)"
        )
    if mode == "selected":
        q = next(v for k, v in quantities.items() if k.startswith("transition/"))
        assert q["precursor_isotopic_inchi"].startswith("parent/a")
        assert q["isotopic_inchi"].startswith("fragment/a")
    if mode != "MS" or not dual or high:
        assert quantities["precursor/enrichment/13C"]["fraction"] == pytest.approx(
            0.5, abs=0.01
        )


def test_cli_template(method, monkeypatch):
    file = method.parent / "signals.tsv"
    out = method.parent / "result.tsv"
    args = [
        "-t",
        "13C",
        "-t",
        "15N",
        "--natural",
        "13C",
        "-p",
        "13C=0.01,0.99",
        "--resolution",
        "70000",
    ]
    monkeypatch.setattr(
        sys,
        "argv",
        ["isocorcli", str(method), "--template", "--selected", "-o", str(file)] + args,
    )
    start_cli()
    rows = read(file)
    save(file, [dict(r, sample="S1", area="10") for r in rows])
    monkeypatch.setattr(sys, "argv", ["isocorcli", str(file), "-o", str(out)] + args)
    start_cli()
    assert "isotopic_inchi" in read(out)[0]


def test_index_equivalence(method):
    method.write_text("name\tformula\tcharge\nX\tC3\t1\n")
    rows = isocor.measurements_template(method)
    c = isocor.MetaboliteCorrectorFactory("C3", "13C")
    assert [r["isotopic_inchi"] for r in rows] == c.isotopic_inchi


def test_bad_mass(method):
    p = method.parent / "areas.tsv"
    p.write_text("sample\tmetabolite\tfragment\tmz\tarea\nS1\tX\tF\t1000\t1\n")
    with pytest.raises(ValueError, match="Unmatched"):
        isocor.correct_file(p)
