"""File selection and numerical inputs to the method editor's interval display."""
from pathlib import Path
import csv
import json
import pytest
from isocor.ui.input_files import locate_method, method_ions, reference_file
from isocor.workflows.method_editor import MethodFile, simulate
from isocor.ui.fraction_ranges import distributions

@pytest.mark.parametrize("filename", ["Method.dat", "metabolites.dat", "Metabolite.dat", "METABOLITES.DAT"])
def test_discovery_and_editing(tmp_path, filename):
    other = tmp_path / "defaults"
    other.mkdir()
    (other/"Method.dat").touch()
    target = tmp_path / filename
    target.write_text("name\tformula\tcharge\tinchi\nA\tCN\t1\tX\n")
    assert locate_method(tmp_path/"areas.tsv", other) == target
    assert method_ions(target) == {("A", "MS")}
    db = MethodFile(target)
    db.write(db.merged(None, [dict(name="B", formula="C", charge="-1")]), target)
    assert MethodFile(target).rows[0]["inchi"] == "X"
    (tmp_path/"Method.dat").touch()
    assert locate_method(tmp_path/"areas.tsv", other).name == "Method.dat"

@pytest.mark.parametrize("kind", ["Isotopes.dat", "Derivatives.dat"])
def test_separate_locations(tmp_path, kind):
    home = tmp_path / "home"
    home.mkdir()
    (home/kind).touch()
    method = tmp_path / "method.tsv"
    assert reference_file(kind, method, home, {}) == home/kind
    (tmp_path/kind).touch()
    assert reference_file(kind, method, home, {}) == tmp_path/kind
    assert reference_file(kind, method, home, {kind:home/"custom"}) == home/"custom"

@pytest.mark.parametrize("selected", [False, True])
def test_fraction_ranges_match_reference(selected):
    folder = Path(__file__).parents[3]/"examples"/("MSMS_selected_precursors" if selected else "MS")/"Multiple_13C_15N_low_resolution"
    ts = json.loads((folder/"Settings.json").read_text())["tracers"]
    with (folder/"Measurements.tsv").open() as f:
        areas = [r["area"] for r in csv.DictReader(f, delimiter="\t")]
    rows = simulate(MethodFile(folder/"Method.dat").rows, dict(tracers=ts, selected=selected), areas)
    groups = distributions(rows)
    assert set(groups) == ({"precursor", "fragment/F"} if selected else {"precursor"})
    assert len(groups["precursor"]) == 6
    with (folder/"Reference"/"Results.tsv").open() as f:
        ref = {r["quantity"]: r for r in csv.DictReader(f, delimiter="\t")}
    for series in groups.values():
        for label, row in series:
            for field in (["fraction"] if selected else ["lower", "upper"]):
                assert row[field] == pytest.approx(float(ref[row["quantity"]][field]), abs=1e-9)

@pytest.mark.parametrize("with_derivative", [False, True])
def test_optional_named_derivative(tmp_path, with_derivative):
    from isocor.workflows.file_correction import run_method
    method = tmp_path / "Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    custom = tmp_path / "tables" / "Adducts.tsv"
    if with_derivative:
        custom.parent.mkdir()
        custom.write_text("name\tformula\nAdduct\tC\n")
    measurement = tmp_path / "test.tsv"
    header = "sample\tmetabolite\tisotopologue\tarea"
    if with_derivative:
        measurement.write_text(header+"\tderivative\nS\tX\t0\t9893\tAdduct\nS\tX\t1\t107\tAdduct\n")
    else:
        measurement.write_text(header+"\nS\tX\t0\t9893\nS\tX\t1\t107\n")
    results = run_method(measurement, method, tmp_path/"test_res.tsv",
                         database_files={"Derivatives.dat":custom})
    rows = next(iter(results.values()))["S"]["quantities"]
    fraction = next(r["fraction"] for r in rows if r["quantity"] == "precursor/13C=1")
    assert fraction == pytest.approx(0 if with_derivative else 0.0107, abs=1e-8)
    copy = tmp_path / "test_Derivatives.dat"
    assert copy.exists() == with_derivative
    if with_derivative:
        assert copy.read_bytes() == custom.read_bytes()
