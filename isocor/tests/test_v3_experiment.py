import sys, json, csv
import pytest
from isocor.advanced import main, ion_mz, Experiment
from isocor.experiment_file import definitions, load_batch, calculate, template, locate
from isocor.table import mode, detect

HEADER = (
    "metabolite formula charge tracers fragment fragment_formula fragment_charge atoms".replace(
        " ", "\t"
    )
    + "\n"
)
ROW = "A\tC2N\t1\t13C,15N\tF\tC2\t1\tC1,C2\n"


@pytest.fixture
def batch(tmp_path):
    d = tmp_path / "experiment.dat"
    d.write_text(HEADER + ROW)
    p = tmp_path / "signals.tsv"
    p.write_text("metabolite\tfragment\tprecursor\tproduct\tarea\nA\tF\tall\t0\t1\n")
    return d, p


@pytest.mark.parametrize("charge", [0, 0.5, True, "1", None])
def test_bad_charge(charge):
    with pytest.raises(ValueError):
        ion_mz("C", charge)


@pytest.mark.parametrize("z", [-3, -2, -1, 1, 2, 3])
def test_mass_with_derivative(z):
    assert ion_mz("C2", z, "C") == pytest.approx(
        (36 - z * 0.000548579909065) / abs(z), abs=1e-10
    )


@pytest.mark.parametrize(
    "formula,z,value",
    [
        ("C3H8NO2", 1, 90.054954922),
        ("C2H6N", 1, 44.049475617),
        ("C4H3O4", -1, 115.003682156),
    ],
)
def test_ions(formula, z, value):
    assert ion_mz(formula, z) == pytest.approx(value, abs=1e-8)


@pytest.mark.parametrize(
    "old,new",
    [
        ("C1,C2", "C1"),
        ("C1,C2", "C2,C2"),
        ("C1,C2", "C1,C3"),
        ("C2N", "CN"),
        ("13C,15N", "13C,13C"),
        ("13C,15N", ""),
        ("\t1\t", "\t0\t"),
        ("fragment_formula", "bad"),
        ("atoms", "charge"),
        ("F", "MS"),
    ],
)
def test_invalid(batch, old, new):
    d, p = batch
    d.write_text((HEADER + ROW).replace(old, new))
    with pytest.raises(ValueError):
        load_batch(p)


@pytest.mark.parametrize(
    "old,new",
    [
        ("A", "X"),
        ("F", "G"),
        ("all", ""),
        ("all", "@26"),
        ("all", "~gate"),
        ("area", "abundance"),
        ("all", "all\tx"),
    ],
)
def test_bad_channel(batch, old, new):
    d, p = batch
    p.write_text(p.read_text().replace(old, new))
    with pytest.raises(ValueError):
        load_batch(p)


@pytest.mark.parametrize("selected", [True, False])
def test_design(batch, selected):
    d, p = batch
    rows = template(d, selected)
    assert len(rows) == (6 if selected else 3)
    assert mode(rows).endswith(
        "Selected precursors" if selected else "All precursor masses"
    )
    with p.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    report = calculate(load_batch(p), assess=True)["A"]["S1"]
    assert report["states"] == 6 and report["rank"] == len(rows)


def test_joint(batch):
    d, p = batch
    d.write_text(HEADER + ROW + "A\tC2N\t1\t13C,15N\tG\tCN\t1\tC2,N1\n")
    e = Experiment(**definitions(d)["A"])
    assert e.kept["F"] & e.kept["G"] == {"C2"}
    assert len(e.states) == 8


def test_cli(batch, monkeypatch):
    d, p = batch

    def run(src, dest, *args):
        path = p.parent / dest
        monkeypatch.setattr(sys, "argv", ["isocor3", str(src), "-o", str(path), *args])
        main()
        return path.read_text()

    assert "M+3" in run(d, "template.tsv", "--template", "--selected")
    d.write_text(
        "name\tformula\tcharge\ttracers\tnatural_13C\tpurity_13C\nA\tC\t-1\t13C\tno\t0.1,0.9\n"
    )
    p.write_text("metabolite\tisotopologue\tarea\nA\t0\t55\nA\t1\t45\n")
    assert json.loads(run(p, "check.json", "--assess"))["A"]["S1"]["rank"] == 2
    assert "identified" in run(p, "out.tsv")
    q = json.loads(run(p, "out.json", "--bounds"))["A"]["S1"]["quantities"]
    assert next(
        x["fraction"] for x in q if x["quantity"] == "precursor/13C=1"
    ) == pytest.approx(0.5)
    with pytest.raises(ValueError):
        run(p, p.name)


def test_legacy(batch):
    d, p = batch
    d.unlink()
    p.write_text("sample\tmetabolite\tisotopologue\tarea\nS1\tA\t0\t1\n")
    assert locate(p) is None and detect(p) is None


def test_public_api_without_files():
    from isocor import Experiment as Model, ion_mz as mass

    assert Model is Experiment and mass is ion_mz
    # A pure tracer and light background give one unit response in
    # the channel matching each label count, with no cross-contribution.
    e = Model("C", {"13C": {"natural": False}})
    rows = list(e.template())
    assert e.matrix(rows).tolist() == [[1, 0], [0, 1]]
    for r, area in zip(rows, [75, 25]):
        r["area"] = area
    result = e.correct(rows)
    assert next(
        q["fraction"]
        for q in result["quantities"]
        if q["quantity"] == "precursor/enrichment/13C"
    ) == pytest.approx(0.25)


def test_public_file_api(batch):
    from isocor import correct_file

    d, p = batch
    assert correct_file(p, assess=True)["A"]["S1"]["states"] == 6
    assert correct_file(p, bounds=True) == calculate(load_batch(p), bounds=True)
