"""Classic MS files: samples with inconsistent isotopologue indices."""
import csv
import io
from pathlib import Path

import pytest

from isocor.ui.isocorcli import start_cli

EXAMPLE = Path(__file__).parents[3] / "examples/MS/Single_13C_fumarate_low_resolution"


def rows_with_second_sample(variant):
    with (EXAMPLE / "Measurements.tsv").open(newline="") as handle:
        good = list(csv.DictReader(handle, delimiter="\t"))
    other = [dict(r, sample="Other") for r in good]
    index = {r["isotopologue"]: r for r in other}
    if variant == "missing middle":
        other.remove(index["1"])
    elif variant == "relabelled out of range":
        index["1"]["isotopologue"] = "5"
    elif variant == "duplicate":
        index["1"]["isotopologue"] = "2"
    elif variant == "missing last":
        other.remove(index["4"])
    elif variant == "fractional":
        index["1"]["isotopologue"] = "1.5"
    elif variant == "negative":
        index["1"]["area"] = "-1"
    elif variant == "zero total":
        for row in other:
            row["area"] = "0"
    elif variant == "nonnumeric":
        index["1"]["area"] = "bad"
    elif variant == "shuffled":
        other.reverse()
    return good + other


def correct(rows, folder, monkeypatch, capsys):
    path = folder / "measurements.tsv"
    with path.open("w", newline="") as handle:
        out = csv.DictWriter(handle, rows[0].keys(), delimiter="\t")
        out.writeheader()
        out.writerows(rows)
    arguments = ["isocorcli", str(path), "-t", "13C"]
    for flag, name in (("-M", "Metabolites.dat"), ("-D", "Derivatives.dat"),
                       ("-I", "Isotopes.dat")):
        arguments += [flag, str(EXAMPLE / name)]
    monkeypatch.setattr("sys.argv", arguments)
    capsys.readouterr()
    start_cli()
    printed = capsys.readouterr()
    table = list(csv.DictReader(io.StringIO(printed.out), delimiter="\t"))
    return table, printed.err


def fractions(table, sample):
    return [float(r["isotopologue_fraction"] or "nan") for r in table if r["sample"] == sample]


def reference():
    with (EXAMPLE / "Reference/Results.tsv").open(newline="") as handle:
        return [float(r["isotopologue_fraction"])
                for r in csv.DictReader(handle, delimiter="\t")]


@pytest.mark.parametrize("variant", [
    "missing middle", "relabelled out of range", "duplicate", "missing last",
    "fractional", "negative", "zero total", "nonnumeric"])
def test_only_the_faulty_sample_fails(variant, tmp_path, monkeypatch, capsys):
    table, log = correct(rows_with_second_sample(variant), tmp_path, monkeypatch, capsys)
    assert fractions(table, "Sample_1") == pytest.approx(reference())
    # No corrected value may be reported for the faulty sample.
    assert fractions(table, "Other") and all(f != f for f in fractions(table, "Other"))
    assert "errors: 1" in log


def test_row_order_does_not_matter(tmp_path, monkeypatch, capsys):
    table, log = correct(rows_with_second_sample("shuffled"), tmp_path, monkeypatch, capsys)
    assert fractions(table, "Other") == pytest.approx(reference())
    assert "errors: 0" in log

def test_blank_measurement_rows(tmp_path, monkeypatch, capsys):
    rows = rows_with_second_sample("shuffled")
    rows += [dict.fromkeys(rows[0], ""), dict.fromkeys(rows[0], " ")]
    table, log = correct(rows, tmp_path, monkeypatch, capsys)
    assert {r["sample"] for r in table} == {"Sample_1", "Other"}
    assert fractions(table, "Sample_1") == pytest.approx(reference())
    assert "errors: 0" in log


def test_partially_empty_row_is_not_ignored(tmp_path):
    from isocor.ui.isocordb import EnvComputing
    p = tmp_path / "data.tsv"
    p.write_text("sample\tmetabolite\tderivative\tisotopologue\tarea\n"
                 "S\tX\t\t0\t1\n\tX\t\t1\t1\n")
    with pytest.raises(ValueError, match="Missing sample"):
        EnvComputing().registerDatafile(p)
