"""A sample that cannot be fitted must not stop the other samples of a batch."""
import csv
import json

import numpy as np
import pytest

import isocor
from isocor import GeneralizedMetaboliteCorrector
from isocor.ui.isocorcli import start_cli

FRAGMENTS = {"MS": dict(formula="C3", charge=1),
             "F12": dict(formula="C2", charge=1, atoms=["C1", "C2"]),
             "F23": dict(formula="C2", charge=1, atoms=["C2", "C3"])}
TRACERS = {"13C": {"natural": True}}
# With conditional_fit=exact the second sample cannot be fitted.
BAD = {"MS": [13678.399889, 729355.120723, 178999.966323, 85087.867121],
       "F12": [728202.083528, 153743.983845, 112643.982931],
       "F23": [13709.118318, 838221.172454, 158060.387150]}


def measurements(samples):
    """Rows of the requested samples; "good" ones are exactly consistent."""
    e = GeneralizedMetaboliteCorrector("C3", TRACERS, fragments=FRAGMENTS)
    channels = list(e.template())
    good = e.matrix(channels) @ np.full(len(e.states), 1e5 / len(e.states))
    rows = []
    for sample in samples:
        for channel, value in zip(channels, good):
            fragment, index = channel["fragment"], int(channel["product"][2:])
            rows.append(dict(
                sample=sample, metabolite="X", fragment=fragment,
                precursor="all", product=channel["product"], isotopologue=index,
                area=BAD[fragment][index] if sample.startswith("bad") else value))
    return rows


def write_tsv(path, rows, columns):
    with path.open("w", newline="") as handle:
        out = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        out.writeheader()
        out.writerows(rows)
    return path


def method_files(folder, samples, name="Method.dat"):
    (folder / name).write_text(
        "name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms\t"
        "conditional_fit\n" + "".join(
            f"X\tC3\t1\t{row}\texact\n"
            for row in ("MS\t\t\t", "F12\tC2\t1\tC1,C2", "F23\tC2\t1\tC2,C3")))
    rows = measurements(samples)
    for row in rows:
        row["fragment"] = "" if row["fragment"] == "MS" else row["fragment"]
    return write_tsv(folder / "measurements.tsv", rows,
                     ["sample", "metabolite", "fragment", "isotopologue", "area"])


def check(results):
    assert results["good1"]["fit"] == results["good2"]["fit"] == "conditional exact"
    failed = results["bad"]
    assert failed["fit"] == "not corrected"
    assert "Inconsistent" in failed["error"]
    assert failed["quantities"]
    assert all(q["fraction"] is None and q["status"] == "not corrected"
               for q in failed["quantities"])


SAMPLES = ("good1", "bad", "good2")


@pytest.mark.parametrize("name", ["Method.dat", "Custom_method.dat"])
def test_method_files(name, tmp_path):
    path = method_files(tmp_path, SAMPLES, name)
    results = isocor.correct_file(path, method=tmp_path / name, tracers=TRACERS)
    check(results["X"])


def test_command_line_writes_all_samples(tmp_path, monkeypatch, capsys):
    path = method_files(tmp_path, SAMPLES)
    out = tmp_path / "out.tsv"
    monkeypatch.setattr("sys.argv", ["isocorcli", str(path), "--natural", "13C", "-o", str(out)])
    start_cli()
    with out.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {r["sample"] for r in rows} == set(SAMPLES)
    assert all(r["fraction"] == "" for r in rows if r["sample"] == "bad")
    assert "X, bad — not corrected" in capsys.readouterr().err
    report = (tmp_path / "out_QC.html").read_text(encoding="utf-8")
    assert "Not corrected" in report and "Inconsistent" in report


def test_in_memory_batch():
    from collections import defaultdict
    e = GeneralizedMetaboliteCorrector("C3", TRACERS, fragments=FRAGMENTS,
                                      conditional_fit="exact")
    samples = defaultdict(list)
    for row in measurements(SAMPLES):
        samples[row["sample"]].append(row)
    check(e.correct_samples(samples))


def test_joint_correction(tmp_path):
    path = method_files(tmp_path, SAMPLES)
    folder = tmp_path / "results"
    report = isocor.correct_datasets(
        [path], tracers=TRACERS, fit="exact", output=folder)
    results = {r["sample"]: r for r in report["results"]}
    check(results)
    assert (folder / "Quality_control.html").is_file()


@pytest.mark.parametrize("samples", [("bad",), ("bad1", "bad2")])
def test_error_when_nothing_can_be_corrected(samples, tmp_path):
    path = method_files(tmp_path, samples)
    out = tmp_path / "out.tsv"
    with pytest.raises(ValueError, match="Inconsistent"):
        isocor.correct_file(path, tracers=TRACERS, output=out)
    with pytest.raises(ValueError, match="Inconsistent"):
        isocor.correct_datasets([path], tracers=TRACERS, fit="exact")
    assert not out.exists()
