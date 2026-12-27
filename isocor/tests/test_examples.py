"""Verify the documented acquisition examples against their known populations."""

import csv
import json
from pathlib import Path

import pytest

import isocor
from isocor.ui.experiment_cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
TUTORIALS = sorted((f.parents[1] / "Settings.json" for f in EXAMPLES.glob("*/*/Reference/Truth.tsv")))

def options(settings):
    def stage(spec):
        return dict(model=spec["model"], resolution=float(spec["resolution"]),
                    reference=float(spec["reference"])) if spec["high"] else {}
    return dict(tracers=settings["tracers"], product=stage(settings["product"]),
                precursor=stage(settings["precursor"]))

@pytest.mark.parametrize("settings_path", TUTORIALS, ids=[p.parent.name for p in TUTORIALS])
def test_documented_tutorial(settings_path, tmp_path, monkeypatch):
    folder = settings_path.parent
    opt = options(json.loads(settings_path.read_text()))
    file = folder / "Measurements.tsv"
    expected = json.loads((folder / "Reference/Results.json").read_text())["X"]["S1"]
    with (folder / "Reference/Truth.tsv").open() as stream:
        truth = {r["quantity"]: float(r["fraction"])
                 for r in csv.DictReader(stream, delimiter="\t")}
    result = isocor.correct_file(file, bounds=True, **opt)["X"]["S1"]
    quantities = {r["quantity"]: r for r in result["quantities"]}
    assert result["matrix"]["rank"] == expected["matrix"]["rank"]
    assert result["composition"]["rank"] == expected["composition"]["rank"]
    for row in expected["quantities"]:
        q = quantities[row["quantity"]]
        assert q["status"] == row["status"]
        if row["fraction"] is not None:
            reference = truth.get(row["quantity"], row["fraction"])
            assert q["fraction"] == pytest.approx(reference, abs=1e-7)
        else:
            assert q["fraction"] is None
            if row["quantity"] in truth:
                assert q["lower"] - 1e-7 <= truth[row["quantity"]] <= q["upper"] + 1e-7
    # The same correction is available via the CLI. This also verifies
    # the complete documented option semantics and method copy.
    out = tmp_path / "corrected.json"
    argv = ["isocor3", str(file), "--bounds", "-o", str(out)]
    for tracer, config in opt["tracers"].items():
        argv.extend(["-t", tracer, "-p", tracer + "=" + ",".join(map(str, config["purity"]))])
        if config["natural"]:
            argv.extend(["-n", tracer])
    for prefix, stage in (("", opt["product"]), ("precursor-", opt["precursor"])):
        for name, value in stage.items():
            argv += ["--" + prefix + name, str(value)]
    monkeypatch.setattr("sys.argv", argv)
    main()
    actual = json.loads(out.read_text())["X"]["S1"]
    assert actual["quantities"] == result["quantities"]
    assert (tmp_path / "corrected_QC.html").is_file()
    assert (tmp_path / "corrected_Method.dat").read_bytes() == (folder / "Method.dat").read_bytes()

@pytest.mark.parametrize("directory,file", [('MSMS_selected_precursors/Multiple_13C_15N_alanine_low_Q1_high_product', 'Measurements.tsv'), ('MSMS_all_precursors/Single_13C_low_resolution_two_fragments', 'Measurements.tsv')])
def test_method_example(directory, file):
    folder = EXAMPLES / directory
    opt = options(json.loads((folder / "Settings.json").read_text()))
    actual = isocor.correct_file(folder / file, bounds=True, **opt)
    expected = json.loads((folder / "Reference/Results.json").read_text())
    for name in expected:
        for sample in expected[name]:
            a = {r["quantity"]: r for r in actual[name][sample]["quantities"]}
            for q in expected[name][sample]["quantities"]:
                item = a[q["quantity"]]
                if q["fraction"] is None:
                    assert item["fraction"] is None
                else:
                    assert item["fraction"] == pytest.approx(q["fraction"], abs=1e-7)

@pytest.mark.parametrize("name,config", [
    ("dual", "dual"), ("all", "dual"), ("high", "high"),
    ("conditional", "single"), ("mapped", "mapped"), ("window", "window"),
    ("pep", "pep"), ("alanine", None), ("selected", None), ("transmitted", None)
])
def test_explicit_acquisition_examples(name, config):
    from isocor.advanced import run
    from isocor.table import detect, configuration, correct
    folder = Path(__file__).parent / "fixtures/advanced"
    path = folder / (name + ".tsv")
    if config:
        result = run(folder / (config + ".json"), path, bounds=True)
    else:
        rows = detect(path)
        cfg, _ = configuration(path, rows)
        result = correct(cfg, rows, bounds=True)
    expected = json.loads((folder / (name + ".results.json")).read_text())
    for sample in expected:
        actual = {q["quantity"]: q for q in result[sample]["quantities"]}
        for q in expected[sample]["quantities"]:
            a = actual[q["quantity"]]
            assert a["status"] == q["status"]
            if q["fraction"] is not None:
                assert a["fraction"] == pytest.approx(q["fraction"], abs=1e-7)
            else:
                assert a["fraction"] is None

@pytest.mark.parametrize("directory", ["experiment", "overlap"])
def test_experiment_table(directory):
    folder = Path(__file__).parent / "fixtures" / directory
    actual = isocor.correct_file(folder / "measurements.tsv", bounds=True)
    expected = json.loads((folder / "results.json").read_text())
    for name in expected:
        for sample in expected[name]:
            a = {r["quantity"]: r for r in actual[name][sample]["quantities"]}
            for q in expected[name][sample]["quantities"]:
                if q["fraction"] is not None:
                    assert a[q["quantity"]]["fraction"] == pytest.approx(q["fraction"], abs=1e-7)
                else:
                    assert a[q["quantity"]]["fraction"] is None
