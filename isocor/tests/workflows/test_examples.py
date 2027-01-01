"""Verify the documented acquisition examples against their known populations."""

import csv
import json
from pathlib import Path

import pytest

import isocor
from isocor.ui.isocorcli import start_cli

EXAMPLES = Path(__file__).resolve().parents[3] / "examples"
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
    argv = ["isocorcli", str(file), "--bounds", "-o", str(out)]
    for tracer, config in opt["tracers"].items():
        argv.extend(["-t", tracer, "-p", tracer + "=" + ",".join(map(str, config["purity"]))])
        if config["natural"]:
            argv.extend(["--natural", tracer])
    for prefix, stage in (("", opt["product"]), ("precursor-", opt["precursor"])):
        for name, value in stage.items():
            argv += ["--" + prefix + name, str(value)]
    monkeypatch.setattr("sys.argv", argv)
    start_cli()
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

def correct_channels(case):
    from collections import defaultdict
    model = isocor.GeneralizedMetaboliteCorrector(**case["configuration"])
    samples = defaultdict(list)
    for row in case["measurements"]:
        samples[row.get("sample") or "S1"].append(row)
    return model.correct_samples(samples, bounds=True)


@pytest.mark.parametrize("name", ["dual", "all", "high", "conditional", "mapped",
                                  "window", "pep", "alanine", "selected", "transmitted"])
def test_explicit_acquisition_examples(name):
    folder = Path(__file__).parents[1] / "fixtures/channels"
    case = json.loads((folder / (name + ".json")).read_text())
    result = correct_channels(case)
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


@pytest.mark.parametrize("name", ["multiple_ions", "overlapping_fragments"])
def test_channel_batches(name):
    folder = Path(__file__).parents[1] / "fixtures/channels"
    cases = json.loads((folder / (name + ".json")).read_text())
    actual = {key: correct_channels(case) for key, case in cases.items()}
    expected = json.loads((folder / (name + ".results.json")).read_text())
    for name in expected:
        for sample in expected[name]:
            a = {r["quantity"]: r for r in actual[name][sample]["quantities"]}
            for q in expected[name][sample]["quantities"]:
                if q["fraction"] is not None:
                    assert a[q["quantity"]]["fraction"] == pytest.approx(q["fraction"], abs=1e-7)
                else:
                    assert a[q["quantity"]]["fraction"] is None
