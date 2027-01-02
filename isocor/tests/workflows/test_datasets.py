"""Cross-acquisition tests with analytically generated measurements."""

import csv
import json
import sys
from pathlib import Path
from itertools import product

import numpy as np
import pytest

from isocor import correct_datasets
from isocor.ui.method_editor import channel_key
from isocor.workflows.method_editor import simulate

EXAMPLE = Path(__file__).resolve().parents[3] / "examples" / "Joint_MS_MSMS"
MS, PRODUCT = EXAMPLE / "MS.tsv", EXAMPLE / "MSMS.tsv"
TR = ["13C", "15N"]
STATES = list(product(range(3), range(2)))
TRUE = np.array([1, 2, 8, 10, 7, 8]) / 36


def spectrum(path, areas, fragment=""):
    lines = ["sample\tmetabolite\tfragment\tisotopologue\tarea"]
    lines.extend(f"S1\tX\t{fragment}\t{i}\t{a}" for i, a in enumerate(areas))
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.mark.parametrize("scale", [0.001, 1, 100, 1e6])
@pytest.mark.parametrize("reverse", [True, False])
@pytest.mark.parametrize(
    "natural,purity", [(False, 1), (True, 1), (False, 0.98), (True, 0.98)]
)
def test_complementary_measurements(tmp_path, scale, reverse, natural, purity):
    # Independent Bernoulli sums for the two C sites and the N site.
    intact, fragment = np.zeros(4), np.zeros(3)
    for (c, n), fraction in zip(STATES, TRUE):
        carbon = [1.0]
        for i in range(2):
            h = purity if i < c else (0.0107 if natural else 0)
            carbon = np.convolve(carbon, [1 - h, h])
        h = purity if n else (0.00364 if natural else 0)
        intact += fraction * np.convolve(carbon, [1 - h, h])
        fragment += fraction * carbon
    jobs = [
        dict(
            measurements=spectrum(tmp_path / "ms.tsv", scale * intact),
            method=EXAMPLE / "Method.dat",
        ),
        dict(
            measurements=spectrum(tmp_path / "product.tsv", fragment, "F"),
            method=EXAMPLE / "Method.dat",
        ),
    ]
    tr = {t: dict(natural=natural, purity=[1 - purity, purity]) for t in TR}
    report = correct_datasets(jobs[::-1] if reverse else jobs, tracers=tr, fit="exact")
    if not natural and purity == 1:
        assert [r["identified"] for r in report["comparison"]] == (
            [0, 2, 6] if reverse else [2, 0, 6]
        )
    values = {r["quantity"]: r["fraction"] for r in report["results"][0]["quantities"]}
    assert [values[f"precursor/13C={c},15N={n}"] for c, n in STATES] == pytest.approx(
        TRUE, abs=1e-7
    )
    assert report["comparison"][-1]["enrichments"] == "13C, 15N"


def test_independent_and_outputs(tmp_path):
    out = tmp_path / "results"
    r = correct_datasets([MS, PRODUCT], tracers=TR, combine=False, output=out)
    assert [q["dataset"] for q in r["results"]] == ["D1", "D2"]
    assert any("upper" in q for q in r["results"][0]["quantities"])
    assert json.loads((out / "Settings.json").read_text())["combine"] is False
    for d, source in zip(["D1", "D2"], [MS, PRODUCT]):
        assert (out / d / "Measurements.tsv").read_bytes() == source.read_bytes()
        assert (out / d / "Method.dat").read_bytes() == (
            EXAMPLE / "Method.dat"
        ).read_bytes()
    with pytest.raises(ValueError, match="new results folder"):
        correct_datasets([MS], tracers=TR, output=out)


def test_different_samples_and_duplicates(tmp_path):
    other = tmp_path / "other.tsv"
    other.write_text(PRODUCT.read_text().replace("S1", "S2"))
    r = correct_datasets(
        [MS, dict(measurements=other, method=EXAMPLE / "Method.dat")], tracers=TR
    )
    assert [x["sample"] for x in r["results"]] == ["S1", "S2"]
    with pytest.raises(ValueError, match="Repeated"):
        correct_datasets([MS, MS], tracers=TR)


def test_noise(tmp_path):
    path = spectrum(tmp_path / "other.tsv", [2, 10, 17, 8])
    jobs = [MS, dict(measurements=path, method=EXAMPLE / "Method.dat")]
    with pytest.raises(ValueError, match="Inconsistent"):
        correct_datasets(jobs, tracers=TR, fit="exact")
    r = correct_datasets(jobs, tracers=TR)
    assert r["comparison"][-1]["max_relative_residual"] > 0
    assert r["comparison"][-1]["identified"] == 2


@pytest.mark.parametrize(
    "id1,id2,ok", [("", "", False), ("x", "y", False), ("x", "x", True)]
)
def test_different_charges(tmp_path, id1, id2, ok):
    jobs = []
    for i, (ident, path) in enumerate([(id1, MS), (id2, PRODUCT)], 1):
        method = tmp_path / f"{i}.dat"
        rows = (EXAMPLE / "Method.dat").read_text().splitlines()
        method.write_text(
            rows[0]
            + "\tmolecule_id\n"
            + "".join(
                row.replace("C2N\t1", f"C2N\t{i}") + "\t" + ident + "\n"
                for row in rows[1:]
            )
        )
        jobs.append(dict(method=method, measurements=path))
    if ok:
        assert correct_datasets(jobs, tracers=TR)["comparison"][-1]["identified"] == 6
    else:
        with pytest.raises(ValueError, match="molecule_id"):
            correct_datasets(jobs, tracers=TR)


def test_overlapping_fragments(tmp_path):
    # Same product formula and name, but different retained carbon sites.
    jobs = []
    for i in [1, 2]:
        method = tmp_path / f"{i}.dat"
        method.write_text(
            "name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms\n"
            + f"X\tC2\t1\tF\tC\t1\tC{i}\n"
        )
        jobs.append(
            dict(
                measurements=spectrum(tmp_path / f"{i}.tsv", [4 - i, i], "F"),
                method=method,
            )
        )
    r = correct_datasets(jobs)
    q = {x["quantity"]: x["fraction"] for x in r["results"][0]["quantities"]}
    assert q["fragment/D1/F/13C=1"] == pytest.approx(0.25)
    assert q["fragment/D2/F/13C=1"] == pytest.approx(0.5)
    assert q["precursor/enrichment/13C"] == pytest.approx(0.375)
    assert r["comparison"][-1]["identified"] == 0


def test_editor_caches_only_channels(monkeypatch):
    draft = [{"name": "X", "formula": "C", "charge": "1"}]
    settings = dict(tracers={"13C": dict(natural=False, purity=[0, 1])})
    rows = simulate(draft, settings)
    changed = dict(tracers={"13C": dict(natural=True, purity=[0.01, 0.99])})
    assert channel_key(draft, settings) == channel_key(draft, changed)
    assert channel_key(draft, settings) != channel_key(draft, dict(tracers=["15N"]))
    from isocor.workflows import method_editor as method_draft

    original = method_draft._evaluate

    def guard(path, *args, **kwargs):
        assert path is not None
        return original(path, *args, **kwargs)

    monkeypatch.setattr(method_draft, "_evaluate", guard)
    values = simulate(draft, changed, [0.5, 0.5], channels=rows)
    assert all(r["area"] == "" for r in rows)
    assert next(
        r["fraction"] for r in values if r["quantity"] == "precursor/13C=1"
    ) == pytest.approx((0.5 - 0.0107) / (0.99 - 0.0107))


@pytest.mark.parametrize("separate", [False, True])
def test_cli(tmp_path, monkeypatch, separate):
    from isocor.ui.isocorcli import start_cli

    out = tmp_path / "out"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "isocorcli",
            str(MS),
            "--add",
            str(PRODUCT),
            "-t",
            "13C",
            "-t",
            "15N",
            "-o",
            str(out),
        ]
        + (["--separate"] if separate else []),
    )
    start_cli()
    with (out / "Comparison.tsv").open() as stream:
        assert len(list(csv.DictReader(stream, delimiter="\t"))) == (
            2 if separate else 3
        )


def test_gui_dataset_switching_and_retest(tmp_path, monkeypatch):
    """Exercise native Tk controls when a display is available."""
    import time
    import tkinter as tk
    from tkinter import messagebox, filedialog
    from isocor.ui import isocorgui as gui

    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("Tk requires a display")
    errors = []
    monkeypatch.setattr(messagebox, "showerror", lambda *a, **kw: errors.append(a))
    monkeypatch.setattr(messagebox, "askokcancel", lambda *a, **kw: True)

    def wait(busy):
        deadline = time.monotonic() + 40
        root.update()
        while busy():
            assert time.monotonic() < deadline
            time.sleep(0.02)
            root.update()
        assert not errors, errors

    try:
        app = gui.GUIinterface(master=root)
        panel = app.datasets
        panel.load([MS, PRODUCT])
        app.method_controls.restore(json.loads((EXAMPLE / "Settings.json").read_text()))
        root.update()
        assert len(panel.jobs()[0]) == 2
        panel.table.selection_set("1")
        root.update()
        app.method_controls.ion.high.set(1)
        app.method_controls.ion.power.set("65500")
        panel.table.selection_set("0")
        root.update()
        jobs, settings = panel.jobs()
        assert "product" not in jobs[0]
        assert jobs[1]["product"]["resolution"] == 65500
        assert set(settings) == set(TR)
        panel.table.selection_set("1")
        root.update()
        assert app.method_controls.ion.power.get() == "65500"
        app.method_controls.ion.high.set(0)
        app.varOutputPath.set(str(tmp_path))
        app.start_process(check=True)
        wait(lambda: app._thread is not None)
        out = tmp_path / "IsoCor_results"
        assert not out.exists()
        app.start_process()
        wait(lambda: app._thread is not None)
        assert (
            json.loads((out / "Results.json").read_text())["comparison"][-1][
                "identified"
            ]
            == 6
        )
        assert (out / "Quality_control.html").is_file()
        editor = app.edit_method()
        editor.open_file(EXAMPLE / "Method.dat", "X")
        editor.run(False)
        wait(lambda: editor.busy)
        ids = editor.table.get_children()
        for row, value in zip(ids, [1000, 10000, 17000, 8000, 30, 180, 150]):
            editor.table.set(row, "Area", value)
        areas = editor.areas()
        editor.run(True)
        wait(lambda: editor.busy)
        assert editor.passed
        editor.controls.primary[2].set(1)
        assert not editor.passed and editor.test.instate(["!disabled"])
        editor.controls.primary[3][0].set(".01")
        editor.controls.primary[3][1].set(".99")
        assert editor.areas() == areas and ids == editor.table.get_children()
        assert editor.test.instate(["!disabled"])
        editor.run(True)
        wait(lambda: editor.busy)
        assert editor.passed
        for all_rows in [True, False]:
            dest = tmp_path / f"export{all_rows}.tsv"
            monkeypatch.setattr(filedialog, "asksaveasfilename", lambda **kw: str(dest))
            editor.export(all_rows)
            wait(lambda: editor.busy)
            assert not errors, errors
            with dest.open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
                assert len(rows) == 7 and all(
                    r["theoretical_mz"] and not r["area"] for r in rows
                )
        editor.controls.ion.high.set(1)
        assert editor.test.instate(["disabled"])
        panel.remove()
        root.update()
        assert not panel.frame.winfo_ismapped()
        panel.load([PRODUCT], append=True)
        assert len(panel.jobs()[0]) == 2
        app.close_measurements()
        assert not panel.items
    finally:
        if "app" in locals():
            app.logger.removeHandler(app.scroll_handler)
        root.destroy()


@pytest.mark.parametrize("label", ["Single_13C", "Multiple_13C_15N"])
@pytest.mark.parametrize(
    "ms,all_q1,selected",
    list(
        product(
            ["low_resolution", "high_resolution"],
            ["low_resolution", "high_resolution"],
            ["low_resolution", "high_Q1_low_product", "high_Q1_high_product"],
        )
    ),
)
def test_three_acquisitions(label, ms, all_q1, selected):
    """Mix independently configured MS, all-precursor and Q1-selected spectra."""
    jobs = []
    for category, mode in zip(
        ["MS", "MSMS_all_precursors", "MSMS_selected_precursors"],
        [ms, all_q1, selected],
    ):
        folder = EXAMPLE.parent / category / (label + "_" + mode)
        opts = json.loads((folder / "Settings.json").read_text())
        job = dict(measurements=folder / "Measurements.tsv")
        for stage in ("precursor", "product"):
            spec = opts[stage]
            if spec["high"]:
                job[stage] = dict(
                    model=spec["model"],
                    resolution=float(spec["resolution"]),
                    reference=float(spec["reference"]),
                )
        jobs.append(job)
    r = correct_datasets(jobs, tracers=opts["tracers"], bounds=False)
    assert len(r["comparison"]) == 4
    combined = r["comparison"][-1]
    assert combined["identified"] >= max(x["identified"] for x in r["comparison"][:-1])
    assert combined["max_relative_residual"] < 1e-6
    with (jobs[0]["measurements"].parent / "Reference" / "Truth.tsv").open() as stream:
        truth = {
            x["quantity"]: float(x["fraction"])
            for x in csv.DictReader(stream, delimiter="\t")
        }
    for q in r["results"][0]["quantities"]:
        if q["quantity"] in truth and q["status"] == "identified":
            assert q["fraction"] == pytest.approx(truth[q["quantity"]], abs=1e-6)
