"""GUI check: one faulty or unfittable sample does not block the others."""
import shutil
import sys
import tempfile
import time
import tkinter as tk
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from isocor.ui import isocorgui as gui

sys.path.insert(0, str(Path(__file__).parents[1] / "isocor" / "tests" / "workflows"))
from test_partial_batches import method_files  # noqa: E402

EXAMPLE = Path(__file__).parents[1] / "examples/MS/Single_13C_fumarate_low_resolution"
reference = pd.read_csv(EXAMPLE / "Reference/Results.tsv", sep="\t")
lines = (EXAMPLE / "Measurements.tsv").read_text().splitlines()

root = tk.Tk()
app = gui.GUIinterface(root)
for variant in ("missing middle", "relabelled out of range", "duplicate",
                "missing last", "shuffled"):
    folder = Path(tempfile.mkdtemp()) / "example"
    shutil.copytree(EXAMPLE, folder)
    other = [line.replace("Sample_1", "Other").split("\t") for line in lines[1:]]
    if variant == "missing middle":
        del other[1]
    elif variant == "relabelled out of range":
        other[1][3] = "5"
    elif variant == "duplicate":
        other[1][3] = "2"
    elif variant == "missing last":
        del other[4]
    elif variant == "shuffled":
        other.reverse()
    measurements = folder / "Measurements.tsv"
    measurements.write_text("\n".join(lines + ["\t".join(r) for r in other]) + "\n")

    def start():
        app.start_process()
        root.after(100, poll)

    def poll():
        if app._thread is None:
            root.quit()
        else:
            root.after(50, poll)

    with patch.object(gui.messagebox, "showerror") as error:
        app.open_measurements(measurements)
        root.after(100, start)
        limit = root.after(60000, root.quit)
        root.mainloop()
        root.after_cancel(limit)
        root.update()
    assert not error.called, (variant, error.call_args)
    result = pd.read_csv(folder / "Measurements_res.tsv", sep="\t")
    good = result[result["sample"] == "Sample_1"]["isotopologue_fraction"]
    assert (abs(good.values - reference["isotopologue_fraction"].values) < 1e-6).all()
    other_result = result[result["sample"] == "Other"]["isotopologue_fraction"]
    log = (folder / "Measurements.log").read_text()
    report = (folder / "Measurements_QC.html").read_text(encoding="utf-8")
    assert "Other" in report, variant
    if variant == "shuffled":
        assert (abs(other_result.values - reference["isotopologue_fraction"].values)
                < 1e-6).all()
        assert "errors: 0" in log
    else:
        assert other_result.isna().all(), variant
        assert "errors: 1" in log, (variant, log)
    app.close_measurements()
    print(variant, "ok")
print("Classic MS incomplete samples passed")

# Method-based data: a sample that cannot be fitted must not stop the others.
folder = Path(tempfile.mkdtemp())
measurements = method_files(folder, ("good1", "bad", "good2"))


def poll_method():
    if app._thread is None:
        root.quit()
    else:
        root.after(50, poll_method)


def start_method():
    app.start_process()
    root.after(100, poll_method)


with patch.object(gui.messagebox, "showerror") as error:
    app.open_measurements(measurements)
    root.after(200, start_method)
    limit = root.after(60000, root.quit)
    root.mainloop()
    root.after_cancel(limit)
    root.update()
assert not error.called, error.call_args
result = pd.read_csv(folder / "measurements_res.tsv", sep="\t")
assert set(result["sample"]) == {"good1", "bad", "good2"}
assert result[result["sample"] == "bad"]["fraction"].isna().all()
assert result[result["sample"] == "good1"]["fraction"].notna().any()
report = (folder / "measurements_QC.html").read_text(encoding="utf-8")
assert "Not corrected" in report
root.destroy()
print("Unfittable method-based sample passed")
