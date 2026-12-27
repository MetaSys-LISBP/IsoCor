"""Check file routing and preservation of the active GUI on invalid input."""

from pathlib import Path
import tkinter as tk
from unittest.mock import patch
from isocor.ui import isocorgui as gui
import json

root = tk.Tk()
app = gui.GUIinterface(root)
base = Path(__file__).resolve().parents[1]
fixtures = base / "isocor/tests/fixtures"
with patch.object(gui.messagebox, "showerror") as error:
    for path in sorted((base / "examples").glob("*/*/Measurements.tsv")):
        app.open_measurements(path)
        root.update()
        app.method_controls.restore(
            json.loads((path.parent / "Settings.json").read_text())
        )
        root.update()
        assert app.classic.winfo_ismapped()
        assert app.varInputPath.get() == str(path)
        assert not error.called, error.call_args
    table = app.method_controls.table
    previous = table.get_children()
    for bad in [
        *path.parent.glob("Reference/*.tsv"),
        fixtures / "experiment/measurements.tsv",
        fixtures / "overlap/measurements.tsv",
        fixtures / "advanced/alanine.tsv",
    ]:
        with patch.object(gui.filedialog, "askopenfilenames", return_value=(str(bad),)):
            app.loadData()
        assert error.called, bad
        error.reset_mock()
        assert app.varInputPath.get() == str(path) and table.get_children() == previous
    for kind in ("Method.dat", "Isotopes.dat", "Derivatives.dat"):
        with patch.object(
            gui.filedialog, "askopenfilename", return_value=str(path.parent / kind)
        ):
            app.select_database(kind)
        assert not error.called, error.call_args
        assert app.db_files[kind] == path.parent / kind
    app.select_database()
    assert not app.db_files
    app.close_measurements()
    assert not app.varInputPath.get()
root.destroy()
print("GUI file loading passed")
