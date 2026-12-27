"""Exercise automatic and explicit method selection with separate reference files."""
import csv
import json
from pathlib import Path
import tempfile
import tkinter as tk
from unittest.mock import patch
import numpy as np
from isocor.ui import isocorgui as gui

root = tk.Tk()
app = gui.GUIinterface(root)
examples = Path(__file__).resolve().parents[1] / 'examples' / 'MS'
with tempfile.TemporaryDirectory() as tmp, patch.object(gui.messagebox, 'showerror') as error:
    folder = Path(tmp)
    for mode in ('low', 'high'):
        sample = examples / f'Single_13C_fumarate_{mode}_resolution'
        path = folder / 'My method.tsv'
        path.write_bytes((sample / 'Metabolites.dat').read_bytes())
        with patch.object(gui.filedialog, 'askopenfilename', return_value=str(path)):
            app.select_database('Method.dat')
        assert app.method_controls.method == path
        app.open_measurements(sample / 'Measurements.tsv')
        app.method_controls.restore(json.loads((sample / 'Settings.json').read_text()))
        assert app.method_controls.legacy_ms
        app.varOutputPath.set(tmp)
        app.process()
        assert not error.called, error.call_args
        def values(file):
            with file.open() as stream:
                return [float(r['isotopologue_fraction']) for r in csv.DictReader(stream, delimiter='\t')]
        np.testing.assert_allclose(values(folder/'Measurements_res.tsv'), values(sample/'Reference/Results.tsv'), atol=1e-6)
        assert (folder/'Measurements_Method.dat').read_bytes() == path.read_bytes()
        assert not (folder/'Measurements_Derivatives.dat').exists()
        app.close_measurements()
        app.select_database()
    # A single, non-labelable adduct carbon gives the M+1 satellite.
    # After correction the measured carbon should be entirely unlabeled.
    refs = folder / 'standards'
    refs.mkdir()
    deriv = refs / 'Custom.dat'
    deriv.write_text("name\tformula\nAdduct\tC\n")
    method = folder / "Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    with patch.object(gui.filedialog, 'askopenfilename', return_value=str(deriv)):
        app.select_database('Derivatives.dat')
    file = folder / 'adduct.tsv'
    file.write_text("sample\tmetabolite\tderivative\tisotopologue\tarea\n"
                    "S\tX\tAdduct\t0\t9893\nS\tX\tAdduct\t1\t107\n")
    app.open_measurements(file)
    app.chVarHR.set(0)
    app.process()
    assert not error.called, error.call_args
    np.testing.assert_allclose(values(folder/'adduct_res.tsv'), [1, 0], atol=1e-6)
    assert (folder/'adduct_Derivatives.dat').read_bytes() == deriv.read_bytes()
    assert str(deriv.resolve()) in app.method_controls.database_paths()
root.destroy()
print("Method and derivative selection passed")
