"""Exercise method lookup, reusable settings and report saving in a fresh GUI."""
import json
from pathlib import Path
import sys
import time
import tkinter as tk
from unittest.mock import patch

from isocor.ui import isocorgui as gui


def exercise(folder, filename, output):
    example = Path(__file__).resolve().parents[1] / "examples" / folder
    output = Path(output)
    root = tk.Tk()
    app = None
    try:
        with patch.object(gui.messagebox, "showerror") as error:
            app = gui.GUIinterface(master=root)
            app.open_measurements(example / filename)
            app.method_controls.restore(json.loads((example / "Settings.json").read_text()))
            app.varOutputPath.set(str(output))
            root.update()
            assert not app.method_controls.legacy_ms or app.method_controls.extra
            app.start_process()
            deadline = time.monotonic() + 30
            while app._thread is not None:
                assert time.monotonic() < deadline, "Correction did not finish"
                root.update()
                time.sleep(.025)
            root.update()
            error.assert_not_called()
            stem = Path(filename).stem
            assert (output / (stem + "_res.tsv")).exists()
            assert (output / (stem + "_QC.html")).exists()
    finally:
        if app is not None:
            app.logger.removeHandler(app.scroll_handler)
        root.destroy()


if __name__ == "__main__":
    exercise(*sys.argv[1:])
