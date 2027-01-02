"""Stop a design evaluation that never reaches a cooperative checkpoint."""
from pathlib import Path
import subprocess
import sys
import time
from tempfile import TemporaryDirectory
import tkinter as tk
from unittest.mock import patch

from isocor.ui import _editor_worker, isocorgui


root = tk.Tk()
app = isocorgui.GUIinterface(root)


def until(predicate, seconds=30):
    end = time.monotonic() + seconds
    while not predicate():
        root.update()
        time.sleep(.01)
        assert time.monotonic() < end, "Design evaluation did not respond"
    root.update()


with TemporaryDirectory() as folder, patch.object(isocorgui.messagebox, "showerror") as error:
    marker = Path(folder) / "started"

    def blocked_worker():
        return subprocess.Popen(
            [sys.executable, "-c",
             "import sys, time, pathlib; sys.stdin.buffer.readline(); "
             "pathlib.Path(sys.argv[1]).touch(); time.sleep(120)", str(marker)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    designer = app.design_method()
    path = Path("examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Method.dat")
    with patch.object(isocorgui.filedialog, "askopenfilename", return_value=path):
        designer.load()
    designer.modify("add", False)
    original = list(designer.candidates)
    with patch.object(_editor_worker, "start", blocked_worker):
        designer.run.invoke()
        child = designer._job.process
        until(marker.exists)
        assert designer.busy and designer.run.cget("text") == "Stop"
        assert designer.mode.instate(["disabled"])
        assert designer.activity.winfo_ismapped()
        designer.run.invoke()
        assert not designer.busy and designer.mode.instate(["readonly", "!disabled"])
        assert designer.candidates == original and designer.report is None
        until(lambda: child.poll() is not None, 5)
    designer.run.invoke()
    until(lambda: not designer.busy)
    assert designer.report and designer.candidates == original
    assert not error.called, error.call_args
    designer._job.stop()
    marker.unlink()
    with patch.object(_editor_worker, "start", blocked_worker):
        designer.run.invoke()
        child = designer._job.process
        until(marker.exists)
        root.destroy()
        child.wait(timeout=5)
