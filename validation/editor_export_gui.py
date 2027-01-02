"""Both template exports run outside Tk and never publish a stopped calculation."""
import json
from pathlib import Path
import subprocess
import sys
import time
import tkinter as tk
from tempfile import TemporaryDirectory
from unittest.mock import patch

from isocor import measurements_template
from isocor.file_io import read, save
from isocor.ui import _editor_worker, isocorgui
from isocor.ui.method_editor import MODES

root = tk.Tk()
app = isocorgui.GUIinterface(root)


def until(predicate, seconds=30):
    end = time.monotonic() + seconds
    while not predicate():
        root.update()
        time.sleep(.01)
        assert time.monotonic() < end, "Editor export did not respond"
    root.update()


with TemporaryDirectory() as folder, patch.object(isocorgui.messagebox, "showerror") as error:
    folder = Path(folder)
    marker = folder / "started"

    def blocked_worker():
        """A child that cannot reach a safe stopping point."""
        return subprocess.Popen(
            [sys.executable, "-c",
             "import sys, time, pathlib; sys.stdin.buffer.readline(); "
             "pathlib.Path(sys.argv[1]).touch(); time.sleep(120)", str(marker)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    example = Path("examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution")
    method = folder / "Method.dat"
    rows = read(example / "Method.dat")
    # Include another metabolite and an intact ion in the same saved method.
    save(method, rows + [dict(name="Y", formula="CN", charge="1")])
    editor = app.edit_method()
    editor.open_file(method, "X")
    editor.controls.restore(json.loads((example / "Settings.json").read_text()))
    editor.vars["mode"].set(MODES[2])
    editor.build.invoke()
    until(lambda: not editor.busy)
    editor.test.invoke()
    until(lambda: not editor.busy)
    assert editor.passed and editor.results.get_children(), error.call_args
    state = editor.passed, editor.draft(), editor.areas(), editor.controls.snapshot()

    options = editor.controls.settings(template=True)
    options["tracers"] = list(options["tracers"])
    expected = measurements_template(method, selected=True, **options)
    for whole in (False, True):
        dest = folder / f"Export-{whole}.tsv"
        dest.write_text("Previously saved result")
        editor._end_worker()
        with patch.object(isocorgui.filedialog, "asksaveasfilename", return_value=str(dest)):
            with patch.object(_editor_worker, "start", blocked_worker):
                editor.export(whole)
                child = editor._worker
                until(marker.exists)
                assert editor.busy and editor.export_stop.winfo_ismapped()
                assert editor.export_stop.cget("text") == "Stop"
                assert not editor.export_menu.winfo_ismapped()
                assert editor.pick.instate(["disabled"])
                assert editor.build.instate(["disabled"])
                assert editor.commit.instate(["disabled"])
                # A second export cannot replace the pending job.
                editor.export(whole)
                assert child is editor._worker
                editor.export_stop.invoke()
                root.update()
                assert not editor.busy and editor.export_menu.winfo_ismapped()
                assert editor.pick.instate(["readonly", "!disabled"])
                assert editor.commit.instate(["!disabled"])
                assert dest.read_text() == "Previously saved result"
                until(lambda: child.poll() is not None, 5)
            marker.unlink()
            assert state == (editor.passed, editor.draft(), editor.areas(), editor.controls.snapshot())
            editor.export(whole)
            until(lambda: not editor.busy)
        assert not error.called, error.call_args
        reference = folder / "reference.tsv"
        save(reference, [r for r in expected if whole or r["metabolite"] == "X"])
        assert dest.read_bytes() == reference.read_bytes()
        assert all(not row["area"] and not row["sample"] for row in read(dest))
        assert state == (editor.passed, editor.draft(), editor.areas(), editor.controls.snapshot())

    # Cancelling the save dialog must not launch even a fresh worker.
    editor._end_worker()
    with patch.object(isocorgui.filedialog, "asksaveasfilename", return_value=""), \
            patch.object(_editor_worker, "start") as start:
        editor.export(False)
        start.assert_not_called()
    assert not editor.busy

    # A saved method changed outside the editor must be reloaded.
    original = method.read_bytes()
    method.write_bytes(original + b"\n")
    editor.export(True)
    assert "Reload" in error.call_args[0][1] and not editor.busy
    assert error.call_count == 1
    method.write_bytes(original)

    # Closing the main application while an export is blocked also kills
    # the subprocess and never changes the already exported file.
    previous = dest.read_bytes()
    with patch.object(isocorgui.filedialog, "asksaveasfilename", return_value=str(dest)), \
            patch.object(_editor_worker, "start", blocked_worker):
        editor.export(True)
        child = editor._worker
        until(marker.exists)
        root.destroy()
        child.wait(timeout=5)
        assert dest.read_bytes() == previous
