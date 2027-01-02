"""Stop an editor calculation even when the child never checks for cancellation."""
from pathlib import Path
import subprocess
import sys
import time
import tkinter as tk
from tkinter import ttk
from tempfile import TemporaryDirectory
from unittest.mock import patch

from isocor.ui import _editor_worker, isocorgui


def until(predicate, timeout=20):
    end = time.monotonic() + timeout
    while not predicate():
        root.update()
        time.sleep(.01)
        assert time.monotonic() < end, "Editor did not complete the requested operation"
    root.update()


def blocked_worker():
    # Acknowledge a real request and block without any IsoCor checkpoint.
    return subprocess.Popen(
        [sys.executable, "-c",
         "import sys, time, pathlib; sys.stdin.buffer.readline(); "
         "pathlib.Path(sys.argv[1]).touch(); time.sleep(120)", str(marker)],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE)


def assert_locked(active):
    pending = list(editor._input_panels)
    while pending:
        widget = pending.pop()
        pending.extend(widget.winfo_children())
        if isinstance(widget, (ttk.Entry, ttk.Button, ttk.Checkbutton, ttk.Menubutton)):
            assert widget.instate(["!disabled" if widget is active else "disabled"]), widget
    assert active.cget("text") == "Stop"
    assert editor.activity.winfo_ismapped()
    assert editor.busy and not editor.passed


root = tk.Tk()
app = isocorgui.GUIinterface(root)
with TemporaryDirectory() as folder, patch.object(isocorgui.messagebox, "showerror") as error:
    marker = Path(folder) / "started"
    editor = app.edit_method()
    editor.vars["name"].set("Alanine")
    editor.vars["formula"].set("C3H8NO2")
    root.update()
    with patch.object(_editor_worker, "start", blocked_worker):
        editor.build.invoke()
        child = editor._worker
        until(marker.exists)
        assert_locked(editor.build)
        editor.build.invoke()
        assert not editor.busy and editor.test.instate(["disabled"])
        assert editor.build.cget("text") == "Generate m/z list"
        until(lambda: child.poll() is not None, 5)
    editor.build.invoke()
    until(lambda: not editor.busy)
    editor.test.invoke()
    until(lambda: not editor.busy)
    assert editor.passed and editor.results.get_children()
    editor._end_worker()
    marker.unlink()
    first = editor.table.get_children()[0]
    editor.table.set(first, "Area", "123")
    draft, areas, options = editor.draft(), editor.areas(), editor.controls.snapshot()
    with patch.object(_editor_worker, "start", blocked_worker):
        editor.test.invoke()
        child = editor._worker
        until(marker.exists)
        assert_locked(editor.test)
        editor.table.focus(first)
        editor.edit()
        assert editor.cell is None
        editor.clipboard_clear()
        editor.clipboard_append("999")
        editor.table.event_generate("<<Paste>>")
        root.update()
        assert editor.areas() == areas
        editor.test.invoke()
        assert not editor.busy and not editor.passed
        assert editor.test.cget("text") == "Test correction"
        assert editor.commit.instate(["disabled"]) and editor.remove.instate(["disabled"])
        assert editor.pick.instate(["readonly", "!disabled"])
        assert editor.controls.ion.model.instate(["disabled"])
        assert not editor.results.get_children() and not editor.ranges.groups
        assert not error.called, error.call_args
    editor.test.invoke()
    until(lambda: not editor.busy)
    assert child.poll() is not None
    assert editor.passed and editor.draft() == draft and editor.areas() == areas
    assert editor.controls.snapshot() == options
    assert not error.called, error.call_args

    # A validation error must also restore the controls and prevent saving.
    editor.table.set(first, "Area", "-1")
    editor.test.invoke()
    until(lambda: not editor.busy)
    assert error.call_count == 1 and "row 1" in error.call_args[0][1]
    assert editor.test.instate(["!disabled"]) and editor.commit.instate(["disabled"])
    marker.unlink()
    with patch.object(_editor_worker, "start", blocked_worker):
        editor.test.invoke()
        child = editor._worker
        until(marker.exists)
        with patch.object(isocorgui.messagebox, "askyesno", return_value=False):
            editor.close()
        assert editor.busy and child.poll() is None
        root.destroy()
        child.wait(timeout=5)
