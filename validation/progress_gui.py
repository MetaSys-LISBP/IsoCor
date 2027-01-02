"""Stop real batches at deterministic checkpoints and verify safe restarts."""
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Event
import json
import time
import tkinter as tk
from unittest.mock import patch

from isocor._progress import begin_save
from isocor.workflows import datasets, single_tracer_ms
from isocor.ui import isocorgui as gui

root = tk.Tk()
app = gui.GUIinterface(root)
button = app.processButon


def until(predicate):
    deadline = time.monotonic() + 25
    while not predicate():
        assert time.monotonic() < deadline, "GUI did not respond"
        root.update()
        time.sleep(.01)
    root.update()


def exercise(folder, module, joint=False):
    example = Path("examples") / folder
    if joint:
        app.datasets.load([example / "MS.tsv", example / "MSMS.tsv"])
    else:
        app.open_measurements(example / "Measurements.tsv")
    app.method_controls.restore(json.loads((example / "Settings.json").read_text()))
    app.varOutputPath.set(str(output))
    root.update()
    arrived, release = Event(), Event()
    original = module.checkpoint

    def pause(*args):
        original(*args)
        if args and args[0] == "":
            arrived.set()
            assert release.wait(15)
            original()

    with patch.object(module, "checkpoint", pause):
        button.invoke()
        try:
            until(lambda: arrived.is_set() and "/" in app.progress.label.cget("text"))
            assert button.cget("text") == "Stop" and app.progress.winfo_ismapped()
            assert app.isotopictracerCBB.instate(["disabled"])
            ticking = Event()
            root.after(25, ticking.set)
            until(ticking.is_set)
            button.invoke()
            assert button.instate(["disabled"]) and button.cget("text") == "Stopping…"
        finally:
            release.set()
        until(lambda: app._thread is None)
    assert button.cget("text") == "Process" and not app.progress.winfo_ismapped()
    assert app.isotopictracerCBB.instate(["readonly", "!disabled"])
    assert {p.name: p.read_bytes() for p in output.iterdir()} == previous
    assert not error.called, error.call_args
    button.invoke()
    until(lambda: app._thread is None)
    assert button.cget("text") == "Process" and not error.called, error.call_args
    if joint:
        assert (output / "IsoCor_results/Results.tsv").is_file()
    else:
        assert (output / "Measurements_res.tsv").read_bytes() != b"previous"
    app.close_measurements()


with patch.object(gui.messagebox, "showerror") as error, \
        patch.object(gui.messagebox, "askokcancel", return_value=True):
    for folder, module, joint in [
        ("MS/Single_13C_fumarate_low_resolution", single_tracer_ms, False),
        ("MSMS_selected_precursors/Multiple_13C_15N_low_resolution", datasets, False),
        ("Joint_MS_MSMS", datasets, True),
    ]:
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            previous = {"Measurements_res.tsv": b"previous", "Measurements.log": b"old log"}
            for name, value in previous.items():
                (output / name).write_bytes(value)
            exercise(folder, module, joint)
    # Once saving starts, the GUI waits for the complete file set.
    entered, release = Event(), Event()

    def save():
        begin_save()
        entered.set()
        assert release.wait(15)
        return "saved"

    results = []
    app.progress.start("Correcting", save, results.append)
    try:
        until(lambda: entered.is_set() and button.cget("text") == "Saving…")
        button.invoke()
        assert button.instate(["disabled"])
    finally:
        release.set()
    until(lambda: app._thread is None)
    assert results == ["saved"] and button.instate(["disabled"])
    app.progress.start("Checking", lambda: 1 / 0)
    until(lambda: app._thread is None)
    assert error.call_count == 1 and button.cget("text") == "Process"
root.destroy()
