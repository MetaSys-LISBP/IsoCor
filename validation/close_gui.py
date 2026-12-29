"""Closing the main window waits for an active worker to exit safely."""
from threading import Event
from unittest.mock import patch
from tempfile import TemporaryDirectory
from pathlib import Path
import time
import tkinter as tk

from isocor._progress import checkpoint, begin_save
from isocor.ui import isocorgui as gui


def exercise(saving):
    root = tk.Tk()
    app = gui.GUIinterface(root)
    entered, release = Event(), Event()
    with TemporaryDirectory() as tmp:
        result = Path(tmp) / "results.tsv"

        def work():
            if saving:
                begin_save()
            entered.set()
            assert release.wait(15)
            checkpoint()
            result.write_text("completed")

        app.progress.start("Correcting", work)
        future = app._thread
        deadline = time.monotonic() + 10
        while not entered.is_set():
            assert time.monotonic() < deadline
            root.update()
            time.sleep(.01)
        close = root.protocol("WM_DELETE_WINDOW")
        try:
            with patch.object(gui.messagebox, "askyesno", return_value=False):
                root.tk.call(close)
            assert not app.progress.closing and not app.progress.job.stopped
            with patch.object(gui.messagebox, "askyesno", return_value=True):
                root.tk.call(close)
            assert app.progress.closing and root.winfo_exists()
            assert app.progress.job.stopped is not saving
            assert not future.done()
        finally:
            release.set()
        # Enter the event loop so poll() can finish and destroy the root.
        root.after(10000, root.quit)
        root.mainloop()
        assert future.done() and app._thread is None
        assert result.exists() is saving
        try:
            root.winfo_exists()
        except tk.TclError:
            pass
        else:
            raise AssertionError("The main window was not closed")


exercise(False)
exercise(True)
