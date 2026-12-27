"""Check the menu, acquisition workflow, editor handoff and independent settings."""
from pathlib import Path
import time
from unittest.mock import patch
from isocor.ui import isocorgui as gui


def exercise(app):
    root = app.master
    menu = root.nametowidget(root.cget("menu"))
    correction = root.nametowidget(menu.entrycget("Correction","menu"))
    for label in ("Correction method editor…","MS method designer…"):
        assert correction.index(label) is not None
    original = app.method_controls.snapshot()
    d = app.design_method()
    path = Path("examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Method.dat")
    with patch.object(gui.filedialog,"askopenfilename",return_value=path):
        d.load()
    d.controls.add_tracer()
    d.tabs.select(1)
    for i in range(3):
        d.mode.current(i)
        d.refresh()
        d.modify("add",False)
    d.combine.set("1+2")
    d.evaluate()
    end = time.monotonic()+35
    while d.busy:
        root.update()
        time.sleep(.02)
        assert time.monotonic()<end
    assert [r["identified"] for r in d.report["results"]]==[2,0,6,6]
    d.selected.current(2)
    d.transfer()
    ed = next(w for w in root.winfo_children() if hasattr(w,"draft"))
    assert ed.draft()[0]["atoms"]=="C1,C2" and ed.options()["selected"]
    assert app.method_controls.snapshot()==original
    d.controls.primary[2].set(1)
    assert d.report is None
    root.destroy()


gui.GUIinterface.mainloop=exercise
gui.checkupdateto=lambda:None
with patch.object(gui.messagebox,"showerror") as error:
    gui.start_gui()
    assert not error.called,error.call_args
