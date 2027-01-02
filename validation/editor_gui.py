"""Exercise the method editor on a real Tk display with a temporary database."""
from pathlib import Path
from tempfile import TemporaryDirectory
import time
import tkinter as tk
from unittest.mock import patch
from isocor.ui import isocorgui as gui
from isocor.workflows.method_editor import MethodFile


def wait():
    start = time.monotonic()
    while editor.busy:
        root.update()
        time.sleep(0.01)
        assert time.monotonic() - start < 25
    root.update()
    assert not error.called, error.call_args


def test_sample():
    editor.run(False)
    wait()
    assert editor.areas() and all(editor.areas())
    assert [int(editor.table.set(i, "Row")) for i in editor.table.get_children()] == list(range(1, len(editor.areas()) + 1))
    editor.run(True)
    wait()
    assert editor.passed
    editor.table.focus(editor.table.get_children()[0])
    editor.edit()
    editor.clipboard_clear()
    editor.clipboard_append("\n".join("200" if row.get("isotopologue") == "1" else "100" for row in editor.template))
    editor.cell[0].event_generate("<<Paste>>")
    root.update()
    assert all(editor.areas()), editor.areas()
    editor.run(True)
    wait()
    assert editor.passed and editor.results.get_children()


root = tk.Tk()
app = gui.GUIinterface(root)
with TemporaryDirectory() as folder, patch.object(gui.messagebox, "showerror") as error, \
        patch.object(gui.messagebox, "askyesno", return_value=True):
    path = Path(folder) / "Method.dat"
    editor = app.edit_method()
    root.update()
    assert [editor.tabs.tab(i, "text") for i in range(3)] == ["Results", "Fraction ranges", "Method.dat preview"]
    assert editor.controls.snapshot() == app.method_controls.snapshot()
    # The main window keeps its stacked correction settings.
    assert app.method_controls.res.grid_info()["column"] == 0
    assert editor.controls.res.grid_info()["column"] == 1
    assert abs(editor.controls.res.winfo_width() - editor.controls.tracers.winfo_width()) <= 12
    assert not editor.fields["fragment"].winfo_ismapped()
    assert editor.fields["formula"].bind("<F1>")
    editor.controls.add_tracer()
    root.update()
    assert len(editor.controls.extra) == 1 and not app.method_controls.extra
    editor.controls.restore(app.method_controls.snapshot())
    v = editor.vars
    editor.controls.primary[2].set(1)
    v["name"].set("Alanine")
    v["formula"].set("C3H8NO2")
    test_sample()
    assert len(editor.ranges.groups["precursor"]) == 4
    editor.tabs.select(1)
    root.update()
    assert editor.ranges.canvas.find_all()
    editor.controls.primary[2].set(0)
    # Entered areas are retained, so the correction can be tested again at once,
    # but the method cannot be saved until that new test has passed.
    assert not editor.ranges.groups and not editor.passed
    assert editor.test.instate(["!disabled"]) and all(editor.areas())
    assert editor.commit.instate(["disabled"])
    editor.controls.primary[2].set(1)
    editor.run(False)
    wait()
    editor.run(True)
    wait()
    assert editor.tabs.index("current") == 1 and editor.passed
    with patch.object(gui.filedialog,"asksaveasfilename",return_value=str(path)):
        editor.write()
    wait()
    assert len(MethodFile(path).rows) == 1
    editor.choose(None)
    v["name"].set("X")
    v["formula"].set("C3")
    v["mode"].set("MS/MS · selected precursors")
    root.update()
    # Both rows use exactly the same columns, even with variable font metrics.
    for a,b in (("name","fragment"),("formula","fragment_formula"),("charge","fragment_charge")):
        first,second = editor.fields[a],editor.fields[b]
        assert second.winfo_ismapped()
        assert first.winfo_rootx() == second.winfo_rootx()
        assert first.winfo_width() == second.winfo_width()
    controls = editor.controls
    assert controls.q.title.winfo_ismapped()
    assert controls.q.title.winfo_width() >= controls.q.title.winfo_reqwidth()
    # Check the widest analyser layout too, then restore nominal correction.
    saved = controls.snapshot()
    for stage in (controls.q, controls.ion):
        stage.model.set("orbitrap")
        stage.high.set(1)
    controls.refresh()
    root.update()
    assert controls.q.reference.winfo_ismapped()
    if controls.res.winfo_width() >= controls.res.winfo_reqwidth():
        assert (controls.q.reference.winfo_rootx() + controls.q.reference.winfo_width()
                <= controls.res.winfo_rootx() + controls.res.winfo_width())
    controls.restore(saved)
    for i, atoms in enumerate(["C1,C2","C2,C3"]):
        if i:
            editor.add_part()
        v["fragment"].set("F"+str(i+1))
        v["fragment_formula"].set("C2")
        v["fragment_charge"].set("1")
        v["atoms"].set(atoms)
    test_sample()
    editor.table.set(editor.table.get_children()[0], "Area", "9000")
    editor.run(True)
    while editor.busy:
        root.update()
        time.sleep(0.01)
    # Inconsistent areas are fitted approximately, and the editor says so.
    assert not error.called and editor.passed, error.call_args
    assert "approximate fit" in editor.status.cget("text")
    editor.table.set(editor.table.get_children()[0], "Area", "100")
    editor.run(True)
    wait()
    assert editor.passed
    v["atoms"].set("C1,C3")
    assert not editor.passed
    editor.write()
    assert error.called and len(MethodFile(path).rows) == 1
    error.reset_mock()
    editor.run(False)
    wait()
    editor.run(True)
    wait()
    editor.write()
    wait()
    assert len(MethodFile(path).rows) == 3
    editor.remove_part()
    editor.run(False)
    wait()
    editor.table.focus(editor.table.get_children()[0])
    editor.clipboard_clear()
    editor.clipboard_append("\n".join("100" for _ in editor.areas()))
    editor.paste(None)
    editor.run(True)
    wait()
    editor.write()
    wait()
    assert len(MethodFile(path).rows) == 2
    editor.delete()
    wait()
    assert MethodFile(path).rows[0]["name"] == "Alanine"
    editor.close()
root.destroy()
print("Method editor passed")
