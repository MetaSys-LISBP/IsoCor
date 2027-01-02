import tkinter as tk
from tkinter import filedialog, messagebox
from pathlib import Path
import tempfile, time
from isocor.ui import isocorgui as gui
from isocor import measurements_template
from isocor.file_io import save, read
from isocor.ui.method_editor import MODES


def exercise(app):
    controls = app.method_controls
    root = app.master
    menu = root.nametowidget(root.cget("menu"))
    correction = root.nametowidget(menu.entrycget("Correction", "menu"))
    assert "Generate measurements template" not in [
        correction.entrycget(i, "label") for i in range(correction.index("end")+1)
        if correction.type(i) != "separator"]
    errors = []
    messagebox.showerror = lambda *a, **kw: errors.append(str(a))

    def wait():
        end = time.monotonic() + 15
        while app._thread and time.monotonic() < end:
            root.update()
            time.sleep(0.02)
        assert not errors and not app._thread, errors

    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        method = base / "Method.dat"
        app.chVarHR.set(1)
        app.enableHR()
        app.varMass.set("60000")
        app.varMZ.set("200")
        for dual in (False, True):
            if dual:
                controls.add_tracer()
            for mode in ("MS", "all", "selected"):
                if mode == "MS":
                    method.write_text("name\tformula\tcharge\nX\tCN\t1\n")
                else:
                    method.write_text(
                        "name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms\nX\tCN\t1\tF\tC\t1\tC1\n"
                    )
                rows = measurements_template(
                    method,
                    tracers=["13C", "15N"] if dual else ["13C"],
                    product=dict(resolution=60000, reference=200, model="orbitrap"),
                    selected=mode == "selected",
                )
                path = base / f"{mode}{dual}.tsv"
                save(path, [dict(r, sample="S1", area="10") for r in rows])
                app.open_measurements(path)
                root.update()
                assert bool(controls.q.winfo_ismapped()) == (mode == "selected")
                assert root.winfo_reqheight() <= root.winfo_screenheight()
                assert root.winfo_reqwidth() <= root.winfo_screenwidth()
                if mode == "selected":
                    controls.q.toggle.current(1)
                    controls.q.toggle.event_generate("<<ComboboxSelected>>")
                    root.update()
                    assert controls.q.value.winfo_ismapped()
                    assert not controls.q.reference.winfo_ismapped()
                    controls.q.toggle.current(0)
                    controls.q.toggle.event_generate("<<ComboboxSelected>>")
                    root.update()
                    assert not controls.q.value.winfo_ismapped()
                template = base / "generated.tsv"
                filedialog.asksaveasfilename = lambda **kw: str(template)
                editor = app.edit_method()
                editor.open_file(method, "X")
                editor.vars["mode"].set(MODES[("MS", "all", "selected").index(mode)])
                editor.export(True)
                end = time.monotonic() + 15
                while editor.busy and time.monotonic() < end:
                    root.update()
                    time.sleep(.02)
                assert not editor.busy and not errors, errors
                expected = measurements_template(method, **{
                    k:v for k,v in editor.controls.settings(template=True).items()
                    if k != "tracers"}, tracers=list(editor.controls.settings()["tracers"]),
                    selected=mode == "selected")
                expected_path = base / "expected.tsv"
                save(expected_path, expected)
                assert template.read_bytes() == expected_path.read_bytes()
                assert all(not r["area"] for r in read(template))
                editor.destroy()
                expected_path.unlink()
                template.unlink()
                before = {f.name: f.read_bytes() for f in base.iterdir()}
                app.start_process(check=True)
                wait()
                assert {f.name: f.read_bytes() for f in base.iterdir()} == before
                app.start_process()
                wait()
                assert (base / (path.stem + "_res.tsv")).exists()
                assert (
                    base / (path.stem + "_Method.dat")
                ).read_bytes() == method.read_bytes()
                print(mode, dual, "passed", flush=True)
        saved = controls.snapshot()
        controls.ion.high.set(0)
        root.update()
        assert not any(w.winfo_ismapped() for w in controls.headings[2:])
        controls.restore(saved)
        assert controls.snapshot() == saved
        controls.add_tracer()
        root.update()
        assert len(controls.extra) == 2
        assert root.winfo_reqheight() <= root.winfo_screenheight()
        assert len({c.get() for _, c, _, _ in [controls.primary] + controls.extra}) == 3
        for box, _, _, _ in reversed(controls.extra.copy()):
            next(
                w for w in box.winfo_children() if w.winfo_class() == "TButton"
            ).invoke()
        assert controls.extra == []
        db = base / "Isotopes.dat"
        db.write_text(
            Path(app.baseenv.default_db, "Isotopes.dat").read_text()
            + "".join(f"Sn,{i}.0,{.45 if i==120 else .05}\n" for i in range(112, 124))
        )
        controls.configure(path)
        combo = app.isotopictracerCBB
        combo.set(app.subscriptingInt(118) + "Sn")
        combo.event_generate("<<ComboboxSelected>>")
        root.update()
        assert len(app.purityManager.tracer_purity) == 12
        controls.add_tracer()
        root.update()
        for box, _, _, inputs in [controls.primary] + controls.extra:
            line = next(w for w in box.winfo_children() if w.winfo_class() == "TFrame")
            for w in line.winfo_children():
                if w.winfo_class() == "TEntry":
                    controls.reveal(w)
                    root.update()
                    x, y = (
                        w.winfo_rootx() - controls.canvas.winfo_rootx(),
                        w.winfo_rooty() - controls.canvas.winfo_rooty(),
                    )
                    assert (
                        x >= 0 and x + w.winfo_width() <= controls.canvas.winfo_width()
                    )
                    assert (
                        y >= -1
                        and y + w.winfo_height() <= controls.canvas.winfo_height() + 1
                    )
    root.destroy()


gui.GUIinterface.mainloop = exercise
gui.checkupdateto = lambda: None
gui.start_gui()
