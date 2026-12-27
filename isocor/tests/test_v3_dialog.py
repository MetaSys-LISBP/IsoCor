"""Headless callback contracts. Only the Tk widgets and native dialogs are doubles."""

import json
from types import SimpleNamespace
import pytest
from isocor.ui import advanced_dialog as gui
from isocor.advanced import read, save, run


@pytest.fixture
def view(monkeypatch, tmp_path):
    state = SimpleNamespace(
        entries=[],
        buttons={},
        checks=[],
        errors=[],
        info=[],
        destroyed=False,
        source="",
        dest=str(tmp_path / "result.json"),
    )

    class Var:
        def __init__(self, parent, value=""):
            self.value = value

        def get(self):
            return self.value

        def set(self, v):
            self.value = v

    class Widget:
        def __init__(self, master, **kw):
            if "command" in kw:
                state.buttons.setdefault(kw["text"], []).append(kw["command"])
            if "textvariable" in kw:
                state.entries.append(kw["textvariable"])
            if "variable" in kw:
                state.checks.append(kw["variable"])

        def grid(self, **kw):
            pass

        def title(self, s):
            state.title = s

        def destroy(self):
            state.destroyed = True

    for name in ["StringVar", "BooleanVar"]:
        monkeypatch.setattr(gui.tk, name, Var)
    monkeypatch.setattr(gui.tk, "Toplevel", Widget)
    for name in ["Entry", "Button", "Label", "Checkbutton"]:
        monkeypatch.setattr(gui.ttk, name, Widget)
    monkeypatch.setattr(gui.filedialog, "askopenfilename", lambda **kw: state.source)
    monkeypatch.setattr(gui.filedialog, "asksaveasfilename", lambda **kw: state.dest)
    monkeypatch.setattr(
        gui.messagebox, "showinfo", lambda title, text, **kw: state.info.append(text)
    )
    monkeypatch.setattr(
        gui.messagebox, "showerror", lambda title, text, **kw: state.errors.append(text)
    )
    state.click = lambda label, i=0: state.buttons[label][i]()
    return state


@pytest.mark.parametrize(
    "action", ["Template…", "Assess design…", "Correct…", "cancel", "error"]
)
def test_actions(view, tmp_path, action):
    gui.show(None)
    view.click("Browse…")
    assert not view.entries[0].get()
    p = tmp_path / "ion.json"
    p.write_text(json.dumps(dict(formula="C", tracers={"13C": {}})))
    view.source = str(p)
    view.click("Browse…")
    rows = run(p, template=True)
    for r, v in zip(rows, [1, 2]):
        r.update(area=v)
    view.source = str(tmp_path / "measurements.tsv")
    if action != "error":
        save(view.source, rows)
    view.click("Browse…", 1)
    if action == "cancel":
        view.dest = ""
    view.click("Correct…" if action in ("cancel", "error") else action)
    if action == "error":
        assert view.errors and not view.info
    elif action == "cancel":
        assert not view.info and not view.errors
    else:
        assert view.info and not view.errors
        if action == "Template…":
            assert len(read(view.dest)) == 2
        else:
            d = json.loads((tmp_path / "result.json").read_text())
            if action == "Assess design…":
                assert d["diagnostics"]["rank"] == 2
            else:
                assert d["S1"]["fit"] == "nnls"


@pytest.mark.parametrize(
    "mode", ["MS", "MSMS", "duplicate", "bad_purity", "cancel", "empty_tracer"]
)
def test_editor(view, tmp_path, mode):
    gui.show(None)
    view.click("New experiment…")
    form = view.entries[2:]
    form[0].set("CN")
    if mode == "MSMS":
        view.click("MS/MS…")
        p = tmp_path / "fragments.dat"
        p.write_text("fragment\tformula\nF\tC\n")
        view.source = str(p)
        view.click("MS/MS…")
    if mode == "MS":
        form[2].set("50")
        form[4].set("70000")
    view.click("Add tracer")
    view.entries[-2].set({"duplicate": "13C", "empty_tracer": ""}.get(mode, "15N"))
    view.entries[-1].set("0.2,0.2" if mode == "bad_purity" else "0.1,0.9")
    if mode == "cancel":
        view.dest = ""
    view.click("Save…")
    if mode in ("duplicate", "bad_purity"):
        assert view.errors and not view.destroyed
    elif mode == "cancel":
        assert not view.destroyed
    else:
        assert not view.errors and view.destroyed and view.entries[0].get() == view.dest
        exp = gui.load(view.dest)
        assert len(exp.tr) == (1 if mode == "empty_tracer" else 2)
        assert ("F" in exp.fragments) == (mode == "MSMS")
