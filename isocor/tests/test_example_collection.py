"""Release tests: installed examples, their independent reference fractions and access."""

import csv
import json
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

import pytest

import isocor
from isocor.examples import save_examples

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples"
ARCHIVE = Path(isocor.__file__).parent / "data/IsoCor_examples.zip"


def test_release_examples_are_synchronized():
    """Every finished source example must be present in both bundled archives."""
    assert ARCHIVE.read_bytes() == (ROOT / "doc/_static/IsoCor_examples.zip").read_bytes()
    source = {
        str(p.relative_to(ROOT).as_posix()): p.read_bytes()
        for p in EXAMPLES.rglob("*")
        if p.is_file() and p.suffix.lower() in {".tsv", ".dat", ".json", ".md", ".html"}
        and not any(part.startswith(".") or part == "__pycache__"
                    for part in p.relative_to(ROOT).parts)
    }
    with ZipFile(ARCHIVE) as archive:
        assert set(archive.namelist()) == set(source)
        assert archive.testzip() is None
        for name, content in source.items():
            # Ignore platform-specific line endings when comparing text files.
            assert archive.read(name).replace(b"\r\n", b"\n") == content.replace(b"\r\n", b"\n"), name


def test_export_creates_writable_copy_without_overwriting(tmp_path):
    a = save_examples(tmp_path)
    assert a.name == "IsoCor_examples"
    path = a / "MS/Single_13C_low_resolution/Measurements.tsv"
    original = path.read_bytes()
    path.write_text("custom user data")
    b = save_examples(tmp_path)
    assert b.name == "IsoCor_examples_2"
    assert (b / path.relative_to(a)).read_bytes() == original
    assert path.read_text() == "custom user data"
    assert (b / "Quality_control/Reference/Quality_control.html").is_file()
    assert (b / "README.md").is_file()
    assert (b / "Joint_different_ion_forms/Fragment/Method.dat").is_file()


def test_export_rejects_nonexistent_directory(tmp_path):
    with pytest.raises(ValueError, match="existing folder"):
        save_examples(tmp_path/"missing")


def test_export_cli(tmp_path, monkeypatch, capsys):
    from isocor.examples import main
    monkeypatch.setattr("sys.argv", ["isocor-examples", str(tmp_path)])
    main()
    assert Path(capsys.readouterr().out.strip()) == tmp_path/"IsoCor_examples"


def test_export_gui_callback(tmp_path):
    from isocor.ui import isocorgui as gui
    with patch.object(gui.filedialog,"askdirectory",return_value=str(tmp_path)), \
         patch.object(gui.messagebox,"showinfo") as info, \
         patch.object(gui.messagebox,"showerror") as error:
        gui.save_example_files()
        info.assert_called_once()
        error.assert_not_called()
        assert (tmp_path/"IsoCor_examples/README.md").is_file()
    with patch.object(gui.filedialog,"askdirectory",return_value=""), \
         patch.object(gui.messagebox,"showinfo") as info:
        gui.save_example_files()
        info.assert_not_called()
        assert not (tmp_path/"IsoCor_examples_2").exists()
    with patch.object(gui.filedialog,"askdirectory",return_value=str(tmp_path/"missing")), \
         patch.object(gui.messagebox,"showerror") as error:
        gui.save_example_files()
        error.assert_called_once()


@pytest.mark.parametrize("folder",[
    "MS/Single_13C_alanine_own_data",
    "MSMS_selected_precursors/Multiple_13C_15N_windows_and_response",
    "MSMS_selected_precursors/Single_13C_derivative",
])
def test_practical_examples_against_independent_truth(tmp_path,folder):
    f=EXAMPLES/folder
    settings=json.loads((f/"Settings.json").read_text())
    out=tmp_path/"Results.tsv"
    corrected=isocor.correct_file(f/"Measurements.tsv",tracers=settings["tracers"],
                                  bounds=True,output=out)
    with (f/"Reference/Expected_fractions.tsv").open() as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            actual=next(q["fraction"] for q in corrected[row["metabolite"]][row["sample"]]["quantities"]
                        if q["quantity"]==row["quantity"])
            assert actual == pytest.approx(float(row["fraction"]),abs=1e-7)
    assert out.exists()
    assert (tmp_path/"Results_QC.html").exists()


@pytest.mark.parametrize("same_file",[True,False])
def test_combining_intact_and_fragment_examples(tmp_path,same_file):
    tr=["13C","15N"]
    if same_file:
        r=isocor.correct_file(EXAMPLES/"Joint_MS_MSMS/Combined_measurements.tsv",tracers=tr,
                              bounds=True)["X"]["S1"]
    else:
        f=EXAMPLES/"Joint_different_ion_forms"
        output=tmp_path/"joint"
        result=isocor.correct_datasets([f/"Intact/Measurements.tsv",f/"Fragment/Measurements.tsv"],
                                       tracers=tr,output=output)
        assert result["comparison"][-1]["identified"]==6
        assert (output/"Quality_control.html").is_file()
        r=result["results"][0]
    q={row["quantity"]:row["fraction"] for row in r["quantities"]}
    assert [q[f"precursor/13C={c},15N={n}"] for c in range(3) for n in range(2)] == pytest.approx(
        [x/36 for x in [1,2,8,10,7,8]],abs=1e-7)


def test_database_initialization_does_not_copy_examples(tmp_path):
    """The personal database remains separate from the teaching archive."""
    from isocor.ui.isocordb import EnvComputing
    env=EnvComputing(home=tmp_path)
    env.initializeDB()
    assert {p.name for p in env.default_db.iterdir()} == {
        "Isotopes.dat","Metabolites.dat","Derivatives.dat"}
    (env.default_db/"Metabolites.dat").write_text("user file")
    env.initializeDB()
    assert (env.default_db/"Metabolites.dat").read_text()=="user file"


@pytest.mark.parametrize("folder,filename",[
    ("MS/Single_13C_alanine_own_data","Measurements.tsv"),
    ("MSMS_selected_precursors/Multiple_13C_15N_windows_and_response","Measurements.tsv"),
    ("MSMS_selected_precursors/Single_13C_derivative","Measurements.tsv"),
    ("Quality_control","Simulated_measurements.tsv"),
])
def test_practical_examples_in_gui(tmp_path,monkeypatch,folder,filename):
    """Exercise the actual GUI method lookup, reusable settings and report saving."""
    import time
    import tkinter as tk
    from tkinter import messagebox
    from isocor.ui import isocorgui as gui
    try:
        root=tk.Tk()
    except tk.TclError:
        pytest.skip("Tk requires a display")
    errors=[]
    monkeypatch.setattr(messagebox,"showerror",lambda *a,**kw: errors.append(a))
    try:
        app=gui.GUIinterface(master=root)
        f=EXAMPLES/folder
        app.open_measurements(f/filename)
        app.method_controls.restore(json.loads((f/"Settings.json").read_text()))
        app.varOutputPath.set(str(tmp_path))
        root.update()
        assert not app.method_controls.legacy_ms or app.method_controls.extra
        app.start_process()
        deadline=time.monotonic()+30
        while app._thread is not None:
            assert time.monotonic()<deadline
            root.update()
            time.sleep(.025)
        root.update()
        assert not errors,errors
        stem=Path(filename).stem
        assert (tmp_path/(stem+"_res.tsv")).exists()
        assert (tmp_path/(stem+"_QC.html")).exists()
    finally:
        if 'app' in locals():
            app.logger.removeHandler(app.scroll_handler)
        root.destroy()
