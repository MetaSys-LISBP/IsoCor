"""Integration tests of real Tk workflows, isolated from the user's database."""
from pathlib import Path
import os
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[3]


@pytest.fixture(scope="session")
def tk_available():
    """Probe Tk once in a clean interpreter, like the workflow scripts."""
    probe = subprocess.run(
        [sys.executable, "-c",
         "import tkinter as tk; root = tk.Tk(); root.withdraw(); root.destroy()"],
        capture_output=True, text=True, timeout=30,
    )
    if probe.returncode:
        reason = probe.stderr.strip() or probe.stdout.strip() or f"exit {probe.returncode}"
        if "no display name" in reason or "couldn't connect to display" in reason:
            pytest.skip(reason.splitlines()[-1])
        pytest.fail(f"Tk startup failed in {sys.executable}\n{reason}", pytrace=False)


def _run_gui(script, tmp_path, *arguments):
    """Run a workflow in its own interpreter with a temporary home directory."""
    env = dict(os.environ, HOME=str(tmp_path), USERPROFILE=str(tmp_path),
               PYTHONPATH=os.pathsep.join([str(ROOT), os.environ.get("PYTHONPATH", "")]))
    result = subprocess.run(
        [sys.executable, str(ROOT / "validation" / script), *map(str, arguments)],
        env=env, cwd=ROOT, capture_output=True, text=True, timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize("script", ["method_gui.py", "gui_smoke.py", "editor_gui.py",
                                    "method_files_gui.py", "classic_gui.py", "designer_gui.py",
                                    "progress_gui.py", "close_gui.py", "editor_stop_gui.py", "designer_stop_gui.py", "editor_export_gui.py"])
def test_native_workflow(script, tmp_path, tk_available):
    """Run the same callback sequences a user can perform in the GUI."""
    _run_gui(script, tmp_path)


@pytest.mark.parametrize("folder,filename", [
    ("MS/Single_13C_alanine_own_data", "Measurements.tsv"),
    ("MSMS_selected_precursors/Multiple_13C_15N_windows_and_response", "Measurements.tsv"),
    ("MSMS_selected_precursors/Single_13C_derivative", "Measurements.tsv"),
    ("Quality_control", "Simulated_measurements.tsv"),
])
def test_practical_examples_in_gui(tmp_path, tk_available, folder, filename):
    """Check each practical example in a fresh Tk interpreter."""
    _run_gui("practical_examples_gui.py", tmp_path, folder, filename, tmp_path)
