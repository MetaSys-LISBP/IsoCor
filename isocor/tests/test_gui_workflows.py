"""Integration tests of real Tk workflows, isolated from the user's database."""
from pathlib import Path
import os
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]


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


@pytest.mark.parametrize("script", ["method_gui.py", "gui_smoke.py", "editor_gui.py",
                                    "method_files_gui.py", "classic_gui.py","designer_gui.py", "progress_gui.py"])
def test_native_workflow(script, tmp_path, tk_available):
    """Run the same callback sequences a user can perform in the GUI."""
    env = dict(os.environ, HOME=str(tmp_path), USERPROFILE=str(tmp_path),
               PYTHONPATH=os.pathsep.join([str(ROOT),os.environ.get("PYTHONPATH","")]))
    result = subprocess.run([sys.executable, str(ROOT / "validation" / script)],
                            env=env, cwd=ROOT, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
