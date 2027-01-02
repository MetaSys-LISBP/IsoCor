"""Smoke-test the installed distribution from outside the source checkout."""
import os
from pathlib import Path
import tempfile

import numpy as np
import isocor
from isocor.ui import _editor_worker

data = Path(isocor.__file__).parent / "data"
assert (data / "Isotopes.dat").is_file()
assert (data / "IsoCor_examples.zip").is_file()
c = isocor.MetaboliteCorrectorFactory("C", "13C")
assert abs(c.correct([2, 8])[1][1] - .8) < 1e-10
e = isocor.GeneralizedMetaboliteCorrector("CN", {"13C": {}, "15N": {}},
    fragments={"F": {"formula": "C", "atoms": "C1"}})
rows = list(e.template(selected=True))
A = e.matrix(rows)
np.testing.assert_allclose(A.sum(axis=0), np.ones(4))
assert np.linalg.matrix_rank(A) == 4

# The GUI's read-only worker must also find the installed package and data.
plan = dict(ion={"name": "X", "formula": "CN", "charge": 1},
            tracers={"13C": {}, "15N": {}},
            candidates=[{"mode": "MS"}])
with tempfile.TemporaryDirectory() as folder:
    original = os.getcwd()
    os.chdir(folder)
    job = _editor_worker.CalculationProcess()
    try:
        report = job.submit(_editor_worker.evaluate, plan).result(timeout=60)
        assert report["results"][0]["identified"] == 2
    finally:
        job.close()
        os.chdir(original)
