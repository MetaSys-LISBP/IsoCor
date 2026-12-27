"""Generate deterministic synthetic examples. Run from repository root after installing."""

from pathlib import Path
import numpy as np
from isocor.advanced import load, run, save, export

root = Path("tests/fixtures/advanced")
for name, source in [
    ("dual", "dual"),
    ("all", "dual"),
    ("high", "high"),
    ("conditional", "single"),
    ("mapped", "mapped"),
    ("window", "window"),
]:
    path = root / (source + ".json")
    e = load(path)
    rows = run(path, template=True, selected=name not in ("all", "high", "window"))
    if name == "window":
        rows = [
            dict(sample="S1", fragment="F", precursor=q, product=p, area="")
            for q in ("all", "120.49:120.51", "~gate")
            for p in ("49.9:50.1", "50.9:51.1")
        ]
    x = np.arange(len(e.states), 0, -1, dtype=float)
    y = e.matrix(rows) @ x
    for r, v in zip(rows, y):
        if name == "conditional":
            r["group"] = r["precursor"]
            v /= sum(z for t, z in zip(rows, y) if t["precursor"] == r["precursor"])
        r["area"] = v
    file = root / (name + ".tsv")
    save(file, rows)
    result = run(path, file, bounds=True)
    export(root / (name + ".results.tsv"), result)
    export(root / (name + ".results.json"), result)
