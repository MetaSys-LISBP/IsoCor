"""Single-precursor JSON and TSV input/output.

The computational model lives in generalized_corrector.py. Public imports used by
the JSON workflow are available here.
"""

import csv
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from .generalized_corrector import (
    Experiment, GeneralizedMetaboliteCorrector,
    require,
    composition,
    prob,
    atoms,
    positive,
    mz,
    response,
    ion_mz,
    fit_groups,
    space,
    HR,
)


def read(path, delimiter="\t"):
    """Read a small table, allowing a UTF-8 byte order mark from spreadsheets."""
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def load_config(path):
    """Resolve the optional fragment and isotope tables relative to the JSON file.

    A path is interpreted relative to the experiment, so changing the
    working directory leaves its acquisition settings unchanged.
    """
    path = Path(path)
    cfg = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(cfg.get("fragments"), str):
        data = {}
        for r in read(path.parent / cfg["fragments"]):
            f = r.pop("fragment")
            require(f and f not in data, "Duplicate or empty fragment")
            data[f] = {
                k: (
                    v.split(",")
                    if k == "atoms"
                    else v if k in ("formula", "derivative", "model") else float(v)
                )
                for k, v in r.items()
                if v
            }
        require(data, "Empty fragment file")
        cfg["fragments"] = data
    if isinstance(cfg.get("isotopes"), str):
        db = {}
        for r in read(path.parent / cfg["isotopes"], ","):
            d = db.setdefault(r["element"], dict(mass=[], abundance=[]))
            for k in d:
                d[k].append(float(r[k]))
        cfg["isotopes"] = db
    return cfg


def load(path):
    """Construct a reusable Experiment from the single-precursor JSON format."""
    return Experiment(**load_config(path))


def save(path, rows):
    """Write heterogeneous records using the union of their keys in input order."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run(
    config,
    measurements=None,
    template=False,
    selected=False,
    bounds=False,
    assess=False,
):
    """Generate channels, assess one design or correct samples from a JSON file.

    In assessment mode the operator describes calibrated intensities.
    Independent normalisation can reduce the information available after
    correction. The composition diagnostics in correct() account for this.
    """
    exp = load(config)
    if template:
        channels = list(exp.template(selected))
        return [r for r, measurable in zip(channels, exp._template_response(channels))
                if measurable]
    rows = read(measurements)
    for row in rows:
        require(
            all(row.get(k) is not None for k in ("fragment", "precursor", "product"))
            and None not in row,
            "Invalid measurement columns",
        )
        require(assess or row.get("area") is not None, "Missing area column")
    if assess:
        require(
            len({r.get("sample") for r in rows}) == 1,
            "Assess one sample design at a time",
        )
        A = exp.matrix(rows)
        basis, diag = space(A)
        quantities = {
            k: bool(
                np.linalg.norm(c - basis.T @ (basis @ c))
                < 1e-8 * max(1, np.linalg.norm(c))
            )
            for k, c in exp.quantities()
        }
        return dict(
            calibrated_linear_quantities=quantities,
            note="Rank assumes common calibrated intensities. Conditional data require fitted proportions.",
            blocks=exp.blocks,
            states=exp.states,
            operator=A.tolist(),
            diagnostics=diag,
        )
    samples = defaultdict(list)
    for r in rows:
        samples[r.get("sample") or "S1"].append(r)
    require(samples, "No measurements")
    return exp.correct_samples(samples, bounds)


def export(path, result):
    """Write a compact per-quantity table or the full nested JSON result."""
    if Path(path).suffix.lower() == ".tsv":
        save(
            path,
            [
                dict(sample=s, fit_status=data.get("fit_status", ""),
                     fit_error=data.get("error", ""),
                     excluded_spectra="; ".join(data.get("set_aside", []) + data.get("internal_only", [])), **q)
                for s, data in result.items()
                for q in data["quantities"]
            ],
        )
    else:
        Path(path).write_text(
            json.dumps(result, indent=2, allow_nan=False), encoding="utf-8"
        )


def main():
    """Preserve python -m isocor.advanced and the isocor3 console entry."""
    from .ui.experiment_cli import main as start_cli

    return start_cli()


if __name__ == "__main__":
    main()
