"""Test one metabolite in isolation before committing a change to Method.dat."""
import csv
import io
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from isocor.base import require
from isocor.file_io import records
from isocor.acquisition.correction_method import METHOD
from isocor.workflows.datasets import _process_records, _normalize_records
from isocor.acquisition.measurements import COLUMNS
from isocor.file_io import reference_table, isotope_table, derivative_table
from isocor.reports.quality_control import fit_warnings


def name(row):
    """Return the ion identifier, accepting both supported method column names."""
    return row.get("name") or row.get("metabolite")


def validate(rows):
    """Check unique ion definitions and agreement of shared precursor properties across fragments."""
    # A metabolite can have several product ions, but each pair of names
    # must be unique and all rows must refer to the same precursor.
    seen = set()
    shared = {}
    for row in rows:
        key = name(row)
        require(key and key == key.strip(), "Enter a metabolite name.")
        require(not any(c in value for value in row.values() for c in "\t\r\n"),
                "Remove tabs and line breaks from method fields.")
        require(not row.get("metabolite") or row["metabolite"] == key,
                "Conflicting metabolite names.")
        ion = (key.casefold(), (row.get("fragment") or "MS").casefold())
        require(ion not in seen, f"Duplicate metabolite and fragment: {key}, {ion[1]}")
        seen.add(ion)
        for field, value in row.items():
            if value and field not in ("fragment", "atoms") and not field.startswith("fragment_"):
                previous = shared.setdefault((key, field), value)
                require(previous == value, f"Conflicting {field} values for {key}.")


class Quantities(list):
    """Fitted quantities of a test, with a warning if the areas fit poorly."""

    warning = ""
    fit_status = ""


def _evaluate(measurements, rows, settings, *, example_areas=False):
    """Use the same acquisition pipeline as batch correction, with selected databases."""
    options = dict(settings)
    database = options.pop("database", None)
    files = options.pop("database_files", None)
    _, table = reference_table(None, "Isotopes.dat", database, files)
    derivatives = {}
    if any(r.get("derivative") for r in (rows if measurements is None else measurements)):
        _, deriv = reference_table(None, "Derivatives.dat", database, files)
        derivatives = derivative_table(deriv)
    return _process_records(
        None if measurements is None else _normalize_records(measurements, COLUMNS),
        _normalize_records(rows, METHOD), isotopes=isotope_table(table),
        derivatives=derivatives, example_areas=example_areas, **options)["result"]


def simulate(rows, settings, areas=None, channels=None):
    """Use the production record-based correction on an isolated method draft and optional test areas."""
    validate(rows)
    require(rows and len({name(r) for r in rows}) == 1, "Test one metabolite at a time.")
    # Use the same parser, template generator and correction as batch processing.
    # The original method is never modified as a side effect of a trial.
    # A purity of zero can remove a signal without changing its target.
    # Build a stable list for the selected tracer identities, then fit
    # the supplied areas with the actual purity and abundance settings.
    layout = dict(settings)
    if isinstance(layout.get("tracers"), dict):
        layout["tracers"] = list(layout["tracers"])
    template = ([dict(row) for row in channels] if channels is not None
                else _evaluate(None, rows, layout))
    require(template, "No measurable peaks for these settings.")
    if areas is None:
        return template
    require(len(template) == len(areas), "Regenerate the template.")
    for i, (row, value) in enumerate(zip(template, areas), 1):
        try:
            area = float(value)
            if not math.isfinite(area) or area < 0:
                raise ValueError
        except (TypeError, ValueError):
            raise ValueError(f"Enter a non-negative area in row {i}. Use 0 for a measured zero.") from None
        row.update(sample="Test", area=area)
    require(any(r["area"] for r in template), "At least one area must be positive.")
    # The editor needs feasible bounds for the graphical range display.
    result = _evaluate(template, rows, dict(settings, bounds=True))
    fit = next(iter(result.values()))["Test"]
    quantities = Quantities(fit["quantities"])
    quantities.warning = " ".join(fit_warnings([fit]))
    quantities.fit_status = fit.get("fit_status", "")
    return quantities


def generate_draft(rows, settings):
    """Return stable blank channel template and physically consistent test areas.

    Layout considers tracer identities, while the actual forward calculation
    includes all selected purity/abundance and resolution settings. Match
    physical channel definitions, not positional indices. Structural zeros
    are legitimate simulated areas. No simulated data are exported.
    """
    template = simulate(rows, settings)
    values = _evaluate(None, rows, settings, example_areas=True)
    def key(row):
        return tuple(sorted((k, v) for k, v in row.items() if k != "area"))
    expected = {key(row): row["area"] for row in values}
    areas = [f"{expected.get(key(row), 0.0):.12g}" for row in template]
    return template, areas


class MethodFile:
    """Hold a method snapshot and preserve unedited fields during validated file updates."""
    def __init__(self, path=None):
        """Read original bytes and column order so edits can preserve the file schema and detect concurrent changes."""
        self.path = Path(path).resolve() if path else None
        self.original = self.path.read_bytes() if path else None
        self.rows = []
        self.columns = ["name", "formula", "charge"]
        if path:
            require(self.path.name.lower() not in ("isotopes.dat","derivatives.dat"),
                    "Choose Method.dat or create a new method to preserve the existing database.")
            self.columns = next(csv.reader(io.StringIO(self.original.decode("utf-8-sig")), delimiter="\t"), [])
            require(bool({"metabolite", "name"} & set(self.columns)) and
                    {"formula", "charge"} <= set(self.columns), "Choose a Method.dat file with name, formula and charge.")
            self.rows = [r for _, r in records(self.path, METHOD, payload=self.original)]
            validate(self.rows)

    def merged(self, old, draft):
        """Replace or remove one metabolite and its fragments without changing the other rows."""
        require(old is None or any(name(r) == old for r in self.rows), "Select a metabolite.")
        remaining = [r for r in self.rows if name(r) != old]
        if draft:
            validate(draft)
            require(len({name(r) for r in draft}) == 1, "Save one metabolite at a time.")
            require(all(name(r).casefold() != name(draft[0]).casefold() for r in remaining),
                    "This metabolite already exists. Select it to add a fragment.")
        # Retain the position of the original metabolite when replacing its rows.
        index = next((i for i, r in enumerate(self.rows) if name(r) == old), len(remaining))
        return remaining[:index] + draft + remaining[index:]

    def write(self, rows, destination):
        """Validate a temporary replacement and commit it without overwriting an unrelated or externally changed file."""
        path = Path(destination).absolute()
        require(path.name.lower() not in ("isotopes.dat","derivatives.dat"),
                "Choose a method filename, for example Method.dat.")
        require(self.path == path if self.path else not path.exists(),
                "Load an existing method before editing it, or choose a new filename.")
        cols = list(dict.fromkeys(self.columns + [k for r in rows for k, v in r.items() if v]))
        encoding = "utf-8-sig" if (self.original or b"").startswith(b"\xef\xbb\xbf") else "utf-8"
        with NamedTemporaryFile(mode="w", dir=path.parent, encoding=encoding,
                                newline="", delete=False) as stream:
            tmp = Path(stream.name)
            try:
                writer = csv.DictWriter(stream, cols, delimiter="\t")
                writer.writeheader()
                writer.writerows({k: r.get(k, "") for k in cols} for r in rows)
                stream.close()
                validate([r for _, r in records(tmp, METHOD)])
                # Recheck the file immediately before committing. For a new
                # file, a hard link fails rather than overwriting an existing path.
                if self.path:
                    require(path.read_bytes() == self.original, "The file changed on disk. Reload it before saving.")
                    tmp.chmod(path.stat().st_mode)
                    os.replace(tmp, path)
                else:
                    os.link(tmp, path)
            finally:
                stream.close()
                if tmp.exists():
                    tmp.unlink()
