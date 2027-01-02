"""Validate measurement tables before replacing the current preview."""

import csv
from isocor.diagnostics import numeric_input
from pathlib import Path
from isocor.acquisition.correction_method import METHOD
from isocor.acquisition.measurements import COLUMNS
from isocor.file_io import records
from isocor.base import require
from isocor.acquisition.measurements import peak_area, isotopologue_index


def locate_method(path, default_db):
    """Automatic discovery is local first. Within a folder prefer Method.dat."""
    from isocor.file_io import find_method
    found = find_method(path, default_db, include_legacy=True)
    require(found, "Select a method under Databases.")
    return found


def reference_file(kind, method, default_db, selected):
    """Resolve each reference table independently before loading it."""
    from isocor.file_io import reference_path
    return reference_path(method, kind, default_db, selected)


def method_ions(path):
    """Read the method header and available metabolite/fragment names for early input validation."""
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        fields = set(next(csv.reader(stream, delimiter="\t"), []))
    require(fields & {"name", "metabolite"} and {"formula", "charge"} <= fields,
            "Choose a tab-separated method with name, formula and charge.")
    ions = set()
    for line, row in records(Path(path), METHOD):
        name = row.get("name") or row.get("metabolite")
        require(name, f"Missing metabolite name on method line {line}.")
        ions.add((name, row.get("fragment") or "MS"))
        ions.add((name, "MS"))
    require(ions, "The method contains no ions.")
    return ions


def validate(path, method):
    """Check structure, channel exclusivity and peak areas before replacing the loaded measurements."""
    path = Path(path)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        headers = next(csv.reader(stream, delimiter="\t"), [])
    # Accept only measurement tables in the routine correction interface.
    # Explicit-channel API configurations and method definitions are not data.
    if set(headers) & {"precursor", "product", "tracers", "fragment_formula"}:
        raise ValueError(
            "Choose a measurements file with isotopologue or m/z columns. Generate a template under Correction."
        )
    required = {"sample", "metabolite", "area"}
    missing = required - set(headers)
    require(
        not missing,
        "Choose a tab-separated measurements file. Missing columns: "
        + ", ".join(sorted(missing)),
    )
    if not method:
        require(
            {"derivative", "isotopologue"} <= set(headers)
            and not set(headers)
            & {"fragment", "mz", "mz_min", "precursor_isotopologue", "precursor_mz"},
            "Select Method.dat under Databases or place it beside the measurements. MS with Metabolites.dat requires derivative and isotopologue columns.",
        )
    ions = method_ions(method) if method else None
    candidates, invalid = set(), {}
    for line, row in records(path, COLUMNS if method else set(headers), skip_empty=True):
        require(row["sample"] and row["metabolite"],
                f"{path.name}, line {line}: Enter a sample and metabolite name.")
        if ions:
            ion = (row["metabolite"], row.get("fragment") or "MS")
            require(ion in ions, f"{path.name}, line {line}: {ion[0]} ({ion[1]}) is missing from {method.name}.")
        sample = (row["metabolite"], row.get("derivative", ""), row["sample"])
        try:
            # Empty areas are unobserved, not zero. Reject a completely
            # unfilled template, but do not prevent loading a mixed batch.
            if row["area"] or not method:
                peak_area(row["area"])
                candidates.add(sample)
            for key in ("response", "resolution", "precursor_resolution"):
                if row.get(key) and (method or key == "resolution"):
                    numeric_input(row[key], key, positive=True)
            for prefix in (("", "precursor_") if method else ("",)):
                idx, mz, lo, hi = [
                    row.get(prefix + k, "")
                    for k in ("isotopologue", "mz", "mz_min", "mz_max")
                ]
                if prefix and not (mz or lo or hi) and idx in ("", "all"):
                    continue
                require(not prefix or row.get("fragment") not in ("", None, "MS"),
                        "Specify a fragment for precursor selection.")
                if lo or hi:
                    require(lo and hi and not idx,
                            f"Provide both {prefix}mz_min and {prefix}mz_max, without an isotopologue index.")
                    lower = numeric_input(lo, prefix + "mz_min", positive=True)
                    upper = numeric_input(hi, prefix + "mz_max", positive=True)
                    require(lower < upper, f"{prefix}mz_min must be smaller than {prefix}mz_max.")
                else:
                    require(bool(idx) != bool(mz),
                            f"Supply either {prefix}isotopologue or {prefix}mz.")
                if mz:
                    numeric_input(mz, prefix + "mz", positive=True)
                if idx:
                    isotopologue_index(idx)
        except ValueError as exc:
            invalid[sample] = f"{path.name}, line {line}: {exc}"
    if not candidates.difference(invalid):
        raise ValueError(next(iter(invalid.values()),
                         "No measured peak areas found. Fill in the measurements before loading."))


def design_message(d):
    """Translate design diagnostics into user-facing statements about the available isotopic information."""
    if d["rank"] < d["states"]:
        return "Some labeling patterns cannot be distinguished. Check the measured peaks and fragments."
    if d.get("warning"):
        return "Small measurement errors may strongly affect the correction."
    return "All labeling patterns can be distinguished with calibrated peak areas."
