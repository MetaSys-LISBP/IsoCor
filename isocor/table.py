"""Identify and load the optional, single-ion TSV format."""

from pathlib import Path
from collections import defaultdict
import csv, re
from .advanced import GeneralizedMetaboliteCorrector, load_config, require


def field(rows, key, default=""):
    """Return a shared property after checking consistency across nonempty rows."""
    values = {r[key] for r in rows if r.get(key)}
    require(
        len(values) <= 1, "Conflicting " + key + " values. Use one precursor per file."
    )
    return next(iter(values), default)


def detect(path):
    """Read an optional standalone measurement table, or return None for v2.

    Only columns specific to the extension trigger the adaptive interface.
    In particular, v2 already accepts a resolution column. Treating it as
    a new format would divert existing high-resolution measurements.
    """
    with open(path, encoding="utf-8-sig", newline="") as stream:
        r = csv.DictReader(stream, delimiter="\t")
        headers = r.fieldnames or []
        require(len(set(headers)) == len(headers), "Duplicate column names")
        require(
            "area" in headers,
            "Select a tab-separated measurement file with an area column.",
        )
        if not set(headers) & {
            "fragment",
            "product",
            "precursor",
            "fragment_formula",
            "tracers",
        }:
            return None
        rows = []
        for i, row in enumerate(r, 2):
            require(
                None not in row and None not in row.values(),
                f"Check columns on line {i}",
            )
            rows.append({k: v.strip() for k, v in row.items()})
    require(rows, "Empty measurement file")
    ids = {r.get("fragment", "") for r in rows}
    require(
        not (ids - {"", "MS"} and ("" in ids or "MS" in ids)),
        "Use separate files for intact ions and fragments. Name every fragment.",
    )
    tandem = bool(ids - {"", "MS"})
    if (
        not tandem
        and not field(rows, "tracers")
        and not any(
            r.get("product")
            or r.get("precursor")
            or r.get("fragment_formula")
            or r.get("fragment")
            for r in rows
        )
    ):
        return None
    field(rows, "metabolite")
    require(
        not any(r.get("derivative") and not r.get("derivative_formula") for r in rows),
        "Supply derivative_formula for the ion in this file.",
    )
    for i, r in enumerate(rows, 2):
        require(
            tandem or not r.get("fragment_formula"), f"Name the fragment on line {i}"
        )
        r["fragment"] = r.get("fragment") or "MS"
        if "precursor" in headers:
            require(
                r["precursor"],
                f"Missing precursor on line {i}. Enter all for full transmission.",
            )
        r["precursor"] = r.get("precursor", "all")
        if r["precursor"].isdigit():
            r["precursor"] = "M+" + r["precursor"]
        value = r.get("product") or r.get("isotopologue", "")
        require(value, f"Missing product on line {i}")
        r["product"] = "M+" + value if value.isdigit() else value
        require(
            tandem or r["precursor"] == "all",
            "Name the product ion in the fragment column for MS/MS.",
        )
    return rows


def mode(rows):
    """Describe precursor transmission using the channels actually measured."""
    if rows[0]["fragment"] == "MS":
        return "MS"
    q = {r["precursor"] for r in rows}
    if q == {"all"}:
        return "MS/MS · All precursor masses"
    if "all" in q:
        return "MS/MS · Mixed precursor selection"
    return "MS/MS · Selected precursors"


def configuration(path, rows):
    """Explicit TSV metadata takes priority over implicit companion files."""
    path = Path(path)
    companion = path.with_suffix(".json")
    direct = any(
        r.get(k)
        for k in (
            "formula",
            "tracers",
            "fragment_formula",
            "charge",
            "fragment_charge",
            "derivative_formula",
            "atoms",
            "mz",
            "fragment_mz",
            "resolution",
            "fragment_resolution",
            "fragment_derivative",
            "model",
            "reference",
            "fragment_model",
            "fragment_reference",
        )
        for r in rows
    )
    if not direct and companion.is_file():
        cfg = load_config(companion)
        require(
            set(cfg.get("fragments", {"MS": {}})) == {r["fragment"] for r in rows},
            "Fragment names differ from " + companion.name,
        )
        return cfg, companion.name
    tracers = [v.strip() for v in field(rows, "tracers").split(",") if v.strip()]
    require(len(set(tracers)) == len(tracers), "Duplicate tracer")

    def spec(group, prefix):
        d = {}
        for name in ("charge", "mz", "resolution", "model", "reference"):
            v = field(group, prefix + name)
            if v:
                d[name] = (
                    v if name == "model" else int(v) if name == "charge" else float(v)
                )
        return d

    cfg = dict(
        formula=field(rows, "formula"),
        derivative=field(rows, "derivative_formula"),
        precursor=spec(rows, ""),
        tracers={t: {} for t in tracers},
    )
    if rows[0]["fragment"] != "MS":
        groups = defaultdict(list)
        for row in rows:
            groups[row["fragment"]].append(row)
        parts = cfg["fragments"] = {}
        for f, group in groups.items():
            d = parts[f] = spec(group, "fragment_")
            d.update(
                formula=field(group, "fragment_formula"),
                derivative=field(group, "fragment_derivative"),
            )
            ids = field(group, "atoms")
            if ids:
                d["atoms"] = [v.strip() for v in ids.split(",")]
    return cfg, ""


def correct(cfg, rows, bounds=False, *, require_success=True):
    """Reuse one molecular model across samples, fitting each sample independently."""
    e = GeneralizedMetaboliteCorrector(**cfg)
    samples = defaultdict(list)
    for r in rows:
        samples[r.get("sample") or "S1"].append(r)
    return e.correct_samples(samples, bounds, require_success=require_success)
