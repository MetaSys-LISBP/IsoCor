"""File readers, reference databases and result serialization."""
import csv
import io
import json
import re
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path
from ._progress import begin_save
from .base import require
from .correction_method import field

def read_dataframe(path, **options):
    """Read a classic MS table with caller-specified pandas options."""
    import pandas as pd
    with open(str(path), "r", encoding="utf-8") as stream:
        return pd.read_csv(stream, **options)


def read(path, delimiter="\t"):
    """Read a small table, allowing a UTF-8 byte order mark from spreadsheets."""
    with open(path, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def save(path, rows):
    """Write heterogeneous records using the union of their keys in input order."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def records(path, allowed, skip_empty=False):
    """Read a tab-separated table and retain line numbers for input errors.

    Check the header before consuming any data. DictReader would silently
    replace earlier values of a duplicated column with the last one.
    """
    with open(path, encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t")
        cols = reader.fieldnames or []
        require(
            cols and len(set(cols)) == len(cols),
            f"{path.name} has an empty or duplicate header",
        )
        unknown = [
            k
            for k in cols
            if k not in allowed
        ]
        require(
            not unknown, f"{path.name} has unrecognized columns " + ", ".join(unknown)
        )
        for no, r in enumerate(reader, 2):
            if skip_empty and all(
                not str(value or "").strip()
                for cell in r.values()
                for value in (cell if isinstance(cell, list) else [cell])
            ):
                continue
            require(
                None not in r and None not in r.values(),
                f"{path.name} line {no} has the wrong number of fields",
            )
            yield no, {k: v.strip() for k, v in r.items()}



def find_method(path, database=None):
    """Find a method next to the measurements, then in the selected database folder."""
    for folder in (Path(path).parent, Path(database) if database else None):
        if not folder or not folder.is_dir():
            continue
        hits = [
            p
            for p in folder.iterdir()
            if p.name.lower() == "method.dat" and p.is_file()
        ]
        require(len(hits) <= 1, "Multiple Method.dat files in this folder")
        if hits:
            return hits[0]


def save_sources(out, sources):
    """Save byte-for-byte copies of the method and databases used for correction."""
    out = Path(out)
    stem = re.sub("_res$", "", out.stem)
    for name, data in sources.items():
        out.with_name(stem + "_" + name).write_bytes(data)


def reference_table(method, name, database=None, database_files=None):
    """Read an explicit, local, selected or packaged reference table.

    The packaged default is used only when no higher-priority source exists.
    Return the original bytes with the parsed records for reproducible exports.
    """
    files = database_files or {}
    paths = [Path(method).parent, Path(database) if database else Path(method).parent,
             Path(__file__).parent / "data"]
    path = Path(files.get(name) or next((p / name for p in paths if (p / name).is_file()),
                                       paths[-1] / name))
    payload = path.read_bytes()
    delimiter = "," if name == "Isotopes.dat" else "\t"
    return payload, list(csv.DictReader(io.StringIO(payload.decode("utf-8-sig")), delimiter=delimiter))


def isotope_table(rows):
    """Convert isotope table rows to per-element, mass-ordered vectors."""
    data = {}
    try:
        # Keep every digit supplied in the database, as for classical MS.
        for r in sorted(rows, key=lambda r: Decimal(r["mass"])):
            entry = data.setdefault(r["element"], dict(mass=[], abundance=[]))
            entry["mass"].append(Decimal(r["mass"]))
            entry["abundance"].append(float(r["abundance"]))
    except (InvalidOperation, ValueError, TypeError) as err:
        raise ValueError("Invalid isotope database") from err
    return data


def derivative_table(rows):
    """Convert derivative table rows to name-to-formula mappings."""
    return {r["name"]: r["formula"] for r in rows}


def read_ion(method, name, isotopes=None, derivatives=None):
    """Read an ion and its reference data for MS method design."""
    from .correction_method import METHOD
    path = Path(method)
    rows = [r for _, r in records(path, METHOD) if (r.get("name") or r.get("metabolite")) == name]
    require(rows, "Select a metabolite in the method.")
    _, table = reference_table(path, "Isotopes.dat", database_files={"Isotopes.dat": isotopes})
    db = isotope_table(table)
    derivative = field(rows, "derivative_formula")
    if field(rows, "derivative"):
        _, table = reference_table(path, "Derivatives.dat", database_files={"Derivatives.dat": derivatives})
        value = derivative_table(table).get(field(rows, "derivative"))
        require(value and (not derivative or derivative == value), "Unknown or conflicting derivative.")
        derivative = value
    ion = {k: field(rows, k) for k in ("formula", "charge", "inchi", "mz", "molecule_id")}
    ion.update(name=name, derivative_formula=derivative)
    fragments = [{k: r.get(k, "") for k in ("fragment", "fragment_formula", "fragment_charge",
                  "atoms", "fragment_mz", "fragment_inchi", "fragment_derivative")}
                 for r in rows if r.get("fragment") not in ("", None, "MS")]
    return dict(ion=ion, fragments=fragments, isotopes=db)


def run_method(
    measurements,
    method,
    output=None,
    *,
    tracers=None,
    product=None,
    precursor=None,
    selected=False,
    database=None,
    database_files=None,
    bounds=False,
    assess=False,
    ppm=5,
    conditional_fit=None,
    _collect=None,
    _example_areas=False,
    _sources=None,
):
    """Generate a measurement template or correct all samples in a method.

    Args:
        measurements: TSV path, or None to generate the theoretical channels.
        method: Path to Method.dat.
        output: Optional destination. TSV for a template, TSV or JSON for
            corrected results, JSON for matrix assessment.
        tracers: Mapping of isotope names to purity and natural flags, or
            an iterable of isotope names. Defaults to pure 13C.
        product, precursor: Default analyser settings (resolution, model,
            reference). Method-specific settings take precedence and
            per-measurement resolution specifies the local resolving power.
        selected: Generate selected-precursor transitions in a template.
        database: Directory to search after the method folder for isotope
            and derivative tables. Packaged defaults are the final fallback.
        database_files: Mapping of reference filenames to explicitly chosen
            paths. Overrides both the method folder and database directory.
        bounds: Calculate feasible ranges for unresolved fractions.
        assess: Return calibrated response matrix diagnostics.
        ppm: Positive tolerance for matching measured and theoretical m/z.
        conditional_fit: Optional explicit override of Method.dat's fit policy
            (least_squares or exact, for independent spectra).

    Returns:
        List of blank channel records for a template, or a dictionary
        indexed by analyte and sample for a correction or assessment.
    """
    from . import __version__
    from .correction_method import METHOD
    from .measurements import COLUMNS
    from .datasets import _process_records

    method = Path(method)
    source = Path(measurements) if measurements else None
    out = Path(output) if output else None
    if out:
        require(
            out.resolve() not in {p.resolve() for p in (source, method) if p},
            "Choose a new output file",
        )
        require(
            out.suffix.lower()
            in ({".tsv"} if not source else {".json"} if assess else {".tsv", ".json"}),
            "Use TSV for a template or results and JSON for diagnostics.",
        )
    method_records = [r for _, r in records(method, METHOD)]
    data = [r for _, r in records(source, COLUMNS, skip_empty=True)] if source else None
    sources = {"Method.dat": method.read_bytes()}
    payload, table = reference_table(method, "Isotopes.dat", database, database_files)
    sources["Isotopes.dat"] = payload
    isotopes = isotope_table(table)
    derivatives = {}
    # A derivative table is needed only for a named derivative. Explicit
    # derivative formulas in the method require no additional database.
    if any(r.get("derivative") for r in (data if source else method_records)):
        payload, table = reference_table(method, "Derivatives.dat", database, database_files)
        sources["Derivatives.dat"] = payload
        derivatives = derivative_table(table)
    batch = _process_records(data, method_records, tracers=tracers, product=product,
                             precursor=precursor, selected=selected, isotopes=isotopes,
                             derivatives=derivatives, bounds=bounds, assess=assess,
                             ppm=ppm, conditional_fit=conditional_fit,
                             collect=_collect is not None, example_areas=_example_areas)
    if _sources is not None:
        _sources.update(sources)
    if _collect is not None:
        _collect.extend(batch["collected"])
    result = batch["result"]
    tracer_settings = batch["tracers"]
    flat, details, qc_records, failed = (batch[k] for k in
                                        ("flat", "details", "qc_records", "failed"))
    # Delay all output until every sample has been checked and corrected.
    if out:
        begin_save()
        if not source:
            save(out, result)
        else:
            if out.suffix.lower() == ".json":
                out.write_text(
                    json.dumps(result, indent=2, allow_nan=False), encoding="utf-8"
                )
            else:
                save(out, flat)
            save_sources(out, sources)
            log = dict(
                version=__version__,
                measurements=str(source),
                method=str(method),
                tracers=tracer_settings,
                product=product,
                precursor=precursor,
                ppm=ppm,
                bounds=bounds,
                assess=assess,
                targets=details,
                not_corrected=[
                    dict(metabolite=n, sample=s, error=err) for n, s, err in failed
                ],
            )
            out.with_name(re.sub("_res$", "", out.stem) + ".log").write_text(
                json.dumps(log, indent=2), encoding="utf-8"
            )
            if not assess:
                from .qc import report_path, save_qc_report

                save_qc_report(report_path(out), qc_records, settings={
                    **{k: v for k, v in log.items()
                       if k not in ("targets", "not_corrected")},
                    "measurements": source.name, "method": method.name,
                })
    return result


def correct_datasets(
    datasets,
    *,
    tracers=None,
    combine=True,
    bounds=True,
    fit="least_squares",
    output=None,
):
    """Fit a sequence of measurement paths or dictionaries of run_method options.

    Each dictionary specifies measurements, optional method and analyser defaults.
    Matching samples and metabolite names share one distribution when combine=True.
    Each file has independent intensity groups. For distinct ion forms supply
    a common molecule_id in Method.dat and consistent tracer atom numbering.
    Output is an optional new folder containing tables, settings and input copies.
    """
    from .datasets import add_acquisition, fit_acquisitions

    require(fit in ("exact", "least_squares"), "Choose exact or least_squares")
    jobs, files, inputs, seen = defaultdict(list), [], {}, set()
    qc_records = []
    for i, item in enumerate(datasets, 1):
        opts = dict(item) if isinstance(item, dict) else {"measurements": item}
        path = Path(opts.pop("measurements")).resolve()
        require(path not in seen, "Repeated measurements file: " + str(path))
        seen.add(path)
        method = opts.pop("method", None) or find_method(path, opts.get("database"))
        require(method, f"Select a method for {path.name}.")
        require(
            set(opts) <= {"product", "precursor", "database", "database_files", "ppm"},
            "Specify tracer and fit settings once for the whole run.",
        )
        key = f"D{i}"
        collected, sources = [], {}
        try:
            run_method(path, method, tracers=tracers, _collect=collected, _sources=sources, **opts)
        except Exception as exc:
            raise ValueError(f"{key} ({path.name}) — {exc}") from exc
        require(
            any(r["area"] for b in collected for r in b[4]),
            f"{key} ({path.name}) contains no measured areas.",
        )
        files.append(dict(dataset=key, measurements=path, method=method, **opts))
        inputs[key] = {"Measurements.tsv": path.read_bytes(), **sources}
        add_acquisition(jobs, qc_records, collected, key)
    batch = fit_acquisitions(jobs, qc_records, combine=combine, bounds=bounds, fit=fit)
    report, table, comparisons, channels, qc_records = (batch[k] for k in
        ("report", "table", "comparisons", "channels", "qc_records"))
    if output:
        begin_save()
        from . import __version__
        from tempfile import TemporaryDirectory

        out = Path(output)
        require(not out.exists(), "Choose a new results folder.")
        with TemporaryDirectory(dir=out.parent) as tmp:
            root = Path(tmp) / "results"
            root.mkdir()
            for key, data in inputs.items():
                (root / key).mkdir()
                for filename, payload in data.items():
                    (root / key / filename).write_bytes(payload)
            save(root / "Results.tsv", table)
            save(root / "Comparison.tsv", comparisons)
            save(root / "Channels.tsv", channels)
            settings = dict(
                version=__version__,
                datasets=files,
                tracers=tracers or ["13C"],
                combine=combine,
                fit=fit,
                bounds=bounds,
            )
            for filename, data in [
                ("Settings.json", settings),
                ("Results.json", report),
            ]:
                (root / filename).write_text(
                    json.dumps(data, default=str, allow_nan=False, indent=2),
                    encoding="utf-8",
                )
            from .qc import save_qc_report

            save_qc_report(root / "Quality_control.html", qc_records, settings={
                **settings, "datasets": [dict(f, measurements=Path(f["measurements"]).name,
                    method=Path(f["method"]).name) for f in files],
            })
            root.rename(out)
    return report


def export_design(report, output):
    """Keep distinct scales and instrument settings in separate acquisition folders."""
    from .ms_method_design import method_rows, _html

    root = Path(output)
    root.mkdir()
    p = report["plan"]
    for name, value in (("Design",p), ("Results",report)):
        (root/(name+".json")).write_text(json.dumps(value,indent=2,allow_nan=False),encoding="utf-8")
    (root/"Report.html").write_text(_html(report),encoding="utf-8")
    for i, blank in enumerate(report["measurements"],1):
        folder = root/f"A{i}"
        folder.mkdir()
        save(folder/"Method.dat", method_rows(p,i))
        save(folder/"Measurements.tsv", blank)
        def settings(spec):
            return dict(high=bool(spec),model=spec.get("model","constant"),
                        resolution=str(spec.get("resolution",60000)),reference=str(spec.get("reference",200)))
        candidate = p["candidates"][i-1]
        cfg = dict(format="IsoCor settings 1",tracers=p["tracers"],
                   product=settings(candidate.get("product",{})),precursor=settings(candidate.get("precursor",{})))
        (folder/"Settings.json").write_text(json.dumps(cfg,indent=2),encoding="utf-8")
        if p["isotopes"]:
            with (folder/"Isotopes.dat").open("w",newline="",encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow(["element","mass","abundance"])
                for e,d in p["isotopes"].items():
                    writer.writerows((e,m,a) for m,a in zip(d["mass"],d["abundance"]))
    for j,r in enumerate(report["results"],1):
        if len(r["retained"]) < r["channels"]:
            selected = defaultdict(list)
            for k in r["retained"]:
                key,n = r["references"][k-1]
                selected[key].append(report["measurements"][int(key[1:])-1][n-1])
            for key,rows in selected.items():
                save(root/key/f"Reduced_design_{j}.tsv",rows)
