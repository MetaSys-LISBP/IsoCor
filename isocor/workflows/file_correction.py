"""Coordinate file-based correction and reproducible result exports."""
import json
import re
from collections import defaultdict
from pathlib import Path
from isocor._progress import begin_save
from isocor.diagnostics import runtime_versions
from isocor.base import require
from isocor.file_io import (records, find_method, reference_table, isotope_table,
                            derivative_table, save, save_sources, staged_outputs)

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
    from isocor import __version__
    from isocor.acquisition.correction_method import METHOD
    from isocor.acquisition.measurements import COLUMNS
    from isocor.workflows.datasets import _process_records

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
    method_payload = method.read_bytes()
    measurement_payload = source.read_bytes() if source else None
    method_records = [r for _, r in records(method, METHOD, payload=method_payload)]
    data = [r for _, r in records(source, COLUMNS, skip_empty=True, payload=measurement_payload)] if source else None
    sources = {"Method.dat": method_payload}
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
        if source:
            _sources["Measurements.tsv"] = measurement_payload
    if _collect is not None:
        _collect.extend(batch["collected"])
    result = batch["result"]
    tracer_settings = batch["tracers"]
    flat, details, qc_records, failed = (batch[k] for k in
                                        ("flat", "details", "qc_records", "failed"))
    # Delay all output until every sample has been checked and corrected.
    if out:
        begin_save()
        with staged_outputs(out) as out:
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
                    environment=runtime_versions(),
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
                    from isocor.reports.quality_control import report_path, save_qc_report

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
    from isocor.workflows.datasets import add_acquisition, fit_acquisitions

    require(fit in ("exact", "least_squares"), "Choose exact or least_squares")
    jobs, files, inputs, seen = defaultdict(list), [], {}, set()
    qc_records = []
    for i, item in enumerate(datasets, 1):
        opts = dict(item) if isinstance(item, dict) else {"measurements": item}
        path = Path(opts.pop("measurements")).resolve()
        require(path not in seen, "Repeated measurements file: " + str(path))
        seen.add(path)
        method = opts.pop("method", None) or find_method(path, opts.get("database"), include_legacy=True)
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
            any(r["area"] for b in collected for r in b.channels),
            f"{key} ({path.name}) contains no measured areas.",
        )
        files.append(dict(dataset=key, measurements=path, method=method, **opts))
        inputs[key] = sources
        add_acquisition(jobs, qc_records, collected, key)
    batch = fit_acquisitions(jobs, qc_records, combine=combine, bounds=bounds, fit=fit)
    report, table, comparisons, channels, qc_records = (batch[k] for k in
        ("report", "table", "comparisons", "channels", "qc_records"))
    if output:
        begin_save()
        from isocor import __version__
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
                environment=runtime_versions(),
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
            from isocor.reports.quality_control import save_qc_report

            save_qc_report(root / "Quality_control.html", qc_records, settings={
                **settings, "datasets": [dict(f, measurements=Path(f["measurements"]).name,
                    method=Path(f["method"]).name) for f in files],
            })
            root.rename(out)
    return report


