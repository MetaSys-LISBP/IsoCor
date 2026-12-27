"""Correct MS and MS/MS measurements using an experiment table or JSON file."""

import argparse
import json
import sys
from pathlib import Path
from ..advanced import save, run, export
from ..generalized_corrector import require
from ..qc import fit_warnings


def _warn(results):
    """Report poorly fitted samples on the error stream."""
    for message in fit_warnings(results):
        print(f"Warning: {message}", file=sys.stderr)


def main():
    """Dispatch the new formats without changing the v2 argument parser."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "config",
        help="Measurements TSV beside Method.dat or experiment.dat, method file for a template, or JSON configuration",
    )
    parser.add_argument(
        "measurements", nargs="?", help="Measurements TSV for the JSON workflow"
    )
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument(
        "--template", action="store_true", help="Generate blank channels as TSV"
    )
    parser.add_argument(
        "--selected",
        action="store_true",
        help="Include precursor selections in the template",
    )
    parser.add_argument(
        "--bounds", action="store_true", help="Compute bounds for ambiguous fractions"
    )
    parser.add_argument(
        "--assess",
        action="store_true",
        help="Save design diagnostics as JSON without fitting areas",
    )
    # Keep the optional advanced JSON format explicit. In particular a
    # measurement file with a sibling experiment.dat needs no second path.
    parser.add_argument("--method", help="Path to Method.dat (otherwise located beside the measurements)")
    parser.add_argument("-t", "--tracer", action="append", help="Tracer isotope (repeat for multiple elements, default 13C)")
    parser.add_argument("-p", "--purity", action="append", default=[], help="Tracer purity, e.g. 13C=0.01,0.99; repeat per tracer")
    parser.add_argument("-n", "--natural", action="append", default=[], help="Correct natural abundance of this tracer; repeat per tracer")
    parser.add_argument("--ppm", type=float, default=5, help="Tolerance for matching measured and theoretical m/z (default 5 ppm)")
    for prefix in ("", "precursor-"):
        parser.add_argument("--" + prefix + "resolution", type=float, help="Resolving power; omit for nominal resolution")
        parser.add_argument("--" + prefix + "reference", type=float, default=200, help="Reference m/z of the resolving power (default 200)")
        parser.add_argument(
            "--" + prefix + "model",
            default="constant",
            choices=("orbitrap", "ft-icr", "constant"),
        )
    parser.add_argument("--add", action="append", default=[], metavar="MEASUREMENTS",
                        help="Add an acquisition with its own adjacent Method.dat. Output is a new folder.")
    parser.add_argument("--separate", action="store_true", help="Process added files independently")
    parser.add_argument("--exact", action="store_true", help="Require compatible independently scaled spectra")
    args = vars(parser.parse_args())
    added = args.pop("add")
    separate = args.pop("separate")
    exact = args.pop("exact")
    if separate and not added:
        parser.error("--separate requires --add")
    from ..method import find_method, run_method

    path = Path(args["config"])
    method = args.pop("method")
    if not method and args["template"] and path.name.lower() == "method.dat":
        method = path
    if not method and path.suffix.lower() == ".tsv" and not args["measurements"]:
        method = find_method(path)
    tracers = args.pop("tracer")
    purities = args.pop("purity")
    natural = args.pop("natural")
    ppm = args.pop("ppm")

    def stage(prefix):
        """Collect the options for one analyser; no resolving power means nominal acquisition."""
        values = {k: args.pop(prefix + k) for k in ("resolution", "model", "reference")}
        return values if values["resolution"] else {}

    product, precursor = stage(""), stage("precursor_")
    if method or added:
        ts = tracers or ["13C"]
        require(
            len(ts) == len(set(ts)) and set(natural) <= set(ts), "Check tracer names"
        )
        options = {t: dict(natural=t in natural) for t in ts}
        for entry in purities:
            t, values = entry.split("=", 1)
            require(t in options, "Unknown tracer purity")
            options[t]["purity"] = list(map(float, values.split(",")))
        if added:
            from ..datasets import correct_datasets
            if args["template"] or args["measurements"] or args["selected"]:
                parser.error("--add requires measurement files")
            jobs = [dict(measurements=f, method=method if i==0 else None,
                         product=product, precursor=precursor, ppm=ppm)
                    for i,f in enumerate([path]+added)]
            report = correct_datasets(jobs,tracers=options,combine=not separate,
                         fit="exact" if exact else "least_squares",bounds=args["bounds"],
                         output=None if args["assess"] else args["output"])
            _warn(report["results"])
            if args["assess"]:
                with open(args["output"],"x",encoding="utf-8") as stream:
                    json.dump(report["comparison"],stream,indent=2)
            return
        results = run_method(
            None if args["template"] else path,
            method,
            args["output"],
            tracers=options,
            product=product,
            precursor=precursor,
            ppm=ppm,
            selected=args["selected"],
            bounds=args["bounds"],
            assess=args["assess"], conditional_fit="exact" if exact else None,
        )
        if not args["template"]:
            _warn(results)
        return
    require(not exact, "Set conditional_fit=exact in experiment.dat or JSON configuration.")
    require(
        not (tracers or purities or natural or product or precursor),
        "Provide Method.dat for these options",
    )
    out = Path(args.pop("output"))
    source = Path(args["config"])
    if args["template"] and source.name.lower() == "experiment.dat":
        from ..experiment_file import template

        require(out.suffix.lower() == ".tsv", "Save the template as .tsv")
        save(out, template(source, args["selected"]))
        return
    if (
        not args["measurements"]
        and source.suffix.lower() == ".tsv"
        and not args["template"]
    ):
        from ..experiment_file import write
        from .. import correct_file

        require(source.resolve() != out.resolve(), "Choose a new output file")
        result = correct_file(source, bounds=args["bounds"], assess=args["assess"])
        write(out, result, args["assess"])
        _warn(result)
        if not args["assess"]:
            from ..qc import report_path, save_qc_report
            save_qc_report(report_path(out), result, settings={"measurements": source.name})
        return
    if not args["template"] and not args["measurements"]:
        parser.error("Provide measurements or --template")
    result = run(**args)
    if args["template"]:
        save(out, result)
    elif args["assess"]:
        out.write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    else:
        export(out, result)
        _warn(result)
        from ..qc import report_path, save_qc_report
        save_qc_report(report_path(out), result, settings={"configuration": source.name,
            "measurements": Path(args["measurements"]).name})
