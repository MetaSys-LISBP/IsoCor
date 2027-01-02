"""Measure complete correction workflows, including output and HTML reports.

Each invocation uses synthetic measurements in a temporary directory.
The input template is prepared before timing. Use the same arguments
and --repository to compare two source checkouts in separate processes.

Examples:
    python validation/benchmark_correction.py --case classic --samples 100 --ions 10
    python validation/benchmark_correction.py --case ms-high --samples 100
    python validation/benchmark_correction.py --case msms-selected --samples 10 --bounds
    python validation/benchmark_correction.py --case joint --samples 100 --bounds

The results describe these synthetic cases, not a particular analytical method.
"""
import argparse
import contextlib
import csv
import json
import os
from pathlib import Path
import sys
import tempfile
import time


def write_table(path, rows):
    """Write all columns in their first-occurrence order."""
    names = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, names, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def classic(root, folder, samples, ions):
    from isocor.ui.isocorcli import start_cli
    example = root / "examples/MS/Single_13C_fumarate_low_resolution"
    with (example / "Measurements.tsv").open(newline="", encoding="utf-8") as handle:
        source = list(csv.DictReader(handle, delimiter="\t"))
    with (example / "Metabolites.dat").open(newline="", encoding="utf-8") as handle:
        formula = next(r for r in csv.DictReader(handle, delimiter="\t") if r["name"] == "Fum")
    rows = [dict(r, sample=f"S{i:05d}", metabolite=f"Ion{j:04d}",
                 area=float(r["area"])*(1+i/1000))
            for j in range(ions) for i in range(samples) for r in source]
    method = folder / "Method.dat"
    measurement = folder / "Measurements.tsv"
    write_table(method, [dict(formula,name=f"Ion{j:04d}") for j in range(ions)])
    write_table(measurement, rows)
    # Include the CLI input parsing, grouping, construction and correction,
    # TSV output, logs and optional HTML report in the timed operation.
    old_argv = sys.argv
    sys.argv = ["isocorcli", str(measurement), "-t", "13C", "-M", str(method),
                "-I", str(example/"Isotopes.dat"), "-D", str(example/"Derivatives.dat"),
                "--report", str(folder/"Quality_control.html")]
    try:
        with (folder/"Results.tsv").open("w",encoding="utf-8") as result, (
                folder/"Correction.log").open("w",encoding="utf-8") as log:
            start = time.perf_counter()
            with contextlib.redirect_stdout(result), contextlib.redirect_stderr(log):
                start_cli()
            elapsed = time.perf_counter()-start
    finally:
        sys.argv = old_argv
    with (folder/"Results.tsv").open(newline="",encoding="utf-8") as handle:
        table = list(csv.DictReader(handle, delimiter="\t"))
    if len(table)!=len(rows) or not all(r["isotopologue_fraction"] for r in table):
        raise RuntimeError("The benchmark did not correct every measurement")
    return elapsed, len(rows), len(table)


def generalized(folder, case, samples, ions, bounds):
    try:
        from isocor.workflows.file_correction import run_method
    except ImportError:
        from isocor.file_io import run_method
    tracers = {"13C":{"purity":[.01,.99],"natural":True},
               "15N":{"purity":[.005,.995],"natural":True}}
    settings = dict(resolution=1e6, model="constant", reference=200)
    product = settings if case=="ms-high" else None
    selected = case=="msms-selected"
    definitions = []
    for j in range(ions):
        definition = dict(name=f"Ion{j:04d}", formula="C12H22N2O6", charge=1)
        if selected:
            definition.update(formula="C6H12N2O3",fragment="F",fragment_formula="C3H6NO",
                              fragment_charge=1,atoms="C1-3,N1")
        definitions.append(definition)
    method = folder/"Method.dat"
    measurement = folder/"Measurements.tsv"
    write_table(method,definitions)
    template = run_method(None,method,tracers=tracers,product=product,selected=selected,
                          _example_areas=True)
    rows = [dict(r,sample=f"S{i:05d}",area=float(r["area"])*(1+i/1000))
            for i in range(samples) for r in template]
    write_table(measurement,rows)
    start=time.perf_counter()
    result=run_method(measurement,method,output=folder/"Results.json",
                      tracers=tracers,product=product,bounds=bounds)
    elapsed=time.perf_counter()-start
    corrected=[r for group in result.values() for r in group.values()]
    if len(corrected)!=ions*samples or any(r["fit"]=="not corrected" for r in corrected):
        raise RuntimeError("The benchmark did not correct every sample")
    return elapsed,len(rows),sum(len(r["quantities"]) for r in corrected)


def joint(root, folder, samples, ions, bounds):
    """Time the combined and individual corrections of complementary MS/MS data."""
    from isocor import correct_datasets
    example = root / "examples/Joint_MS_MSMS"
    with (example / "Method.dat").open(newline="", encoding="utf-8") as handle:
        method_rows = list(csv.DictReader(handle, delimiter="\t"))
    method = folder / "Method.dat"
    write_table(method, [dict(r, name=f"Ion{j:04d}")
                         for j in range(ions) for r in method_rows])
    acquisitions, count = [], 0
    for filename in ("MS.tsv", "MSMS.tsv"):
        with (example / filename).open(newline="", encoding="utf-8") as handle:
            source = list(csv.DictReader(handle, delimiter="\t"))
        rows = [dict(r, sample=f"S{i:05d}", metabolite=f"Ion{j:04d}",
                     area=float(r["area"])*(1+i/1000))
                for j in range(ions) for i in range(samples) for r in source]
        path = folder / filename
        write_table(path, rows)
        acquisitions.append(dict(measurements=path, method=method))
        count += len(rows)
    start = time.perf_counter()
    report = correct_datasets(acquisitions, tracers=["13C", "15N"],
                              bounds=bounds, output=folder/"Results")
    elapsed = time.perf_counter()-start
    corrected = report["results"]
    if len(corrected) != ions*samples or any(r["fit"] == "not corrected" for r in corrected):
        raise RuntimeError("The benchmark did not correct every sample")
    return elapsed, count, sum(len(r["quantities"]) for r in corrected)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("classic","ms-nominal","ms-high","msms-selected","joint"),default="classic")
    parser.add_argument("--samples",type=int,default=10)
    parser.add_argument("--ions",type=int,default=1)
    parser.add_argument("--bounds",action="store_true")
    parser.add_argument("--repository",type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument("--keep-output",type=Path,help="Use a new directory instead of temporary storage")
    args=parser.parse_args()
    if args.samples < 1 or args.ions < 1:
        parser.error("Choose positive sample and ion counts")
    if args.case=="classic" and args.bounds:
        parser.error("The classic workflow does not calculate feasible ranges")
    root=args.repository.resolve()
    sys.path.insert(0,str(root))
    with tempfile.TemporaryDirectory() as tmp:
        folder=args.keep_output or Path(tmp)
        if args.keep_output:
            folder.mkdir(parents=True,exist_ok=False)
        if args.case=="classic":
            elapsed,rows,quantities=classic(root,folder,args.samples,args.ions)
        elif args.case=="joint":
            elapsed,rows,quantities=joint(root,folder,args.samples,args.ions,args.bounds)
        else:
            elapsed,rows,quantities=generalized(folder,args.case,args.samples,args.ions,args.bounds)
        # ru_maxrss includes interpreter and template preparation. On Windows
        # resource is absent; the timing remains usable.
        peak=None
        try:
            import resource
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            peak=peak/(1024**2) if sys.platform=="darwin" else peak/1024
        except ImportError:
            pass
        print(json.dumps(dict(case=args.case,samples=args.samples,ions=args.ions,
                   measurements=rows,reported_quantities=quantities,bounds=args.bounds,
                   seconds=elapsed,peak_process_mib=peak),sort_keys=True))


if __name__=="__main__":
    main()
