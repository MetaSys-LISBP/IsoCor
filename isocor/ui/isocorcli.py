import argparse
import csv
import json
import isocor as hr
import isocor.ui.isocordb
from isocor.ui.isocordb import legacy_results_frame
import numpy as np
import io
import logging
from pathlib import Path
import sys


def process(args):
    """Run the original single-tracer MS workflow and its stdout format."""
    # The unified parser collects repeated options. This workflow requires
    # one tracer and one purity vector, just as the original CLI did.
    if isinstance(args.tracer, list):
        if len(args.tracer) != 1:
            raise ValueError("Provide one tracer for this MS workflow.")
        args.tracer = args.tracer[0]
    purity = getattr(args, "tracer_purity", None)
    if purity and isinstance(purity[0], str):
        if len(purity) != 1:
            raise ValueError("Provide one purity vector for this MS workflow.")
        value = purity[0]
        if "=" in value:
            tracer, value = value.split("=", 1)
            if tracer != args.tracer:
                raise ValueError("Unknown tracer purity.")
        args.tracer_purity = [float(item) for item in value.split(",")]
    # create logger (should be root to catch all 'mscorrectors' loggers)
    logger = logging.getLogger()
    formatter = logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s', "%Y-%m-%d %H:%M:%S")
    # sends logging output to sys.stderr
    strm_hdlr = logging.StreamHandler()
    strm_hdlr.setFormatter(formatter)
    logger.addHandler(strm_hdlr)

    if hasattr(args, 'verbose'):
        logger.setLevel(logging.DEBUG)
    else:
        logger.setLevel(logging.INFO)

    # create environment
    baseenv = isocor.ui.isocordb.EnvComputing()
    def reference(flag, name):
        if hasattr(args, flag):
            return Path(getattr(args, flag))
        # Keep the original working-directory defaults. A method selected
        # explicitly may also use adjacent or packaged reference tables.
        path = Path(name)
        if path.is_file() or not hasattr(args, "M"):
            return path
        adjacent = Path(args.M).parent / name
        return adjacent if adjacent.is_file() else Path(hr.__file__).parent / "data" / name

    baseenv.registerIsopotes(reference("I", "Isotopes.dat"))
    baseenv.registerDerivativesDB(reference("D", "Derivatives.dat"))
    if hasattr(args, 'M'):
        baseenv.registerMetabolitesDB(Path(args.M))
    else:
        baseenv.registerMetabolitesDB()

    try:
        # get correction parameters
        data_isotopes = baseenv.dictIsotopes
        tracer = args.tracer
        if not(tracer in baseenv.dfIsotopes['name'].unique()):
            raise ValueError(
                "Can't find tracer named '{}'. Eventually check the case in your Isotopes file".format(tracer))
        tracer_purity = getattr(args, 'tracer_purity', None)
        if tracer_purity:
            if any(i < 0 for i in tracer_purity) or any(i > 1 for i in tracer_purity) or sum(tracer_purity) != 1:
                raise ValueError(
                    "Purity values ({}) should be within the range [0, 1], and their sum should be 1.".format(tracer_purity))
        correct_NA_tracer = True if hasattr(
            args, 'correct_NA_tracer') else False
        resolution = getattr(args, 'resolution', None)
        mz_of_resolution = getattr(args, 'mz_of_resolution', None)
        resolution_formula_code = getattr(
            args, 'resolution_formula_code', None)
        if resolution_formula_code == 'datafile':
            useformula = False
        else:
            useformula = True
        HRmode = resolution or mz_of_resolution or resolution_formula_code
        if HRmode:
            if not resolution:
                raise ValueError(
                    "Applying correction to high-resolution data: 'resolution' should be provided.")
            if not mz_of_resolution:
                raise ValueError(
                    "Applying correction to high-resolution data: 'mz_of_resolution' should be provided.")
            if not resolution_formula_code:
                raise ValueError(
                    "Applying correction to high-resolution data: 'resolution_formula' should be provided.")
            if resolution <= 0:
                raise ValueError(
                    "Resolution '{}' should be a positive number.".format(resolution))
            if mz_of_resolution <= 0:
                raise ValueError(
                    "mz at which resolution is measured '{}' should be a positive number.".format(mz_of_resolution))

        baseenv.registerDatafile(Path(args.inputdata), useformula)
    except Exception as err:
        logger.error(
            "wrong parameters. Check for errors above. {}".format(err))
        raise

    # log general information on the process
    logger.info('------------------------------------------------')
    logger.info("Correction process")
    logger.info('------------------------------------------------')
    logger.info("   data files")
    logger.info("      data file: {}".format(args.inputdata))
    logger.info("      derivatives database: {}".format(
        getattr(args, 'D', 'Derivatives.dat')))
    logger.info("      metabolites database: {}".format(
        getattr(args, 'M', 'Metabolites.dat')))
    logger.info("      isotopes database: {}".format(
        getattr(args, 'I', 'Isotopes.dat')))
    logger.info("   correction parameters")
    logger.info("      isotopic tracer: {}".format(tracer))
    logger.info("      correct natural abundance of the tracer element: {}".format(
        correct_NA_tracer))
    logger.info("      isotopic purity of the tracer: {}".format(tracer_purity))
    if HRmode:
        logger.info("      mode: high-resolution")
        logger.info("         formula code: {}".format(
            resolution_formula_code))
        if useformula:
            logger.info(
                "         instrument resolution: {}".format(resolution))
        if resolution_formula_code != 'constant':
            logger.info("         at mz: {}".format(mz_of_resolution))
    else:
        logger.info("      mode: low-resolution")
    logger.info("   natural abundance of isotopes")
    logger.info("   {}".format(data_isotopes))
    logger.info("   IsoCor version: {}".format(hr.__version__))

    # initialize error dict
    errors = {'labels': [], 'measurements': []}

    labels = baseenv.getLabelsList(useformula)
    logger.info('------------------------------------------------')
    logger.info('Constructing correctors for all (metabolite, derivative)...')
    logger.info('------------------------------------------------')
    dictMetabolites = {}
    for label in labels:
        try:
            logger.debug("constructing {}...".format(label))
            if HRmode:
                if not useformula:
                    resolution = label[2]
                    resolution_formula_code = 'constant'
                dictMetabolites[label] = hr.MetaboliteCorrectorFactory(
                    formula=baseenv.getMetaboliteFormula(label[0]), tracer=tracer, resolution=resolution, label=label[0],
                    data_isotopes=data_isotopes, mz_of_resolution=mz_of_resolution,
                    derivative_formula=baseenv.getDerivativeFormula(label[1]), tracer_purity=tracer_purity,
                    correct_NA_tracer=correct_NA_tracer, resolution_formula_code=resolution_formula_code,
                    charge=baseenv.getMetaboliteCharge(label[0]))
            else:
                dictMetabolites[label] = hr.MetaboliteCorrectorFactory(
                    formula=baseenv.getMetaboliteFormula(label[0]), tracer=tracer, label=label[0],
                    data_isotopes=data_isotopes,
                    derivative_formula=baseenv.getDerivativeFormula(label[1]), tracer_purity=tracer_purity,
                    correct_NA_tracer=correct_NA_tracer)
            logger.info("{} successfully constructed.".format(label))
        except Exception as err:
            dictMetabolites[label] = None
            errors['labels'] = errors['labels'] + [label]
            logger.error("cannot construct {}: {}".format(label, err))

    logger.info('------------------------------------------------')
    logger.info('Correcting raw MS data...')
    logger.info('------------------------------------------------')
    from ..qc import legacy_record, write_qc_report
    qc_records = []
    report = getattr(args, "report", None)
    if report and Path(report).resolve() == Path(args.inputdata).resolve():
        raise ValueError("Choose a new report filename.")
    result_indices, result_values = [], []
    for label in labels:
        metabo = dictMetabolites[label]
        matrix_diagnostics = {}
        series, series_err = baseenv.getDataSerie(label, useformula)
        for sample, error, raw in series_err:
            if report:
                qc_records.append(legacy_record(sample, label, tracer, error=error))
            errors['measurements'].append(f"{sample} - {label}")
            logger.error(f"{sample} - {label}: {error}")
            for index, value in raw:
                # Keep the original measured row, but no invented correction.
                result_indices.append((sample, label[0], label[1], index, ''))
                result_values.append((value, np.nan, np.nan, np.nan, np.nan))
        for serie in series:
            error = None
            if metabo:
                try:
                    isotopic_inchi = metabo.isotopic_inchi
                    valuesCorrected = metabo.correct(serie[1])
                    logger.info("{} - {}: processed".format(serie[0], label))
                except Exception as err:
                    error = str(err) or type(err).__name__
                    isotopic_inchi = ['']*len(serie[1])
                    valuesCorrected = ([np.nan]*len(serie[1]), [np.nan]
                                       * len(serie[1]), [np.nan]*len(serie[1]), np.nan)
                    logger.error("{} - {}: {}".format(serie[0], label, err))
                    errors['measurements'] = errors['measurements'] + \
                        ["{} - {}".format(serie[0], label)]
            else:
                error = "Corrector could not be constructed."
                isotopic_inchi = ['']*len(serie[1])
                valuesCorrected = ([np.nan]*len(serie[1]), [np.nan]
                                   * len(serie[1]), [np.nan]*len(serie[1]), np.nan)
                errors['measurements'] = errors['measurements'] + \
                    ["{} - {}".format(serie[0], label)]
                logger.error(
                    "{} - {}: (metabolite, derivative) corrector could not be constructed.".format(serie[0], label))
            if report:
                qc_records.append(legacy_record(serie[0], label, tracer, serie[1], valuesCorrected,
                    metabo.correction_matrix if not error else None, error,
                    matrix_diagnostics=matrix_diagnostics))
            for i, line in enumerate(zip(*(serie[1], valuesCorrected[0], valuesCorrected[1], valuesCorrected[2], [valuesCorrected[3]]*len(valuesCorrected[0])))):
                result_indices.append((serie[0], label[0], label[1], i, isotopic_inchi[i]))
                result_values.append(line)
    df = legacy_results_frame(result_indices, result_values)

    # summary results for logs
    logger.info('------------------------------------------------')
    logger.info("Correction process summary")
    logger.info('------------------------------------------------')
    logger.info("   number of samples: {}".format(
        len(baseenv.getSamplesList())))
    if useformula:
        logger.info(
            "   number of (metabolite, derivative): {}".format(len(labels)))
    else:
        logger.info(
            "   number of (metabolite, derivative, resolution): {}".format(len(labels)))
    nb_errors = len(errors['labels']) + len(errors['measurements'])
    logger.info("   errors: {}".format(nb_errors))
    if nb_errors:
        logger.info("      {} errors during construction of (metabolite, derivative) correctors".format(
            len(errors['labels'])))
        logger.info("      {} errors during correction of measurements".format(
            len(errors['measurements'])))
        logger.info("      detailed information on errors are provided above.")

    if report:
        write_qc_report(report, qc_records, settings=dict(measurements=Path(args.inputdata).name,
            tracer=tracer, tracer_purity=tracer_purity, correct_natural_abundance=correct_NA_tracer,
            resolution=resolution, reference_mz=mz_of_resolution, resolution_model=resolution_formula_code))
        logger.info("Quality control report: %s", report)
    output = io.StringIO()
    df.to_csv(output, sep='\t')
    output.seek(0)
    print(output.read())


def parseArgs():
    """Build the single correction CLI, retaining the original MS options."""
    parser = argparse.ArgumentParser(
        argument_default=argparse.SUPPRESS,
        description="Correct MS and MS/MS measurements for naturally occurring isotopes and tracer purity.")
    parser.add_argument("inputdata", help="Measurements file, or Method.dat with --template")
    parser.add_argument("-M", help="Path to the classic metabolites database (or Method.dat; method-specific inputs select method-based correction)")
    parser.add_argument("-D", help="Path to the optional derivatives database")
    parser.add_argument("-I", help="Path to the isotopes database")
    parser.add_argument("--method", help="Path to Method.dat (otherwise located beside the measurements)")
    parser.add_argument("-t", "--tracer", action="append",
                        help="Isotopic tracer, e.g. 13C; repeat for multiple tracers")
    parser.add_argument("-p", "--tracer_purity", "--purity", action="append",
                        help="Purity vector, e.g. 0.01,0.99 or 13C=0.01,0.99; repeat per tracer")
    parser.add_argument("-n", "--correct_NA_tracer", action="store_true",
                        help="Correct natural abundance of all selected tracer elements")
    parser.add_argument("--natural", action="append", metavar="TRACER",
                        help="Correct natural abundance of this tracer; repeat per tracer")
    parser.add_argument("-r", "--resolution", type=float, help="MS or product analyser resolving power")
    parser.add_argument("-m", "--mz_of_resolution", "--reference", type=float,
                        help="Reference m/z for resolving power")
    parser.add_argument("-f", "--resolution_formula_code", "--model",
                        choices=hr.HighResMetaboliteCorrector.RES_FORMULAS, help="Resolution model")
    parser.add_argument("--precursor-resolution", type=float, help="Precursor analyser resolving power")
    parser.add_argument("--precursor-reference", type=float, help="Precursor reference m/z")
    parser.add_argument("--precursor-model", choices=("constant", "orbitrap", "ft-icr"),
                        help="Precursor resolution model")
    parser.add_argument("-o", "--output", help="Method-based results (TSV or JSON), template or new output folder")
    parser.add_argument("--template", action="store_true", help="Generate a theoretical measurements TSV")
    parser.add_argument("--selected", action="store_true", help="Include precursor selections in the template")
    parser.add_argument("--bounds", action="store_true", help="Compute feasible ranges for unresolved fractions")
    parser.add_argument("--assess", action="store_true", help="Assess calibrated response information (JSON)")
    parser.add_argument("--ppm", type=float, help="Tolerance for matching measured and theoretical m/z (default 5)")
    parser.add_argument("--add", action="append", metavar="MEASUREMENTS",
                        help="Add an acquisition with its own adjacent Method.dat; repeat as needed")
    parser.add_argument("--separate", action="store_true", help="Process added files independently")
    parser.add_argument("--exact", action="store_true", help="Require compatible independently scaled spectra")
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable verbose logs")
    parser.add_argument("--report", metavar="HTML", help="Save a standalone quality-control report (original MS workflow)")
    return parser


def _method_options(args, parser):
    """Interpret identical tracer and resolution options for method-based correction."""
    from ..base import require
    tracers = getattr(args, "tracer", None) or ["13C"]
    natural = getattr(args, "natural", [])
    require(len(tracers) == len(set(tracers)) and set(natural) <= set(tracers),
            "Check tracer names")
    settings = {t: dict(natural=getattr(args, "correct_NA_tracer", False) or t in natural)
                for t in tracers}
    for entry in getattr(args, "tracer_purity", []):
        if "=" in entry:
            tracer, value = entry.split("=", 1)
        elif len(tracers) == 1:
            tracer, value = tracers[0], entry
        else:
            parser.error("For multiple tracers use --purity TRACER=VECTOR.")
        require(tracer in settings and "purity" not in settings[tracer], "Unknown or repeated tracer purity")
        settings[tracer]["purity"] = list(map(float, value.split(",")))

    def stage(resolution, reference, model):
        if model == "datafile":
            # Per-row resolving powers are already read from the measurements.
            return {}
        if resolution is None:
            return {}
        require(resolution > 0 and (reference is None or reference > 0),
                "Specify positive resolution and reference m/z.")
        return dict(resolution=resolution, reference=200 if reference is None else reference,
                    model=model or "constant")

    product = stage(getattr(args, "resolution", None),
                    getattr(args, "mz_of_resolution", None),
                    getattr(args, "resolution_formula_code", None))
    precursor = stage(getattr(args, "precursor_resolution", None),
                      getattr(args, "precursor_reference", None),
                      getattr(args, "precursor_model", None))
    databases = {name: getattr(args, flag) for name, flag in
                 (("Isotopes.dat", "I"), ("Derivatives.dat", "D")) if hasattr(args, flag)}
    return settings, dict(product=product, precursor=precursor, ppm=getattr(args, "ppm", 5),
                          database_files=databases)


def _run_method_cli(args, parser, method):
    """Execute the same file-based correction and template API as the GUI."""
    from ..file_io import run_method
    from ..qc import fit_warnings

    path = Path(args.inputdata)
    output = getattr(args, "output", None)
    tracers, options = _method_options(args, parser)
    added = getattr(args, "add", [])
    separate = getattr(args, "separate", False)
    template = getattr(args, "template", False)
    assess = getattr(args, "assess", False)
    selected = getattr(args, "selected", False)
    bounds = getattr(args, "bounds", False)
    exact = getattr(args, "exact", False)
    if separate and not added:
        parser.error("--separate requires --add")
    if selected and not template:
        parser.error("--selected requires --template")
    if template and assess:
        parser.error("Choose either --template or --assess")
    if added:
        from ..file_io import correct_datasets
        if template:
            parser.error("--add requires measurement files")
        jobs = [dict(measurements=f, method=method if i == 0 else None, **options)
                for i, f in enumerate([path]+added)]
        report = correct_datasets(jobs, tracers=tracers, combine=not separate,
                                  fit="exact" if exact else "least_squares",
                                  bounds=bounds, output=None if assess else output)
        for message in fit_warnings(report["results"]):
            print(f"Warning: {message}", file=sys.stderr)
        if assess and output:
            with open(output, "x", encoding="utf-8") as stream:
                json.dump(report["comparison"], stream, indent=2)
        elif not output:
            print(json.dumps(report["comparison"] if assess else report["results"], indent=2, allow_nan=False))
        return
    if not method:
        parser.error("Provide Method.dat or place it beside the measurements.")
    results = run_method(None if template else path, method, output,
                         tracers=tracers, selected=selected, bounds=bounds,
                         assess=assess, conditional_fit="exact" if exact else None, **options)
    if not template:
        for message in fit_warnings(results):
            print(f"Warning: {message}", file=sys.stderr)
    if output is None:
        if template:
            import csv
            fields = list(dict.fromkeys(k for row in results for k in row))
            writer = csv.DictWriter(sys.stdout, fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(results)
        else:
            print(json.dumps(results, indent=2, allow_nan=False))


def start_cli():
    """Select the supported file workflow without changing the original MS syntax."""
    from ..file_io import find_method
    parser = parseArgs()
    args = parser.parse_args()
    method = getattr(args, "method", None)
    # Preserve the original output format for classic MS inputs. Method
    # or measurement columns specific to other acquisitions must never be
    # silently ignored, irrespective of the selected database's filename.
    new_options = ("method", "output", "template", "selected", "bounds", "assess",
                   "add", "separate", "exact", "natural", "ppm", "precursor_resolution",
                   "precursor_reference", "precursor_model")
    requested = any(hasattr(args, name) for name in new_options)
    requested = requested or len(getattr(args, "tracer", [])) > 1
    if not requested:
        from ..correction_method import METHOD
        from ..measurements import COLUMNS

        def header(path):
            with Path(path).open(encoding="utf-8-sig", newline="") as stream:
                return set(next(csv.reader(stream, delimiter="\t"), []))

        classic_method = {"name", "formula", "charge", "inchi"}
        classic_data = {"sample", "metabolite", "derivative", "isotopologue", "area", "resolution"}
        definitions = Path(getattr(args, "M", "Metabolites.dat"))
        if definitions.is_file():
            requested = bool(header(definitions) & (METHOD - classic_method))
        measures = header(args.inputdata)
        requested = requested or bool(measures & (COLUMNS - classic_data))
        # A modern intact-ion table does not require the derivative column.
        requested = requested or (
            classic_data - {"derivative", "resolution"} <= measures
            and "derivative" not in measures
        )
        if requested and not hasattr(args, "M"):
            method = find_method(args.inputdata) or (definitions if definitions.is_file() else None)
    if getattr(args, "template", False):
        method = method or getattr(args, "M", None) or args.inputdata
    elif requested:
        method = method or getattr(args, "M", None) or find_method(args.inputdata)
    elif not hasattr(args, "M"):
        method = find_method(args.inputdata)
    if method or requested:
        if hasattr(args, "report"):
            parser.error("--report is for the original MS workflow. Method-based correction saves its report with -o.")
        return _run_method_cli(args, parser, method)
    if not hasattr(args, "tracer"):
        parser.error("the following arguments are required: -t/--tracer")
    return process(args)
