"""IsoCor package initialisation.

We expose the Factory and the *metabolite corrector* classes at the package level
for convenience.
"""

# Version number MUST be maintained here (x.y.z format)
__version__ = '3.0.0'

from isocor.mscorrectors import MetaboliteCorrectorFactory
from isocor.mscorrectors import LowResMetaboliteCorrector, HighResMetaboliteCorrector

# The MS/MS model accepts in-memory channel records and has no GUI dependencies.
# Keep the three established v2 names above as direct imports, including the factory.
from isocor.generalized_corrector import GeneralizedMetaboliteCorrector, Experiment, ion_mz


def correct_file(measurements, *, bounds=False, assess=False, method=None, output=None, **options):
    """Correct a batch of MS or MS/MS measurements.

    Args:
        measurements: Path to the tab-separated peak areas.
        bounds: Compute ranges for quantities unresolved by the data.
        assess: Assess calibrated matrix rank instead of fitting peak areas.
        method: Optional path to Method.dat. Otherwise search beside the
            measurements, then in the supplied database directory.
        output: Optional TSV or JSON destination (JSON for assessment).
            Method-based corrections also save the method, databases, log
            and a standalone HTML quality-control report.
        **options: Method-based settings (tracers, product, precursor,
            database and ppm). See :func:`isocor.method.run_method`.

    Returns:
        A dictionary indexed by metabolite (and derivative, when present)
        and sample. Each correction contains the quantities and diagnostics
        returned by GeneralizedMetaboliteCorrector.correct(). With assess=True, the values
        describe the calibrated response matrix.

    If no Method.dat is found, the experiment.dat format is supported.
    Omit output to perform the correction entirely in memory.
    """
    # Keep optional file readers out of the import path of the v2 API.
    from .method import find_method, run_method
    selected_method=method or find_method(measurements,options.get("database"))
    if selected_method:
        return run_method(measurements,selected_method,output,bounds=bounds,assess=assess,**options)
    if options or output:
        raise ValueError("Provide Method.dat for these options.")
    from .experiment_file import calculate, load_batch
    return calculate(load_batch(measurements), bounds=bounds, assess=assess)

def measurements_template(method, output=None, **options):
    """List theoretically measurable tracer channels for a method.

    Supply the same tracer and resolution settings as for correct_file().
    Set selected=True to include Q1 selection. The returned list contains
    measurement records with empty sample and area fields. If output is
    provided, write these records as a tab-separated file.
    """
    from .method import run_method
    return run_method(None,method,output,**options)

from .datasets import correct_datasets

from .qc import write_qc_report
from .design import design_method, export_design
