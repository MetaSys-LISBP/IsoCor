"""IsoCor package initialisation.

We expose the Factory and the *metabolite corrector* classes at the package level
for convenience.
"""

# Version number MUST be maintained here (x.y.z format)
__version__ = '3.0.0'

from isocor.mscorrectors import MetaboliteCorrectorFactory
from isocor.mscorrectors import LowResMetaboliteCorrector, HighResMetaboliteCorrector

from isocor.mscorrectors import GeneralizedMetaboliteCorrector
from isocor.base import ion_mz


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
            database and ppm). See :func:`isocor.workflows.file_correction.run_method`.

    Returns:
        A dictionary indexed by metabolite (and derivative, when present)
        and sample. Each correction contains the quantities and diagnostics
        returned by GeneralizedMetaboliteCorrector.correct(). With assess=True, the values
        describe the calibrated response matrix.

    Omit output to return the results without writing files. For an entirely
    in-memory workflow, use correct_records().
    """
    # Keep optional file readers out of the import path of the v2 API.
    from isocor.file_io import find_method
    from isocor.workflows.file_correction import run_method
    selected_method=method or find_method(measurements,options.get("database"), include_legacy=True)
    if not selected_method:
        raise ValueError("Provide Method.dat or place it beside the measurements.")
    return run_method(measurements,selected_method,output,bounds=bounds,assess=assess,**options)


def measurements_template(method, output=None, **options):
    """List theoretically measurable tracer channels for a method.

    Supply the same tracer and resolution settings as for correct_file().
    Set selected=True to include Q1 selection. The returned list contains
    measurement records with empty sample and area fields. If output is
    provided, write these records as a tab-separated file.
    """
    from isocor.workflows.file_correction import run_method
    return run_method(None,method,output,**options)

from isocor.workflows.file_correction import correct_datasets
from isocor.workflows.datasets import correct_records, correct_record_datasets

from isocor.reports.quality_control import write_qc_report
from isocor.workflows.ms_method_design import design_method
from isocor.file_io import export_design

from isocor.examples import save_examples
