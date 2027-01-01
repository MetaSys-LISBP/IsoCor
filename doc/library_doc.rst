.. _Library documentation:

Python library
**************

IsoCor can be imported in Python scripts, for example to correct
data within an automated metabolomics workflow.

The following notebook illustrates the use of IsoCor through analytical
examples, comparisons with other correction tools and the correction of
experimental MS and MS/MS data. It reproduces the analyses in the
accompanying publication.
Its code, figures and results can be consulted directly here. To execute
the notebook, use the complete supplementary information archive
accompanying the publication, which contains the associated data and scripts.

.. toctree::
   :maxdepth: 1

   IsoCor showcase <showcase_isocor>

Working with files
==================

The same method file and settings can be used across interfaces.

.. code-block:: python

    import isocor

    path = "examples/MS/Multiple_13C_15N_high_resolution/Measurements.tsv"
    tracers = {
        "13C": {"natural": True, "purity": [0.01, 0.99]},
        "15N": {"natural": True, "purity": [0.005, 0.995]},
    }
    product = {"model": "constant", "resolution": 100000}
    results = isocor.correct_file(path, tracers=tracers, product=product,
                                  bounds=True)
    for row in results["X"]["S1"]["quantities"]:
        if row["quantity"] == "precursor/enrichment/13C":
            print(row["fraction"])

With the example data this prints approximately 0.6667.
Pass output="corrected.json" or output="corrected.tsv" to save the
results together with the method and database copies. Without output,
the results are returned in memory.

Use the same settings to generate theoretical channels.

.. code-block:: python

    rows = isocor.measurements_template(
        "examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Method.dat",
        tracers=tracers, selected=True
    )

For design assessment, call correct_file with assess=True
and a file describing the channels (sample names must be filled,
areas can be blank).
The result describes the calibrated matrix rank for each sample.
For selecting reference tables independently, the file API accepts
database_files (mapping of reference filenames to paths) and database
(directory), as described in the API reference.

Joint correction of several acquisitions
========================================

Pass a sequence of measurement paths, or dictionaries with the
measurement path and the acquisition-specific method, analyser
settings and reference files.

.. code-block:: python

    import isocor

    base = "examples/Joint_MS_MSMS/"
    report = isocor.correct_datasets(
        [base + "MS.tsv", base + "MSMS.tsv"],
        tracers=["13C", "15N"],
        bounds=True,
        output="joint_results"
    )
    for row in report["comparison"]:
        print(row["dataset"], row["identified"], row["total"])

This prints D1 2 6, D2 0 6 and Combined 6 6. With this idealized
example, tracer natural abundance is disabled and the tracers are pure.
Omit output to keep results in memory. Pass combine=False to correct
the files separately. The default fit="least_squares" allows
approximate agreement when independently scaled spectra are
inconsistent. Use fit="exact" to require agreement in the multi-group
fit. See :ref:`joint_scales`.

For distinct ion forms or acquisition settings, a job can be specified
as a dictionary with measurements, method, product, precursor, ppm,
database and/or database_files, with the same meanings as in
correct_file. The method is otherwise located beside its measurements.
For example, ``{"measurements": path, "method": method,
"product": {"model": "constant", "resolution": 100000}}`` assigns
the specified resolution to this job only, if not overridden by its files.
The isotope reference table and tracer settings must be consistent.
Read :ref:`joint_consistency` for the common atom map requirements.
The returned dictionary contains results (a list of sample/metabolite
corrections) and comparison (a list of individual and joint summaries).
The saved files are described in :doc:`outputs`.

Working with tables in memory
=============================

If the areas have already been loaded or calculated in Python, there is
no need to write a measurements file before correction. Provide records
with the same column names as in the measurements and method files.

For instance, consider a one-carbon compound measured at nominal resolution
in an experiment with a pure carbon tracer. The integrated areas are 60
for M+0 and 40 for M+1. Without correction for the natural abundance of
the tracer element, the corrected labeled fraction is 0.4.

.. code-block:: python

    import isocor

    method = [{"name": "X", "formula": "C", "charge": 1}]
    measurements = [
        {"sample": "S1", "metabolite": "X", "isotopologue": 0, "area": 60},
        {"sample": "S1", "metabolite": "X", "isotopologue": 1, "area": 40},
    ]
    tracers = {"13C": {"natural": False}}
    result = isocor.correct_records(measurements, method, tracers=tracers)
    quantities = result["X"]["S1"]["quantities"]
    print(next(r["fraction"] for r in quantities
               if r["quantity"] == "precursor/13C=1"))

The same function supports all the acquisition types described in the
tutorials. Supply the fragment formula, retained atoms and acquisition
settings in the method records. The result has the same structure as
the file-based result. To generate the theoretical measurements instead,
pass None as the measurements argument. For a pandas DataFrame, use
its to_dict("records") method.

The standard isotope data are used by default. To supply an isotope
database in memory, use isotopes (a mapping of each element to its mass
and abundance vectors). Use ``decimal.Decimal`` masses to preserve their
original decimal precision (for example, when importing a custom isotope
database). For a named derivative, pass derivatives (a
mapping of derivative names to formulas). Neither the measurements nor
the reference files are read implicitly.

Several acquisitions held in memory can also be corrected jointly using
isocor.correct_record_datasets. For example, the following performs the
joint correction of the two supplied example acquisitions after loading
the input tables:

.. code-block:: python

    from isocor.file_io import read

    folder = "examples/Joint_MS_MSMS/"
    method = read(folder + "Method.dat")
    report = isocor.correct_record_datasets(
        [{"method": method, "measurements": read(folder + filename)}
         for filename in ("MS.tsv", "MSMS.tsv")],
        tracers=["13C", "15N"],
    )

Each acquisition can have its own method records and analyser settings,
as for file-based joint correction. Ensure that the ion descriptions and
tracer atom assignments refer to the same molecular backbone. See
:ref:`joint_consistency`.

Using arrays directly
=====================

For single-tracer MS, the metabolite corrector factory constructs
the appropriate corrector from its formula and settings:

.. code-block:: python

    from isocor import MetaboliteCorrectorFactory

    corrector = MetaboliteCorrectorFactory("C4H3O4", "13C")
    intensities, fractions, residuals, enrichment = corrector.correct(
        [376000, 235000, 127000, 143000, 40000]
    )

The factory also accepts resolution, mz_of_resolution,
resolution_formula_code, charge, derivative_formula, data_isotopes,
tracer_purity and correct_NA_tracer as documented in the
:doc:`reference`.

For a general MS or MS/MS acquisition, including single-tracer MS/MS,
supply a mapping of isotope settings to the same factory using tracers
(plural). The factory returns a GeneralizedMetaboliteCorrector.
For a single-tracer intact MS vector, use tracer (singular) as above.
The explicit choice of argument distinguishes the two measurement
representations.

.. code-block:: python

    from isocor import MetaboliteCorrectorFactory

    corrector = MetaboliteCorrectorFactory(
        formula="C2N",
        tracers={
            "13C": {"natural": False},
            "15N": {"natural": False},
        },
        fragments={"F": {"formula": "C2", "atoms": ["C1", "C2"]}},
    )
    rows = [
        {"fragment": "F", "precursor": "M+0", "product": "M+0", "area": 1},
        {"fragment": "F", "precursor": "M+1", "product": "M+0", "area": 2},
        {"fragment": "F", "precursor": "M+1", "product": "M+1", "area": 8},
        {"fragment": "F", "precursor": "M+2", "product": "M+1", "area": 10},
        {"fragment": "F", "precursor": "M+2", "product": "M+2", "area": 7},
        {"fragment": "F", "precursor": "M+3", "product": "M+2", "area": 8},
    ]
    matrix = corrector.matrix(rows)
    report = corrector.correct(rows, bounds=True)

The rows correspond to the ideal labeling example in
:ref:`tutorial_selected`. The correction matrix has six rows
and six columns. The state order is exposed by corrector.states and
corrector.blocks, and corrector.counts(state, fragment) returns its isotope
counts. The report contains the corrected quantities and
diagnostics. Reuse the corrector for other samples with the same ion definitions.
The chemical property of a generalized corrector contains its validated
LabelledChemical description. The specialized correctors expose this
chemical representation directly.

Channel labels and custom acquisition responses
================================================

When using GeneralizedMetaboliteCorrector directly,
each measurement records fragment (MS for an intact ion),
precursor, product, area, optional group and response. The
precursor and product channel labels support:

.. list-table::
   :header-rows: 1

   * - Label
     - Meaning
   * - all
     - Complete transmission.
   * - M+1
     - Nominal mass increment.
   * - 120.49:120.51
     - m/z interval, lower bound included, upper excluded.
   * - @90.054955
     - Exact-mass target with resolution-dependent binary response.
   * - ~gate
     - Measured piecewise-linear transmission curve named gate.

Supply charge and ion formula (or calibrated mz), resolution,
model and reference for exact targets as required. For a measured
transmission curve, use for instance a precursor specification
of {"mz": 120, "charge": 2, "profiles": {"gate": [[120, 0],
[120.498, 1], [120.502, 0.75], [121, 0]]}}. Values are absolute
m/z and transmission (0 to 1). The response is zero outside the
specified range.

Measured transmission profiles are specified directly in the Python
corrector. For example, the following model evaluates the fraction of a
one-carbon ion transmitted by a measured precursor selection curve:

.. code-block:: python

    from isocor import GeneralizedMetaboliteCorrector

    corrector = GeneralizedMetaboliteCorrector(
        "C", {"13C": {"natural": False}},
        precursor={"mz": 12, "charge": 1,
                   "profiles": {"gate": [[12, 1], [13, 0.75], [14, 0]]}},
        fragments={"F": {"formula": "C", "charge": 1}},
    )
    channels = [
        {"fragment": "F", "precursor": "~gate", "product": "M+0", "area": 70},
        {"fragment": "F", "precursor": "~gate", "product": "M+1", "area": 30},
    ]
    matrix = corrector.matrix(channels)
    result = corrector.correct(channels, bounds=True)

The transmission curve is accounted for when constructing the matrix.
For ordinary file-based corrections, use Method.dat and the measurements
file, with :func:`isocor.correct_file`. The test suite also contains
in-memory channel examples with different transmission profiles and
independently normalized spectra.

.. toctree::
   :maxdepth: 1

   reference

Quality control report
======================

Saving a method-based correction using ``output`` automatically
writes a companion HTML quality control report. A correction
of multiple datasets writes Quality_control.html in its
results directory.

For an in-memory correction, explicitly generate a report:

.. code-block:: python

    isocor.write_qc_report(
        "quality_control.html", results,
        settings={"tracers": tracers, "product": product},
        residual_threshold=0.01,
    )

The threshold (a fraction, 0.01 for 1%) may also be adjusted in
the HTML itself. This function accepts the dictionary returned
by ``correct_file`` or ``correct_datasets``, or a single
``GeneralizedMetaboliteCorrector.correct`` result. An explicitly generated report
from a returned joint result contains the final fits. Use the
automatically saved joint report for the detailed individual
comparison fits as well. See :ref:`quality_control_report`.


Example files
=============

The installed package includes the same example collection as the
documentation. To obtain a writable local copy:

.. code-block:: python

    from isocor.examples import save_examples

    folder = save_examples(".")
    measurements = folder / "MS" / "Single_13C_low_resolution" / "Measurements.tsv"

The function creates a new IsoCor_examples folder, or a numbered
variant if one already exists. It returns the path of the new folder
and does not overwrite existing files.

The established low- and high-resolution corrector classes remain available.



For high-resolution MS, the correction matrix is calculated without a
probability cutoff by default, including for large molecules. The
conventional single-tracer mass windows and resolution models are
unchanged. The intermediate isotope block size is bounded by
``max_peaks`` (200000 by default). Advanced users can increase this
limit through the high-resolution corrector or factory if sufficient
memory is available. The limit is computational, not a threshold on
isotope abundance. An error is raised if it is exceeded.

The high-resolution corrector's ``get_isotopic_cluster()`` method remains
available for users who need the full isotopic cluster. This explicitly
constructs the cluster and can require substantially more time and
memory than calculating the correction matrix. The legacy
``threshold_p`` attribute is ``None`` by default. It should normally
remain so. Explicitly assigning a numerical cutoff to this attribute
requests the original truncated-cluster calculation and can discard
real isotope contributions.
