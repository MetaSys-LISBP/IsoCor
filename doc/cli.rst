Command-line interface
**********************

The command-line interface can be used to process many measurements
in scripts or incorporate IsoCor into a data processing pipeline.

Method-based corrections
========================

Use ``isocorcli`` for all corrections, including MS and MS/MS with one or several tracers. IsoCor uses the method description and correction options to select the workflow. The established single-tracer MS commands and their output format remain supported.

From the repository directory, correct the high-resolution
multiple-tracer MS example::

    isocorcli examples/MS/Multiple_13C_15N_high_resolution/Measurements.tsv -t 13C -t 15N -p 13C=0.01,0.99 -p 15N=0.005,0.995 -n --resolution 100000 -o corrected.tsv

Method.dat is located beside the measurements by default. Supply
``--method`` to select another file. The same command with
an output ending in .json saves the complete diagnostics.

For selected precursor measurements, use the same options and
provide precursor analyser settings independently when needed::

    isocorcli examples/MSMS_selected_precursors/Multiple_13C_15N_high_Q1_low_product/Measurements.tsv -t 13C -t 15N -p 13C=0.01,0.99 -p 15N=0.005,0.995 -n --precursor-resolution 100000 --bounds -o corrected.json

Here the product resolution is nominal. For an Orbitrap product
at resolving power 60 000 at m/z 200, use
``--resolution 60000 --model orbitrap --reference 200``.

Generate a template for an acquisition::

    isocorcli examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Method.dat --template --selected -t 13C -t 15N -o template.tsv

Omit --selected for intact MS and complete precursor transmission.
Use --assess and a JSON destination to report calibrated design rank
before fitting areas. Enter a sample name in each template row
(areas can be blank), then place template.tsv beside Method.dat or
supply --method when assessing it. This diagnostic assumes a common
calibrated signal scale. For a method correction the isotope and
optional derivative tables can be placed beside the method. The
packaged tables are otherwise used. Select alternative isotope and derivative files with ``-I`` and ``-D``.

Joint correction of multiple datasets
=====================================

From the repository directory, run the :ref:`joint example <tutorial_joint>`:: 

    isocorcli examples/Joint_MS_MSMS/MS.tsv --add examples/Joint_MS_MSMS/MSMS.tsv -t 13C -t 15N --bounds -o joint_results

Repeat
``--add`` for further files. The output must be a new directory in an
existing folder. Each file has independent signal scales. By default
the matching sample and metabolite names are corrected jointly.
Use ``--separate`` for independent corrections, or ``--exact`` to
require compatible within-group spectra in the joint fit.
With ``--assess``, supply a new JSON filename instead of a directory:
IsoCor fits the input areas and saves the comparison only (this is
different from single-file design assessment with blank areas).

The shared tracer options apply to all files. The command-line
resolution and referencing options are defaults for all files.
Specify dataset-specific settings in the individual methods
or measurement tables. Supply ``--method`` for the first file
if needed. Each added file must have its own adjacent Method.dat
(which can be a copy of the same method). Use the GUI or Python
for arbitrary per-file method locations and analyser defaults.
Read :ref:`joint_consistency` before combining different ion forms.

Options
-------

.. list-table::
   :header-rows: 1

   * - Option
     - Contents
   * - inputdata
     - Measurements TSV (correction) or Method.dat (template).
   * - -o, --output
     - Destination for results or a template. If omitted, method-based correction prints JSON and template generation prints TSV to standard output.
   * - --method
     - Explicit method file path.
   * - -t, --tracer
     - Repeat for each tracer isotope, defaults to 13C.
   * - -p, --purity
     - Repeat for each tracer, format isotope=comma-separated fractions. For one tracer, the isotope prefix may be omitted.
   * - -n, --correct_NA_tracer
     - Correct natural abundance of all selected tracer elements.
   * - --natural TRACER
     - Correct natural abundance of only the specified tracer element(s). Repeat for each relevant tracer.
   * - --resolution, --model, --reference
     - Product or intact ion resolving power, model and reference m/z.
   * - --precursor-resolution, --precursor-model, --precursor-reference
     - Independent precursor analyser settings.
   * - --ppm
     - m/z matching tolerance, default 5 ppm.
   * - --template, --selected
     - Generate a blank template, optionally with precursor selection.
   * - --bounds
     - Compute feasible fraction intervals.
   * - --assess
     - Save matrix diagnostics rather than corrected fractions (JSON).

Run ``isocorcli --help`` for the full list of options, including
``--add``, ``--separate`` and ``--exact``. For example, use
``--natural 13C`` to correct the natural abundance of carbon but not
nitrogen in a double-labeling experiment.

MS with a metabolite database
=============================

For single-tracer MS with Metabolites.dat::

    isocorcli examples/MS/Single_13C_fumarate_low_resolution/Measurements.tsv -M examples/MS/Single_13C_fumarate_low_resolution/Metabolites.dat -D examples/MS/Single_13C_fumarate_low_resolution/Derivatives.dat -I examples/MS/Single_13C_fumarate_low_resolution/Isotopes.dat -t 13C

The results of this single-tracer MS workflow are written to standard output. Redirect to a TSV file
to save them. Default databases are located in the home isocordb
directory. The command accepts tracer purity with -p, correction
of the natural abundance of the tracer element with -n, and
the resolution, reference m/z and model with -r, -m and -f.

.. argparse::
   :module: isocor.ui.isocorcli
   :func: parseArgs
   :prog: isocorcli
   :nodescription:

Quality control report
======================

Method-based corrections that save results generate an HTML
quality control report automatically. For example, with
``-o corrected.tsv``, open corrected_QC.html. A joint correction
saves Quality_control.html in the results directory.

The classic single-tracer MS command writes results to standard output as
before. Use ``--method`` for method-based correction. If ``-M`` specifies
a method containing acquisition-specific columns (e.g. fragments), or
the measurements use the extended format, IsoCor selects the method-based
workflow instead. Add ``--report`` to request an HTML report independently
from the TSV output::

    isocorcli measurements.tsv -M Metabolites.dat -t 13C --report qc.html > corrected.tsv

See :ref:`quality_control_report` for interpretation.


Access the examples
===================

The examples are included in an installation of IsoCor. Save a copy in
the current directory (or specify an existing destination directory)::

    isocor-examples .

The printed path is the new examples folder. The command can be used
offline and does not replace an earlier copy. See :doc:`examples` to
choose an acquisition and locate its settings.
