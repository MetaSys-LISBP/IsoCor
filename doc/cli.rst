Command-line interface
**********************

The command-line interface can be used to process many measurements
in scripts or incorporate IsoCor into a data processing pipeline.

Method-based corrections
========================

IsoCor installs two correction commands. Use ``isocor3`` for the general
method-based interface described below, and ``isocorcli`` for established
single-tracer MS commands. The separate entry points preserve existing
scripts and options. Both commands ship with the same installation.

From the repository directory, correct the high-resolution
multiple-tracer MS example::

    isocor3 examples/MS/Multiple_13C_15N_high_resolution/Measurements.tsv -t 13C -t 15N -p 13C=0.01,0.99 -p 15N=0.005,0.995 -n 13C -n 15N --resolution 100000 -o corrected.tsv

Method.dat is located beside the measurements by default. Supply
``--method`` to select another file. The same command with
an output ending in .json saves the complete diagnostics.

For selected precursor measurements, use the same options and
provide precursor analyser settings independently when needed::

    isocor3 examples/MSMS_selected_precursors/Multiple_13C_15N_high_Q1_low_product/Measurements.tsv -t 13C -t 15N -p 13C=0.01,0.99 -p 15N=0.005,0.995 -n 13C -n 15N --precursor-resolution 100000 --bounds -o corrected.json

Here the product resolution is nominal. For an Orbitrap product
at resolving power 60 000 at m/z 200, use
``--resolution 60000 --model orbitrap --reference 200``.

Generate a template for an acquisition::

    isocor3 examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Method.dat --template --selected -t 13C -t 15N -o template.tsv

Omit --selected for intact MS and complete precursor transmission.
Use --assess and a JSON destination to report calibrated design rank
before fitting areas. Enter a sample name in each template row
(areas can be blank), then place template.tsv beside Method.dat or
supply --method when assessing it. This diagnostic assumes a common
calibrated signal scale. For a method correction the isotope and
optional derivative tables can be placed beside the method; the
packaged tables are otherwise used. The GUI correction-settings
JSON is not the same as the direct corrector JSON configuration.

Joint correction of multiple datasets
=====================================

From the repository directory, run the :ref:`joint example <tutorial_joint>`:: 

    isocorcli examples/Joint_MS_MSMS/MS.tsv --add examples/Joint_MS_MSMS/MSMS.tsv -t 13C -t 15N --bounds -o joint_results

The same multi-file command is accepted by ``isocor3``. Repeat
``--add`` for further files. The output must be a new directory in an
existing folder. Each file has independent signal scales. By default
the matching sample and metabolite names are corrected jointly.
Use ``--separate`` for independent corrections, or ``--exact`` to
require compatible within-group spectra in the joint fit.
With ``--assess``, supply a new JSON filename instead of a directory:
IsoCor fits the input areas and saves the comparison only (this is
different from single-file design assessment with blank areas).

The shared tracer options apply to all files. The command-line
resolution and referencing options are defaults for all files;
specify dataset-specific settings in the individual methods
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
   * - config
     - Measurements TSV (correction), Method.dat (template) or
       JSON configuration (with measurements as a second positional argument).
   * - -o, --output
     - Required destination.
   * - --method
     - Explicit method file path.
   * - -t, --tracer
     - Repeat for each tracer isotope, defaults to 13C.
   * - -p, --purity
     - Repeat for each tracer, format isotope=comma-separated fractions.
   * - -n, --natural
     - Repeat with each tracer isotope for which natural abundance is corrected.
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

Run ``isocor3 --help`` for the method-based argument list, including
``--add``, ``--separate`` and ``--exact``. The established
``isocorcli`` options remain supported. It dispatches the method-based
multi-file command when ``--add`` is used.

MS with a metabolite database
=============================

For single-tracer MS with Metabolites.dat::

    isocorcli examples/MS/Single_13C_fumarate_low_resolution/Measurements.tsv -M examples/MS/Single_13C_fumarate_low_resolution/Metabolites.dat -D examples/MS/Single_13C_fumarate_low_resolution/Derivatives.dat -I examples/MS/Single_13C_fumarate_low_resolution/Isotopes.dat -t 13C

The results are written to standard output. Redirect to a TSV file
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

The single-tracer MS command writes results to standard output as
before. Add ``--report`` to request an HTML report independently
from the TSV output::

    isocorcli measurements.tsv -M Method.dat -t 13C --report qc.html > corrected.tsv

See :ref:`quality_control_report` for interpretation.


Access the examples
===================

The examples are included in an installation of IsoCor. Save a copy in
the current directory (or specify an existing destination directory)::

    isocor-examples .

The printed path is the new examples folder. The command can be used
offline and does not replace an earlier copy. See :doc:`examples` to
choose an acquisition and locate its settings.
