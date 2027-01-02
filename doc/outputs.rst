.. _Output data:

Results
*******

Method-based corrections
========================

IsoCor writes the results as a tab-separated text file
(``<measurements>_res.tsv`` in the GUI). Use a spreadsheet or
read the table in a script. The Python and command-line interfaces
can also save a JSON file with all the per-sample diagnostics.

Each row describes a quantity, rather than a single measured peak.
The table contains the following columns (some are present only when
applicable).

.. list-table::
   :header-rows: 1
   :widths: 31 69

   * - Column
     - Contents
   * - sample, metabolite, derivative
     - Identification of the sample and ion.
   * - quantity
     - Type of distribution or summary and the isotope count(s).
   * - fraction
     - Corrected tracer isotopologue fraction or mean enrichment (0 to 1),
       empty when the quantity cannot
       be uniquely determined.
   * - status
     - identified, ambiguous, constraint-limited, or if precursor present.
   * - intensity
     - Corrected intensity if the quantity is identifiable in a single
       calibrated group and its absolute signal scale is recoverable.
   * - lower, upper
     - Optional feasible limits for an unresolved quantity (request bounds
       through CLI or Python).
   * - isotopic_inchi, precursor_isotopic_inchi
     - Isotope-count identifiers for the product (or intact ion) and
       the precursor of a transition.

For example, the following quantities refer to a C2N ion giving a
C2 fragment F in a simultaneous ¹³C and ¹⁵N experiment.

.. list-table::
   :header-rows: 1

   * - Quantity
     - Meaning
   * - precursor/13C=1,15N=0
     - Joint precursor isotopologue fraction for one tracer-derived
       carbon atom and no tracer-derived nitrogen atom.
   * - precursor/M+1
     - Sum of corrected precursor isotopologue fractions corresponding
       to a nominal tracer-derived mass increment of 1. This is not
       the measured M+1 mass fraction.
   * - precursor/13C=1 marginal
     - The ¹³C isotopologue fraction for one tracer-derived carbon,
       irrespective of ¹⁵N labeling (a marginal fraction).
   * - fragment/F/enrichment/13C
     - Mean fraction of fragment carbon atoms originating from the ¹³C tracer.
   * - transition/F/13C=1,15N=0 -> 13C=1,15N=0
     - Joint fraction of the population having these precursor and
       product counts.
   * - conditional/F/(1, 0) given (1, 0)
     - Fraction of products with these counts among precursors with
       the specified counts, conditional on their presence.

Tuple ordering follows the selected tracer order (tracer_order in
JSON). Each distribution should be interpreted separately. Do not
sum joint, marginal, nominal and conditional quantities into a
single distribution. An intensity is expressed in the input scale
(including arbitrary units for normalized data).

See :doc:`identifiability` for the status values. In particular,
an empty fraction is not zero. A measured mass fraction may contain
contributions from several isotopic species. A tracer isotopologue
whose fraction cannot be uniquely determined is not assigned an
arbitrary value. The Method editor shows the compatible
fraction ranges directly after a test. The GUI indicates
which precursor/fragment **joint distributions** are complete,
partial or unresolved, independently of whether additional
aggregate quantities can be obtained.

JSON results and log
--------------------

For method-based results, JSON is indexed by metabolite (including
derivative when applicable), then sample. Each correction contains
``quantities``, tracer_order, the fitting procedure, number of groups,
and two rank diagnostics (``matrix`` and ``composition``).
The channels include their assigned physical channel, input area,
predicted area and residual (observed minus predicted).
Use the residuals and rank diagnostics to assess the fit.

The ``.log`` file contains the actual correction settings, the IsoCor version
and the Python, NumPy, SciPy and pandas versions used for the calculation,
theoretical target masses and isotope-count identifiers. IsoCor
also saves a copy of Method.dat and the relevant isotope and
derivative databases, prefixed with the measurement filename.
Keep these copies with the results for reproducibility. For
Measurements.tsv, the GUI saves Measurements_res.tsv,
Measurements.log, Measurements_Method.dat and
Measurements_Isotopes.dat (and Measurements_Derivatives.dat
if a named derivative table was used). For the established MS
format, the copy of the active metabolite definitions likewise uses
the Method.dat suffix.

.. _isotopic_inchi:

Isotopically resolved InChIs
============================

IsoCor can append an isotope-count layer to the InChI of the
metabolite or fragment, following the extended representation proposed
by the InChI isotopologue extension project
(https://github.com/MSI-Metabolomics-Standards-Initiative/inchi-isotopologue-extension).
For example ``/a(C1+1),(C1+0),(N1+1)`` describes the count of
¹³C, ¹²C and ¹⁵N in a C2N ion. The isotope designation is relative
to the rounded abundance-weighted atomic mass of the element.
If no base InChI was provided, only the isotope-count layer is
generated. The layer describes tracer isotopologues,
without natural isotope and impurity contributions.

For joint transition fractions, the product and precursor
identifiers are separate. A nominal sum or marginal fraction
may correspond to several isotope compositions. The associated
identifiers are separated by a vertical bar (|). The isotope
composition is not a unique positional structure. The extended
layer does not specify the positions of the heavy atoms. An identifier
can also be associated with an ambiguous candidate whose fraction is
not determined. Use status and fraction to decide which quantities
are quantified.

Single-tracer MS results in the established format
==================================================

For a simple method with a complete single-tracer cluster in
the established measurements format, IsoCor writes one row per
tracer isotopologue (indexed by tracer atom count), instead of the
quantity-based table above.
The columns sample, metabolite, derivative, isotopologue and
isotopic_inchi identify the ion and isotope count. The other
columns are:

* **area**, the measured peak area,
* **corrected_area**, the corrected intensity,
* **isotopologue_fraction**, the relative abundance of the tracer
  isotopologue,
* **residuum**, the normalized residual of the correction,
* **mean_enrichment**, the mean fraction of atoms of the tracer
  element originating from the tracer.

The log records the correction parameters and databases used.
A measured or calculated zero is distinct from an empty unresolved
fraction in the quantity-based results.
The Verbose logs option includes additional calculation details.

Multiple datasets
=================

Each GUI multi-file run creates a new folder (IsoCor_results,
IsoCor_results_2, etc.) in the output directory. In Python and
the CLI, specify a new results directory. It contains:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - File
     - Contents
   * - Comparison.tsv
     - Number of identified joint precursor isotopologue fractions (identified out
       of total), which precursor mean tracer enrichments can be
       determined, fit type and maximum absolute residual relative
       to its spectrum total, for individual fits and joint fits.
   * - Results.tsv
     - Quantity-level fractions, statuses, bounds when requested
       and isotope-count identifiers. With joint correction, the
       combined quantities are saved for matching samples and metabolites. Unmatched entries are retained individually. With independent
       correction, individual quantities are saved for every file.
   * - Channels.tsv
     - Areas, predictions and residuals using the reported fit, with
       dataset and acquisition identifiers.
   * - Results.json
     - All reported quantities, matrix diagnostics, channel residuals,
       ion identifiers and the comparison in machine-readable form.
   * - Quality_control.html
     - Standalone report comparing reconstruction quality and identifiability
       for the reported and individual fits.
   * - Settings.json
     - Input paths, acquisition options, tracer settings and fit mode.
   * - D1/, D2/, ...
     - Copies of each measurements file and the method and reference
       databases used in its correction.

In Results.tsv, the dataset column is Combined for a joint fit and
D1, D2, etc. for individual fits. Fragment and transition names in
a combined result are qualified by the acquisition, e.g.
``fragment/D2/F/13C=1,15N=0``. Precursor fractions refer to the same
labeling distribution. If ion forms have distinct InChIs, additional
isotopic_inchi_Dn fields may identify the corresponding precursor
species. Absolute intensities across independent scales cannot be
interpreted as a shared absolute abundance.

See :ref:`tutorial_joint` for an example. Check measurements displays
the comparison without writing any files.

.. _quality_control_report:

Quality control report
======================

IsoCor generates a standalone HTML report with the correction results.
Open Measurements_QC.html in a web browser (or Quality_control.html
in the results folder for a correction of multiple datasets).
The report works offline and does not require the installation of
another software package. It does not modify the results.

Open the interactive :download:`example report <_static/Quality_control_example.html>`
for simulated MS measurements with two tracers, or the
:download:`partial correction example report <_static/Quality_control_partial.html>`
for exact, partial and failed corrections in one batch. The reports
are HTML files that can be downloaded and opened in a web browser.

The overview indicates the number of samples and metabolites,
the number of corrected or skipped entries requiring attention,
the number of fully identified precursor distributions and the
number of explicitly blank measurement rows. Use the filters
to select a sample, metabolite or status. Select a metabolite in
the table to access its detailed results. In a joint correction,
select *Include individual fits* to compare each acquisition
with the combined result. Individual fits are then shown in
addition to the final corrected quantities, not counted twice
in the overview.

**Fit quality and identifiability are two distinct properties.**
IsoCor compares the measured areas with the areas reconstructed
by the correction model, i.e. the signals predicted from the fitted
isotopic composition after accounting for the isotopic contributions
specified by the model. This comparison helps to detect measurements
that cannot be explained by that model. A small residual does not
mean that all the fractions can be calculated uniquely, or that
the model correctly describes the experiment.

For a measurement channel :math:`i` in a response group :math:`g`,
with measured area :math:`y_i` and reconstructed area
:math:`\hat y_i`, the report uses the relative residual

.. math::

   r_i = \frac{y_i - \hat y_i}{\sum_{j\in g} y_j}.

A response group contains measurements whose areas share a common
scale. This normalization allows residuals to be compared between
independently scaled MS or MS/MS spectra. The report displays the
largest absolute relative residual :math:`\max_i |r_i|` for each
fit, and the maximum and root mean square within each group. Thus,
a residual of 2% indicates a difference equivalent to 2% of the
total measured area of that group, not 2% of that particular peak.

By default, an entry is flagged for review if this maximum is
greater than 1%, if explicitly missing areas are present, if
the matrices carry a numerical sensitivity warning, a spectrum was excluded, or if no
valid reconstruction is available. You can change the threshold
in the report without repeating the correction. **This threshold
is an exploratory aid, not a statistical significance test or
a universal analytical acceptance criterion.** A reduced matrix
rank alone does not trigger a fit warning.

.. image:: _static/qc_report_detail.png
   :alt: Detail of a partially resolved Glycine distribution with two explicitly blank peaks.
   :width: 100%

The detailed view includes the corrected precursor fractions and
their feasible ranges when requested, mean enrichments, other
available nominal, marginal, fragment and transition quantities,
and the measured and reconstructed areas for each channel.
Feasible ranges describe alternative compositions compatible with
the fitted measurements, not experimental confidence intervals.
For a joint correction, the individual comparison fits may not
include bounds even when bounds have been requested for the final fit.
Explicit blank rows are shown separately. A measured zero is
included in the fit, whereas a blank is excluded. IsoCor cannot
infer peaks that were entirely omitted from the input file.

Review flags in the context of your analytical method. In particular,
check peak integration, interference, formula, charge, resolution,
tracer purity and atom mapping. Before combining datasets, check
that the ions describe the same labeling distribution,
with consistent atom numbering (see :ref:`joint_consistency`).
Even when all residuals are small and all quantities are identified,
these assumptions must be validated independently.

A correction stopped during input validation will not produce a
report. In the established MS workflow, individual failed
corrections are included as uncorrected entries when the run
continues. The single-tracer MS output table retains its established format.
The HTML report identifies any fractions that cannot be uniquely supported by
the measurements rather than presenting an arbitrary estimate as
identified. Keep the numerical results, input files, associated
method/database copies and report together.

Interpretation of correction status
===================================

The correction status and the isotopic information are separate. A
good fit does not imply that individual fractions can be distinguished.
Similarly, a distribution can be identifiable under the mathematical
model even when its reconstruction differs from the measured data.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Status
     - Meaning
   * - Exact
     - All supplied measured spectra were accounted for, with negligible
       reconstruction differences.
   * - Approximate
     - All spectra were used or checked, but the measured and
       reconstructed signals do not agree exactly. This is common with
       experimental data.
   * - Partial correction
     - Some spectra could not be accounted for together with the other
       spectra and were not used to determine the shared composition.
       An independently determined within-spectrum fraction is explicitly
       distinguished from a joint precursor fraction.
   * - Not corrected
     - No valid correction was obtained for this sample and metabolite.
       Fractions remain empty. Read the log and correct the problem.

The generalized TSV files include ``fit_status``, ``fit_error`` and
``excluded_spectra``. JSON results also describe the status of each
response group. In the report, **Partial correction** remains a review
flag even if the excluded spectra were reconstructed separately with
small residuals. Changing the residual threshold does not hide this flag.

The established single-tracer MS result columns are preserved. For an invalid
sample, the raw rows are retained with empty corrected values instead of
assigning areas to the wrong mass increments. Read the log or HTML report
for the reason.

When bounds are requested, ``lower_status`` and ``upper_status``
describe whether a limit was calculated normally, using relaxed numerical
constraints, or replaced by a conservative limit. A conservative bound
does not establish identifiability. A small nonzero singular value of the
response matrix can also cause strong sensitivity to measurement errors,
even if the quantity is identifiable in the mathematical model.
