.. _own_data:

Correct your own dataset
************************

After your first correction (:ref:`first_correction`), you are ready to
process a dataset of your own. This page illustrates the preparation of
the input files, from the signals provided by an analytical service to
the corrected isotopologue fractions. The same general workflow is
used for MS, MS/MS and experiments with several tracers.

1. Obtain the information about your experiment
================================================

Suppose you supplied a ¹³C-labeled substrate (99% ¹³C) to cells and an
analytical service measured alanine at nominal mass resolution by MS
in positive-ion mode. Three samples were submitted: one sample without tracer incorporation and two labeled samples. You receive a table of integrated
peak areas and the following information:

* Metabolite: alanine (abbreviated Ala in the measurements).
* Measured ion: protonated alanine, [M+H]⁺ (C3H8NO2, charge +1).
* Acquisition: MS (intact ion), nominal mass resolution.
* Integrated peaks: M+0, M+1, M+2 and M+3.
* Labels: ¹³C, with 99% isotope purity at the intended labeled
  positions, and correction for natural abundance of the tracer element.

The example uses simulated areas to illustrate this procedure. The
files are in ``MS/Single_13C_alanine_own_data`` in the
:ref:`example collection <example_files>`.

.. important:: In your own experiment, obtain the **formula of the
   measured ion**, not just the formula of the neutral metabolite.
   Ask whether the ion is derivatized, whether the mass peaks are
   nominal or resolved, and whether an MS/MS precursor was selected.
   Do not guess missing formulas, fragmentation pathways or resolution
   settings from the peak areas. See :doc:`definitions` for these terms.

2. Prepare the measurements file
=================================

Analytical services use different export formats. For example, each
sample may occupy one row, with the peaks in separate columns:

.. literalinclude:: ../examples/MS/Single_13C_alanine_own_data/Analytical_platform.tsv
   :language: text

This table cannot be loaded directly. IsoCor expects one row per
measured peak of each metabolite in each sample. Use a spreadsheet
or a script to reshape the table. Create four columns named exactly
``sample``, ``metabolite``, ``isotopologue`` and ``area``. In this
example, enter the integer mass increment (0, 1, 2 or 3) in the
isotopologue column and the corresponding integrated area in the
area column. Repeat the sample and metabolite name for all peaks.

The resulting file begins as follows:

.. literalinclude:: ../examples/MS/Single_13C_alanine_own_data/Measurements.tsv
   :lines: 1-9
   :language: text

Save the sheet as a tab-separated text file (TSV), with a single
header row and no thousands separator. Use a decimal point. If your
spreadsheet saves tab-delimited text with a .txt extension, you can
rename that text file to Measurements.tsv (do not simply rename an
.xlsx workbook). Save in UTF-8 if offered. You may then verify the
content in a text editor. Do not select the original wide table
(Analytical_platform.tsv) in IsoCor.

IsoCor accepts the measured mass fractions as integrated peak areas.
It is not necessary to normalize them to sum to one before
correction. Keep the integrated signals in their original units
within each comparable spectrum. For an unmeasured peak, leave its
area blank or omit the row. Enter zero only if a zero was measured.
For independent MS/MS spectra, the calibration groups must also
be described (see :ref:`independent_groups`).

With several metabolites, append their rows using the same structure.
With exact-mass peaks, use an m/z column rather than an integer mass
increment. For MS/MS also identify the fragment and, where selected,
the precursor channel. Use the theoretical template generator to
obtain the required columns for your acquisition (:ref:`tutorial_templates`).
See :ref:`Measurements file` for the complete format.

3. Prepare the method
======================

If a method file was provided by the analytical platform, copy it
beside your measurements and check that its metabolite names match.
For this simple MS case you only need three columns:

.. literalinclude:: ../examples/MS/Single_13C_alanine_own_data/Method.dat
   :language: text

Save this table as a tab-separated file named Method.dat beside
Measurements.tsv. Ala must have exactly the same spelling in both
files. For several metabolites, include a row for each measured
ion. You can reuse this method for other samples or labeling
experiments measured with the same analytical method.

Alternatively, use **Correction > Correction method editor…** to
create this definition. Enter Ala, C3H8NO2 and charge 1, select MS,
set the tracer and resolution, and generate the measurements
template. You can enter the four areas for Labeled_1, test the
correction, inspect the corrected fractions, and save the method.
The :doc:`method_editor` guide provides a complete worked example
for a more complex MS/MS case.

4. Correct the measurements
=============================

1. Start IsoCor and click **Load measurements…**. Select
   Measurements.tsv from the example. The method is automatically
   found beside the file. If it is not, choose **Method…** and select
   the appropriate Method.dat. If you have explicitly selected a
   different method or reference table previously, reset the file
   selections first.
2. Select ¹³C under **Isotopic tracer(s)**. Set ¹²C to 0.01 and ¹³C
   to 0.99. Check **Correct natural abundance** for this example.
   Other elements' natural abundances are corrected automatically.
   Choose **Low** resolution. The provided Settings.json contains
   these settings. It can also be loaded through the Correction menu.
3. Choose an output folder to keep the numerical results and report.
4. Select **Correction > Check measurements**. If an error is reported,
   read the indicated sample, metabolite or input line and correct
   the file or settings. Missing information in a distribution does
   not necessarily indicate an error.
5. Click **Process**. Wait until the correction completes, then choose
   **File > Open results folder**.

.. figure:: _static/own_data_loaded.png
   :alt: Alanine measurements loaded in IsoCor with low resolution and carbon tracer settings
   :width: 100%

   The alanine measurements and correction settings, ready for processing.

The :doc:`quickstart` guide illustrates the position of each control.
Use :doc:`settings` if you need to choose settings for an experiment
with different tracers, high-resolution MS, or MS/MS.

5. Read and check the results
===============================

Open Measurements_res.tsv with a spreadsheet or your analysis
software. For Labeled_1, find the four precursor fractions
``precursor/13C=0`` to ``precursor/13C=3``. The expected values are
0.1, 0.2, 0.3 and 0.4. They sum to one. The mean enrichment (fraction
of alanine carbon atoms originating from the tracer) is

.. math::

   \frac{0\times0.1 + 1\times0.2 + 2\times0.3 + 3\times0.4}{3}
   = 0.6667.

For Labeled_2, all four fractions are 0.25 and the mean enrichment
is 0.5. The simulated Control has no tracer-derived carbon and the
corrected enrichment is zero, within numerical precision. Its
measured M+1 and higher areas are not zero because of naturally
occurring isotopes.

Open Measurements_QC.html in a web browser. Inspect the entries
marked for review, the measured and reconstructed areas and the
identified precursor fractions. All samples appear in the same results table. Inspect Control in the
numerical results like any other sample.

Keep your original measurements, Method.dat, the settings,
the copied reference tables, numerical results and report for
reproducibility. Do not sum the nominal, marginal, joint and
conditional fractions in the same distribution. Read :doc:`outputs`
for the meaning of each output quantity.

What changes for a different acquisition?
==========================================

For a high-resolution acquisition, use the actual measured m/z and
resolving power (or integration windows). For several tracers, add
each tracer and set its purity and natural-abundance option separately.
In MS/MS, ask which fragments were measured, which atoms were retained,
and whether specific precursor masses were selected. Include these
definitions in the method and the corresponding measurement columns.
The :doc:`tutorials` page provides a specific example for every core
acquisition and tracer combination.

If you have complementary acquisitions of the same sample and metabolite,
you can process them together. Read :ref:`joint_consistency` before
doing so. If you are developing a new analytical method, follow the
:doc:`method_editor` guide to test which fractions and enrichments the
planned acquisitions can determine.
