.. _build_method:

Correction method editor
************************

To compare acquisitions before collecting data, see :doc:`designer`.

Developing an analytical method
===============================

What ions should be measured in order to obtain the labeling information
of interest? For instance, can one determine the distribution of ¹³C and
¹⁵N in a metabolite with a low-resolution MS/MS method? Is it necessary
to resolve the two isotopes in the precursor or product spectrum? Can the
measurement of a second fragment provide additional information?

The **Method editor** helps answer such questions. It is primarily intended
for analysts defining new methods, but it can also be used to add a
metabolite to a method and to test a correction on a small dataset.
It is accessible via **Correction > Correction method editor…** in the
main window. The editor uses the same correction algorithms and analyser
and tracer controls as the main window. It does not replace routine
correction of a file containing several metabolites and samples.
Hover over a field or button for help with its use.

The method describes ion formulas and atom retention. The tracer identities, ion definitions and acquisition settings
determine the theoretical measurement channels. Tracer purity and
natural abundances determine the corrections applied to these channels. The editor allows these channels to be generated, populated with
peak areas and corrected. The results indicate what is determined by the
measurements and what remains undetermined.

.. figure:: _static/editor_start.png
   :alt: Empty method editor showing the method file, measured ion, correction settings, measurements and results panels.
   :width: 100%

   Method editor. The upper panel concerns the definition of the method, while
   the lower panels concern the test measurements and results.

.. _editor_example:

Example: testing a double-isotope MS/MS method
==============================================

Consider the hypothetical ion X (formula C2N, charge +1).
We wish to quantify its ¹³C and ¹⁵N isotopologues by MS/MS with nominal
mass selection of the precursor and product. Choose a fragment F of
formula C2 (charge +1) which retains both carbons and loses nitrogen.
No actual analyte is implied by these formulas. They illustrate the
isotope information provided by this particular atom mapping.

In this example, a singly labeled precursor can have a label on carbon
or on nitrogen. If the product is unlabeled, the label is in the loss
(nitrogen). If the product is labeled, the label is on carbon.
This acquisition therefore provides information on the two tracers
despite the low mass resolution. The correction must still account for
naturally occurring isotopes and isotopic impurities in both parts of the
precursor.

1. Open a new method
--------------------

In the main GUI, select **Correction > Correction method editor…**.
Click **New method** if a method is already loaded in the editor.

Fill in the **Measured ion** fields:

* Metabolite: X
* Ion formula: C2N
* Charge: 1
* Acquisition: **MS/MS · selected precursors**

In the fragment fields enter the name F, product formula C2,
charge 1 and retained atoms C1,C2 (equivalently, C1-2). The atom IDs refer to the atoms of
the precursor (see :ref:`atom_mapping`). Use the same numbering
convention for all fragments of a given precursor. For MS simply
choose **MS**. The fragment fields are not needed. For a method
measuring product spectra without selection of precursor isotopologues,
choose **MS/MS · all precursors**.

2. Define the correction and generate a list of masses
------------------------------------------------------

In **Isotopic tracer(s)** select ¹³C, enter its purity (0.01 for
¹²C, 0.99 for ¹³C), and check **Correct natural abundance**.
Click **+ Add tracer**, select ¹⁵N, enter 0.005 and 0.995, and
check its natural-abundance option. Set both **Precursor (Q1)** and
**Product** modes to **Low**. As in the main window, additional
model, resolution and reference m/z fields appear only when relevant.
Where the method defines analyser settings explicitly, those settings
take precedence over the editor controls.

Click **Generate m/z list**. The editor calculates the channels for
the ion definition and parameters (here six precursor/product
transitions). The **Measurements** table is populated with these
channels, one-based row numbers and simulated test areas. The row
numbers correspond to the numbers in error messages. You can immediately
click **Test correction**, then inspect the corrected fractions. The
default areas are computed from an illustrative population in which each
accessible tracer atom has a 50% independent probability of being labeled.
The actual tracer purity, natural abundance and acquisition settings are
used to compute the areas. These values are not experimental
measurements and do not independently validate your atom mapping. In exact-mass acquisitions the
channels are displayed in m/z. In nominal acquisitions they are
displayed as M+k, with theoretical constituent masses in the m/z column.
Use the horizontal scrollbar if several masses share a channel.
For selected precursors the TSV also contains theoretical precursor m/z
values. Choose **Export m/z list… > Current metabolite** to save the
blank measurements for the acquisition you are preparing. Choose
**All metabolites in saved method** for the complete saved method
(using the selected acquisition mode and settings). Neither export
includes the peak areas entered for the test. Exporting the entire
method uses the saved ion and fragment definitions, not unsaved changes
to the current metabolite. Select the acquisition mode and resolution
settings to use for the export.

During generation of either export, **Export m/z list…** becomes
**Stop**. Click it to interrupt the calculation without changing the
draft, entered test areas or previously saved files. IsoCor writes the
new TSV only when the calculation is complete.

The two channels from M+1 distinguish labels on carbon and nitrogen.
The generated rows are numbered in the order shown in the table below.

3. Enter peak areas and test the correction
-------------------------------------------

To reproduce the example with a different simulated population, replace
the default areas with the areas from
``MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Measurements.tsv``
in the :download:`example archive <_static/IsoCor_examples.zip>`.
The relevant transitions and areas are shown below.

.. list-table::
   :header-rows: 1

   * - Row
     - Precursor
     - Product
     - Area
   * - 1
     - M+0
     - M+0
     - 2958.30869999
   * - 2
     - M+1
     - M+0
     - 5696.46205001
   * - 3
     - M+1
     - M+1
     - 22268.77060002
   * - 4
     - M+2
     - M+1
     - 27708.354566647
   * - 5
     - M+2
     - M+2
     - 19333.365144434
   * - 6
     - M+3
     - M+2
     - 22034.738938899

Click an area cell to edit it. Press Enter or Tab to advance,
or copy the column of areas from a spreadsheet, click the first
area cell and paste (Ctrl+V or Command+V). Always verify the order of
channels before pasting. Fill in every area for this test, entering zero
only for an actual measured zero. At least one area in every group
must be positive. The method editor is intended for complete test
templates. For missing peaks, custom isolation limits or independently
calibrated groups, prepare a measurements file and use the main
correction or the Python/command-line interfaces. To evaluate several
separately acquired datasets together, use :ref:`tutorial_joint`.

Click **Test correction**. While IsoCor generates the m/z list or tests
the correction, the active button changes to **Stop**. The method,
correction settings and peak areas are locked during the calculation.
Click **Stop** to interrupt it immediately. The editor keeps your draft
and any previously entered areas. Run a successful test before saving.

If you change tracer purity or whether the
natural abundance of a tracer element is corrected, the same areas and
mass channels are retained. Click **Test correction** again with the
new settings. A new list is needed when changing the tracer identities,
ion definition or acquisition settings that can change the channels.
The editor displays corrected fractions in
**Results**. For this simulated dataset all six joint precursor isotopologue fractions
are determined, including the two different species contributing to
the M+1 precursor. The fraction of precursor with ¹³C=1 and ¹⁵N=0
is approximately 0.2222 (8/36). For ¹³C=0 and ¹⁵N=1 it is 0.0556
(2/36). The precursor mean enrichments are 0.6667 for carbon and
0.5556 for nitrogen.

.. figure:: _static/editor_result.png
   :alt: Results tab with the identified corrected isotopologue fractions.
   :width: 100%

   Corrected fractions from the test. The interpretation column indicates
   whether each quantity can be determined from the measurements.

.. figure:: _static/editor_retest.png
   :alt: Method editor with a populated m/z list, changed tracer purity and a successful correction.
   :width: 100%

   Peak areas remain in the table when testing another tracer purity or
   natural-abundance setting for the same channels.

4. Examine the accessible information
-------------------------------------

Select the **Fraction ranges** tab. Select the distribution to inspect
(e.g. **precursor**). A dot represents a determined fraction. An
orange range represents the minimum and maximum compatible fractions,
given the data, correction settings and non-negativity constraints.
The displayed axis represents a fraction (0 to 1).

.. figure:: _static/editor_determined.png
   :alt: Fraction ranges with dots for the six identified precursor isotopologue fractions.
   :width: 100%

   The six precursor fractions are determined in this acquisition.
   Use the selector above the plot to examine the other distributions.

For comparison, load the Method.dat from
``MS/Multiple_13C_15N_low_resolution``, select X and **MS**,
retain the same tracer settings and use low resolution. Generate the
template, enter the four areas from its Measurements.tsv and test again.
Several different labeling distributions can account for the measured
mass fractions. For example, the two singly labeled tracer
isotopologues cannot be quantified separately.

.. figure:: _static/editor_ranges.png
   :alt: Fraction ranges showing compatible intervals for unresolved dual-tracer nominal MS fractions.
   :width: 100%

   Low-resolution MS of C2N with ¹³C and ¹⁵N. The horizontal intervals
   show the ambiguity of individual corrected fractions. They are not
   experimental error bars.

The plot is quantitative: the boundaries are calculated for each
quantity, and not drawn from an arbitrary estimate of the isotope
distribution. A narrow or coincident interval may also arise from
non-negativity constraints in the particular sample. Intervals for
different fractions are not necessarily attainable simultaneously.
These are not confidence intervals and do not account for measurement
noise. See :doc:`identifiability`.

To compare different acquisition designs, change the acquisition,
fragment, resolution or tracer identities, generate a new list and
provide appropriate test areas for that design. Do not reuse the areas
of different mass channels just because their nominal numbers coincide.
A synthetic dataset can be useful for planning but must be followed by
a test on experimental standards with the actual analytical method.

5. Save the verified method
---------------------------

Select **Method.dat preview**. This tab displays the fields of the
ion definition that will be written to the method. Check that the
ion formula, charge, fragment formula and atom map are correct.

.. figure:: _static/editor_preview.png
   :alt: Method.dat preview displaying the precursor and product formula and retained atoms.
   :width: 100%

   Preview of the method definition before saving it. The test areas
   and global correction settings are not included in the method.

After a successful test click **Create method…** to save a new
method file, or **Append metabolite…** / **Save changes…** as appropriate
when a file has been loaded. The editor prevents case-insensitive
duplicate metabolite names, conflicting definitions and overwriting a
method changed externally since it was loaded. The save operation
requires confirmation. A successful correction with unresolved fractions
can be saved. It is the user's responsibility to check that the
quantities of biological interest can be determined.

To correct your actual dataset, return to the main window and select
the saved method (or place Method.dat beside Measurements.tsv). Provide
the corresponding measurements and correction settings.

Updating a method that already exists
======================================

1. Open **Correction > Correction method editor…**, then **Load method…**.
   Select the method (including a simple Metabolites.dat if you have one).
2. Choose a metabolite in the selector. To add a metabolite, click
   **Add metabolite**. To modify an existing one, choose it and edit the
   fields. A fragment-containing method does not specify whether Q1 was
   selected for a particular experiment, so check the **Acquisition**
   selector after loading the entry. Choose selected precursors if needed.
3. For several product ions of the same precursor, use **Add fragment**,
   select a fragment and enter its properties. To delete one, select it
   and use **Remove fragment**. The precursor formula and charge are
   common to all fragments. Each product has its own identity and atom map.
   For a different ion form of the same molecule used in a separate
   dataset, enter the common identifier in **Shared molecule ID**
   and verify all atom mappings (see :ref:`joint_consistency`).
4. Generate the m/z list, enter areas for a representative sample,
   test the correction, and review the results and fraction ranges.
   Changes to the channels require regenerating the list. Changes to
   purity or natural-abundance options only require retesting.
5. Click **Save changes…** for an existing metabolite or **Append
   metabolite…** for a new one. To remove an entire metabolite and its
   fragments, select it and use **Remove metabolite…** and confirm the
   deletion. This does not require a test correction.

.. figure:: _static/editor_multiple_fragments.png
   :alt: Editor loaded with two carbon fragments of a common precursor.
   :width: 100%

   Editing a method containing two overlapping fragments. The fragment
   selector allows each to be inspected separately.

The editor preserves other columns of an existing method. Additional
fields such as explicit isotope identifiers, derivative formulas and
ion-specific analyser calibrations can be edited directly in the
tab-separated method file (see :doc:`input_files`). Close and reload
the method after external changes. Keep a backup of your original method.

.. important:: A successful numerical correction verifies consistency
   with the specified isotope model, not the chemical identity of an
   ion or the physical atom mapping. Verify these experimentally or
   from the established fragmentation pathway. Validate quantification
   and response calibration with the experimental method before routine use.

Compact atom identifiers
========================

For a large fragment, enter ranges in **Retained atoms** instead of
listing every position. For instance, C2-15,C20 retains fourteen carbon
atoms from C2 to C15 and one additional carbon at position 20. The same
notation can be used in the atoms column of Method.dat. Ranges are
inclusive, numbered within each element, and cannot overlap. The
original explicit notation remains valid.

If the editor reports an invalid atom identifier, check the precursor
formula, fragment formula and numbering. The editor uses the same
validation as correction from files or Python. Changing the isotope
purity or natural-abundance option retains test areas. Run the test
again before saving. Changing a fragment or the resolution may change
the channel list, in which case regenerate it and check the new areas.

If a fit is approximate or partial, the editor displays a warning.
Inspect the data and the fraction ranges before accepting the definition.
A save confirmation includes the warning. The correction does not itself
prove that the fragmentation assignment is correct.
