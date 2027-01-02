.. _Tutorials:

Tutorials
*********

We illustrate the corrections with simulated measurements for which the
isotopic composition is known. Small formulas (e.g. C2N) facilitate
interpretation of the results. They are counting models of isotope
retention, not proposed analytical transitions. The alanine example
uses molecular and product ion formulas with simulated peak areas.

Each folder in the example archive is a complete correction, organized
by acquisition: ``MS``, ``MSMS_all_precursors`` and
``MSMS_selected_precursors``. The folder ``Joint_MS_MSMS`` illustrates
:ref:`joint correction <tutorial_joint>` of two acquisitions. Within each category the folder name
indicates the tracer(s) and analyser resolution. The examples include
method and measurements files, settings and reference results.

:download:`Download all example files <_static/IsoCor_examples.zip>`.

For every tutorial:

1. Extract the archive and open the indicated folder.
2. Start IsoCor and click **Load measurements…**. Select
   Measurements.tsv from the folder. By default IsoCor finds the
   associated method in the same folder. If necessary use **Method…**
   to select it explicitly.
3. Select **Correction > Load correction settings…** and choose
   Settings.json in that folder, or set the correction options as
   indicated in the tutorial. The settings files reproduce the conditions
   used to simulate the areas. For your own data, set the values
   corresponding to your experiment.
4. Choose an output folder, use **Correction > Check measurements**,
   and click **Process**. Inspect the log and results file.
5. Compare the fractions with Reference/Results.tsv. The optional
   compatible bounds shown in certain reference files can be obtained
   from the Method editor (where it supports the acquisition), Python
   or the command line with the bounds option.

If an explicitly selected method from a previous example remains
active, use **Databases > Reset file selections** (close the preceding
measurements first if needed). See :ref:`first_correction` for the
detailed procedure, :doc:`input_files` for preparing your own data,
and :doc:`outputs` for reading the result.

.. _tutorial_ms:
.. _First time using IsoCor:

MS
==

.. _tutorial_ms_single:

Single tracer at low and high resolution
----------------------------------------

Use ``MS/Single_13C_low_resolution`` and ``MS/Single_13C_high_resolution``.
The ion contains two carbon atoms and one nitrogen atom.
Using a ¹³C tracer, there are three tracer isotopologues (0, 1 or 2
incorporated ¹³C atoms). Some of the measured M+1 ions also contain
naturally occurring ¹⁵N.

The simulated corrected fractions are 0.1, 0.5 and 0.4. The mean
enrichment is (0.5 + 2 × 0.4)/2 = 0.65. At high resolution ¹⁵N
is resolved from ¹³C and its contribution to the integrated tracer
peaks is different. The measured areas and correction matrices
therefore differ between the two acquisitions. Both corrections
recover the same underlying isotopologue distribution.

For the low-resolution case follow :ref:`first_correction`. For the
high-resolution case load its Measurements.tsv, keep the same tracer
settings (¹³C 99%, natural abundance checked) and choose **High**,
**Constant**, resolution 100000. Observe that the Model and Resolution
columns are now displayed, but Ref. m/z is not needed for a constant
resolving power. The measurements specify the exact m/z of each peak.
After processing, compare the three fractions and the enrichment with
the low-resolution result.

.. figure:: _static/ms_single_high.png
   :alt: Single tracer MS with constant high resolution.
   :width: 100%

   Correction of resolved ¹³C peaks. The instrument settings appear
   when High mode is selected.

.. _tutorial_ms_multiple:

Multiple tracers at low and high resolution
-------------------------------------------

Using C2N and ¹³C and ¹⁵N tracers, six joint isotopologues are possible.

.. list-table::
   :header-rows: 1

   * - ¹³C count
     - ¹⁵N count
     - Nominal increment
     - Simulated fraction
   * - 0
     - 0
     - 0
     - 1/36
   * - 0
     - 1
     - 1
     - 2/36
   * - 1
     - 0
     - 1
     - 8/36
   * - 1
     - 1
     - 2
     - 10/36
   * - 2
     - 0
     - 2
     - 7/36
   * - 2
     - 1
     - 3
     - 8/36

Select ¹³C in the tracer panel, click **+ Add tracer** and select ¹⁵N.
Each isotope has its own purity and natural-abundance option. The
table above describes the joint tracer isotopologue distribution
used for the simulation, not the measured mass fractions.

First correct ``MS/Multiple_13C_15N_low_resolution_ideal``, with pure tracers
and the light-isotope background. Four peaks are measured.
The M+1 peak combines the ¹³C1 ¹⁵N0 and ¹³C0 ¹⁵N1 isotopologues.
IsoCor recovers their sum (10/36) but cannot quantify the two
fractions individually. Only the joint precursor isotopologue fractions corresponding to M+0
and M+3 are uniquely determined.

Next correct ``MS/Multiple_13C_15N_low_resolution`` with the natural background
and impure tracers. The same four peaks are measured, but isotope
impurities and natural abundance affect the contributions of C and
N differently. Even sums of corrected isotopologue fractions with the same nominal
mass may be ambiguous. For example, the sum corresponding to M+1 can
range from approximately 0.2763 to 0.2792. IsoCor leaves its fraction
empty, and the optional bounds describe the compatible range. The editor
can display these ranges (see :ref:`editor_example`).

.. figure:: _static/check_measurements.png
   :alt: Multiple-tracer low-resolution example with the Check measurements summary.
   :width: 100%

   Checking the measurements before processing. The log indicates
   unresolved information without requiring users to interpret matrix rank.

Finally correct ``MS/Multiple_13C_15N_high_resolution``. At constant resolving
power 100 000 the tracer targets are separated. IsoCor retrieves
the six joint tracer isotopologue fractions and calculates mean enrichments of 0.6667
for ¹³C and 0.5556 for ¹⁵N. The measurements file contains **mz**
instead of the nominal index. IsoCor associates the integrated
m/z with the theoretical isotope targets.

Use the ¹³C and ¹⁵N purities 99% and 99.5%, respectively, and check
natural abundance for both. Set MS ion to **High**, **Constant**,
100000. In the results, select the six rows starting with
``precursor/13C=`` and also containing ``15N=``. These form
the corrected joint distribution. The individual-tracer distributions
(called marginal in the results) and mean enrichments summarize
different aspects of the same labeling distribution. Do not sum these
quantities with the joint isotopologue fractions.

.. figure:: _static/ms_dual.png
   :alt: Intact high-resolution MS with carbon and nitrogen tracers.
   :width: 100%

   Both tracers have been added to the Isotopic tracer(s) panel.
   The measurements file uses integrated m/z rather than the
   nominal mass increment.

.. _tutorial_all:

MS/MS with all precursor masses transmitted
===========================================

If all precursor masses are transmitted and the ions fragmented,
the product mass fractions contain information on tracer incorporation
into the retained atoms. Tracer-derived atoms lost during fragmentation
are not directly measured.

.. _tutorial_all_single:

Single tracer
-------------

In ``MSMS_all_precursors/Single_13C_low_resolution``, fragment F retains carbon 1 of
the two-carbon precursor. Specify F in the measurements and leave
the Q1 channel empty. IsoCor recovers the ¹³C enrichment of F
(0.7), but cannot determine the enrichment of the precursor.
With bounds enabled the latter lies between 0.35 and 0.85 because
the second carbon is not measured.

Set the same ¹³C tracer correction as in single-tracer MS (99%
purity, natural abundance checked). The GUI recognizes the fragment
column and displays **MS/MS · all precursor masses**. Only the
product resolution is needed: choose Low. Inspect the rows
``fragment/F/13C=0`` and ``fragment/F/13C=1`` (0.3 and
0.7), and ``fragment/F/enrichment/13C``.

.. figure:: _static/all.png
   :alt: MS/MS with all precursors, one tracer and low product resolution.
   :width: 100%

   No Q1 setting is necessary because all precursor masses are
   transmitted.

Repeat using ``MSMS_all_precursors/Single_13C_high_resolution``
and high constant product resolution 100000. The file now uses
m/z for the product peaks. The corrected product fractions are
the same.

.. figure:: _static/all_single_high.png
   :alt: One tracer and all precursor masses with high product resolution.
   :width: 100%

.. _tutorial_all_multiple:

Multiple tracers
----------------

First load ``MSMS_all_precursors/Multiple_13C_15N_low_resolution``.
Use 99% ¹³C and 99.5% ¹⁵N and correct their natural abundances.
Choose low product resolution. With C1 and N1 retained, four
joint product tracer isotopologues are possible, but there are only
three nominal product peaks. In particular, the carbon-labeled
and nitrogen-labeled products both contribute to M+1.

.. figure:: _static/all_dual_low.png
   :alt: Two tracers, all precursor masses and nominal product peaks.
   :width: 100%

   The product spectrum alone does not distinguish the two singly
   labeled species at low resolution.

In ``MSMS_all_precursors/Multiple_13C_15N_high_resolution``, fragment F retains C1 and N1 from
the C2N precursor. The product analyser resolves ¹³C and ¹⁵N.
The joint product isotopologue distribution is identified (mean enrichments 0.7222
and 0.5556, respectively). The precursor contains only one
nitrogen atom, which is retained in F, so its nitrogen enrichment
is also identifiable. The precursor carbon enrichment is ambiguous,
because its second carbon is lost. Select high constant product
resolution 100000 and compare the results with the nominal
acquisition. Four resolved product peaks are measured.
The corrected joint product isotopologue fractions are 4/36, 6/36, 12/36 and
14/36 (in order of increasing C and then N count).

.. figure:: _static/all_dual.png
   :alt: Two tracers and all precursor masses with high-resolution product measurement.
   :width: 100%

   The product resolution distinguishes the C and N contributions.
   Resolving the fragment does not recover the label of the lost carbon.

Combining fragments
-------------------

The ``MSMS_all_precursors/Single_13C_low_resolution_two_fragments`` directory describes a three-carbon precursor
and two different C2 fragments. The atom maps, C1,C2 and C2,C3,
are essential to combine these measurements. Select pure ¹³C
and correct its natural abundance, at low resolution. Each
fragment constrains its own labeling. Even when both distributions
are determined, their overlap does not in general determine all
positional label correlations in the precursor. Each fragment has
its own intensity group by default and its overall product yield
can differ. Select the corresponding Settings.json and inspect
the rows beginning with ``fragment/F12/`` and ``fragment/F23/``.

.. figure:: _static/all_two_fragments.png
   :alt: Two differently mapped two-carbon fragments measured from all precursors.
   :width: 100%

   The precursor X is defined once in terms of its formula and
   charge, with separate rows for the two fragments in the method.

.. _tutorial_selected:

MS/MS with selected precursors
==============================

A measurement of a selected precursor and a given product
contains information about labeling in the product and in the
complementary atoms lost during fragmentation. The natural abundance
and impurity contributions to both ions must be considered jointly.

.. _tutorial_selected_single:

Single tracer
-------------

Correct ``MSMS_selected_precursors/Single_13C_low_resolution``. This example contains
the same precursor, fragment and labeling distribution as
MSMS_all_precursors/Single_13C_low_resolution, with selection of the nominal precursor channels.
For example, the precursor M+1 to product M+1 measured transition
corresponds to a product with shift +1 and a loss with shift 0.
The transition M+1 to product M+0 corresponds to a product with
shift 0 and a loss with shift +1.

After correction, 60% of the singly labeled precursors retain the
label in the product (F) and 40% lose it. IsoCor also retrieves
the intact precursor distribution (0.1, 0.5, 0.4) and mean enrichment
(0.65). Here precursor and product measurements are from a common
calibrated intensity scale.

Load the file, select ¹³C with 99% purity and natural abundance
checked, and set both analyser rows to Low. In the measurements,
the precursor_isotopologue column indicates the selected precursor
and the isotopologue column indicates the product. A precursor
selection is not a sample identifier.

.. figure:: _static/selected.png
   :alt: Selected nominal precursor and product transitions with one tracer.
   :width: 100%

   Q1 and Product now have independent controls. IsoCor detects these
   acquisition characteristics from the input measurements.

To try high-resolution options with the same population, use the
three Single_13C directories below (constant resolving power 100000
where High is specified). These examples illustrate that either
analyser can have higher resolution independently.

.. list-table::
   :header-rows: 1

   * - Example in MSMS_selected_precursors
     - Q1
     - Product
   * - Single_13C_high_Q1_low_product
     - High
     - Low
   * - Single_13C_low_Q1_high_product
     - Low
     - High
   * - Single_13C_high_Q1_high_product
     - High
     - High

.. figure:: _static/selected_single_mixed.png
   :alt: One tracer with high Q1 and low product resolution.
   :width: 100%

.. figure:: _static/selected_single_high.png
   :alt: One tracer with both analyser resolutions set to high.
   :width: 100%

   The input columns and the resolution controls depend on the
   actual acquisition. These corrections recover the same precursor
   and product fractions for the simulated population.

.. _tutorial_selected_multiple:

Multiple tracers
----------------

In ``MSMS_selected_precursors/Multiple_13C_15N_low_resolution``, the product retains both
carbons and loses nitrogen. Both analysers measure nominal mass increments.
With ideal tracers for a precursor shift of +1, a product shift
of +1 indicates label on a carbon while a product shift of 0
indicates label on nitrogen.

In the complete example, natural isotopes and impure tracers
also contribute to the signals. The joint correction retrieves
all six joint precursor tracer isotopologue fractions (the same values as
in MS/Multiple_13C_15N_high_resolution). This illustrates that fragmentation can add
isotopic information even without high mass resolution, when the
atom map and the measured transitions distinguish the labels.

Load the data and its settings (99% ¹³C, 99.5% ¹⁵N, natural
abundance correction for both, Low for both analysers).
Inspect the six joint precursor isotopologue fractions and the
precursor-product transition fractions. A product with no nitrogen
cannot itself report nitrogen labeling. The combination of precursor
and product mass shifts supplies this information.

.. figure:: _static/selected_dual.png
   :alt: Carbon and nitrogen tracer correction with nominal precursor and product channels.
   :width: 100%

   Fragment F and all selected precursor/product transitions
   are described in the input files.

Different precursor and product resolutions
--------------------------------------------

Use ``MSMS_selected_precursors/Multiple_13C_15N_high_Q1_low_product``, in which Q1 resolves fine
structure and the product analyser measures nominal mass increments.
The product contains C1 and N1. The precursor's ¹⁵N count and
the product's total increment allow the carbon label in the
fragment to be inferred. For this simulated acquisition all eight
labeling states defined by C1, C2 and N1 are identifiable.
The precursor and product enrichments correspond to the same
population used in the other MS/MS examples. Load Settings.json
or select both tracers as above, high constant Q1 resolution
100000 and low product resolution.

.. figure:: _static/mixed.png
   :alt: High Q1 mass resolution and nominal product peaks in a multiple-tracer correction.
   :width: 100%

Repeat using ``MSMS_selected_precursors/Multiple_13C_15N_high_Q1_high_product``
with both resolving powers 100000. Both precursor and product
channels now use m/z. Compare the joint precursor and product
isotopologue fractions. High resolution in both analysers is not necessary to
identify these particular isotope counts in the simulated design.
For the analytical correction matrix underlying this example and the
comparison with full precursor transmission, see :ref:`worked_msms_matrix`.

.. figure:: _static/selected_dual_high.png
   :alt: Multiple-tracer MS/MS with high resolution for both precursor and product.
   :width: 100%

The ``MSMS_selected_precursors/Multiple_13C_15N_alanine_low_Q1_high_product`` directory illustrates the opposite configuration
for protonated alanine. Select precursor masses nominally and
measure product m/z at Orbitrap resolution 60 000 at m/z 200.
The ¹³C and ¹⁵N purities are 99% and 99.5%, respectively, and their
natural abundances are corrected.

.. image:: _static/isocor_msms.png
   :alt: MS/MS of alanine with nominal Q1 and high-resolution product measurements.
   :width: 100%

The fragment Ala44 retains two of the three carbons and the nitrogen.
The corrected precursor enrichments are approximately 0.3547 (¹³C)
and 0.4615 (¹⁵N). Product enrichments are 0.3974 and 0.4615.
The nitrogen count is retained by the fragment, whereas the two
fractions of carbon atoms describe different moieties.

Independently normalized spectra
--------------------------------

Correct ``MSMS_selected_precursors/Multiple_13C_15N_low_resolution_separate_spectra``. The precursor and product
formulas are those of Multiple_13C_15N_low_resolution, with ideal isotope
distributions. The product spectra of individual selected precursors
have each been normalized to one. The group column separates
these spectra.

For a singly labeled precursor, carbon-only fragments with either
zero or one label are observed. The relative product signals
constrain the label combinations within the selected precursor
spectrum. However, the total amount of this precursor relative
to other precursor channels is unknown. Inspect the group column in Measurements.tsv and
ensure different precursor spectra have different group names.
Use the ideal tracer settings (pure tracers, natural-abundance
correction of tracer elements unchecked) supplied in Settings.json.
IsoCor reports conditional product isotopologue fractions where they can be
uniquely determined, without reporting an overall precursor
isotopologue distribution that the measurements cannot establish.

.. figure:: _static/separate_spectra.png
   :alt: Independent normalized spectra for several nominal precursor channels.
   :width: 100%

   The group column in the input file describes independently
   scaled signals. It is not a correction option that can be guessed
   from the peak areas.

Other situations
================

Incomplete measurements
-----------------------

In ``MS/Multiple_13C_15N_high_resolution_missing_peaks`` two of the six high-resolution tracer
targets are not measured. Their areas are empty. Although this
method could distinguish the six tracer isotopologues, the actual
set of measurements provides insufficient information to determine
the complete distribution. IsoCor reports ambiguity and optional
bounds. A missing peak is not assumed to be zero.

Use the same settings as in the complete resolved dual-tracer
MS example. Two area cells are blank. Use Check measurements to
see that the distribution is not complete. The corrected fractions
not determined by the available areas remain empty.

.. figure:: _static/missing_peaks.png
   :alt: High-resolution multiple-tracer MS with missing area entries.
   :width: 100%

Tracer element with several isotopes
------------------------------------

Use ``MS/Single_34S_low_resolution`` with a ³⁴S tracer and an S2 ion. In
Settings.json each of the five sulfur database entries has a
purity fraction (including the zero-abundance placeholder).
The intended tracer targets have nominal increments 0, 2 and 4.
The correction accounts for contributions of the other sulfur
isotopes. IsoCor yields fractions 0.1, 0.5, 0.4 and mean ³⁴S
enrichment 0.65.

.. figure:: _static/sulfur.png
   :alt: Tracer panel showing all five sulfur purity entries.
   :width: 100%

   All isotopes in the reference table must be accounted for
   in the purity vector, even those with fraction zero.

.. _tutorial_classic:

MS with a metabolite database
-----------------------------

The ``MS/Single_13C_fumarate_low_resolution`` directory contains fumarate measurements and the
associated databases. Load Measurements.tsv. IsoCor discovers
Metabolites.dat beside it (or select it explicitly using Method…) and use pure ¹³C with natural abundance correction
of the tracer unchecked, at low resolution. The five corrected
isotopologue fractions are approximately 0.4117, 0.2565, 0.1352,
0.1542 and 0.0424. The mean enrichment is 0.2898.

The same measured nominal cluster can be provided with a per-cluster
resolution in ``MS/Single_13C_fumarate_high_resolution``. To perform the corresponding
high-resolution correction, simply load its Measurements.tsv
and the corresponding settings. The GUI automatically displays
**From measurements** in the Resolution panel. The five individual
peaks of a cluster have the same supplied resolving power. The
mean enrichment is about 0.28984, close to but not exactly the
low-resolution result, because the correction of isotope contributions
depends on resolution.

.. figure:: _static/local_resolution.png
   :alt: Established single-tracer measurement format containing per-cluster resolution.
   :width: 100%

.. _tutorial_templates:

Generate a list of masses or transitions to measure
===================================================

When developing a method, you do not need to calculate all tracer
isotopologue masses by hand. IsoCor can generate a measurements
template from the analytical method, tracer identities
and the analyser settings. This is useful for preparing a peak
integration list or checking the masses provided by a platform.
Use **Generate m/z list** and **Export m/z list…** in the Method editor
(:ref:`build_method`) to view and export the list for the current ion or
the entire saved method. Purity and natural-abundance options can be
changed without regenerating the editor's list or losing entered areas.
The following examples show how to export the channels for a saved method.
You can also export only the metabolite currently being edited.

The template refers to the theoretical targets under the specified
acquisition model, not to peaks detected in raw spectra.

Example 1: resolved MS with two tracers
---------------------------------------

1. Open IsoCor without loading measurements. To reuse the example
   correction settings, select **Correction > Load correction settings…**
   and open Settings.json from ``MS/Multiple_13C_15N_high_resolution``.
2. Open **Correction > Correction method editor…**. Click **Load method…**
   and select Method.dat from the same example. Select X and the MS mode.
   Check the ¹³C and ¹⁵N tracers and set High, Constant and resolution
   100000 if you have not loaded the settings file.
3. Click **Export m/z list… > All metabolites in saved method**.
   Choose a filename different from the original measurements.
   IsoCor writes six resolved isotope targets for X with their
   calculated theoretical m/z and isotope-count identifiers.
4. Open the generated TSV in a spreadsheet. In the ``mz`` column,
   keep the theoretical target m/z or provide the actual integrated peak m/z
   matching that target. Specify the integration interval instead if the
   actual window differs. Enter the sample name and its measured areas.
   Repeat the rows for every sample. When peaks overlap, use the single
   combined channel listed by IsoCor rather than duplicate its area.
5. Save the completed table as a TSV and use it as Measurements.tsv
   in the main window. Select the same method and settings.

Example 2: nominal MS/MS with selected precursors
-------------------------------------------------

Load Settings.json from
``MSMS_selected_precursors/Multiple_13C_15N_low_resolution``
in the main window, then open the correction method editor and load
Method.dat from the same folder. Select X and set the mode to
**MS/MS · selected precursors**. Check that the precursor and product
resolution are both Low. Click **Export m/z list… > All metabolites
in saved method**. The resulting list has six transitions for fragment F. For each, the nominal precursor and product increments
and theoretical constituent masses are given. It can be compared with
Reference/Template.tsv in the example.

.. figure:: _static/template_saved.png
   :alt: Correction method editor showing the successful export of a blank measurements template.
   :width: 100%

   The status at the bottom of the editor reports the number of
   exported channels and the template filename.

For all-precursor MS/MS choose **MS/MS · all precursors** instead.
The precursor columns need not specify a selected precursor. For
high-resolution precursor selection, set the resolving power of Q1
in the editor or specify it in Method.dat. When exporting the whole
saved method, the selected precursor mode applies to all fragments.
For a method containing both MS/MS acquisition types, generate
separate templates and combine the applicable rows. Confirm the
actual isolation and integration limits with the acquisition method.

The template contains tracer targets with nonzero predicted response.
It does not enumerate every natural-abundance satellite. A method
might require additional measurements or different windows. The
:ref:`build_method` tutorial describes how to test the information
that can be retrieved from the chosen channels.

.. _tutorial_windows:

Explicit precursor and product m/z intervals
============================================

For some acquisitions the actual isolation and integration regions
are known. They may not correspond to the theoretical regions
calculated from the resolving power. In this case provide the
lower and upper m/z limits for the acquired channels.

The folder
``MSMS_selected_precursors/Multiple_13C_15N_windows_and_response``
describes a nominal double-isotope selected-precursor acquisition of
C2N with a C2 product. The example uses explicit m/z intervals for
both stages, and known response differences between the transitions
(response 2 instead of 1 for the M+1 product transitions).

.. literalinclude:: ../examples/MSMS_selected_precursors/Multiple_13C_15N_windows_and_response/Measurements.tsv
   :language: text

Load Measurements.tsv and its Settings.json (ideal ¹³C and ¹⁵N
tracers, low nominal resolution). The actual intervals specified
in the measurements define the rectangular transmission and
integration regions. No nominal index or theoretical m/z assignment
is required for those rows. The areas in the calibrated group are
proportional to the abundance of the contributing isotopic species times their
known response factor. Both precursors and products are assigned as
part of the correction, and the known factors are accounted for.

Process the file and verify that the six joint precursor isotopologue fractions
are approximately 0.0278, 0.0556, 0.2222, 0.2778, 0.1944 and 0.2222
in the order (0,0), (0,1), (1,0), (1,1), (2,0), (2,1) of ¹³C and
¹⁵N counts. The response factors are experimental input, not
estimated from the peak areas. An omitted factor means a response
of one. Use that assumption only when the relative responses are
comparable. Do not infer common calibrations from independent spectra.

The numerical limits in this example are illustrative. Obtain the
actual acquisition and integration limits for your instrument rather
than reusing these values. See :ref:`independent_groups` and
:doc:`settings`.

.. _tutorial_derivative:

MS/MS of a derivatized ion
==========================

A derivative can bring atoms that cannot acquire metabolic labeling.
Their isotope abundances must still be accounted for. The
``MSMS_selected_precursors/Single_13C_derivative`` example illustrates
this situation with a hypothetical two-carbon molecule X and
an extra carbon added by a reagent, ReagentC.

.. literalinclude:: ../examples/MSMS_selected_precursors/Single_13C_derivative/Method.dat
   :language: text
   :caption: Method.dat describes the labelable molecule and the fragment.

.. literalinclude:: ../examples/MSMS_selected_precursors/Single_13C_derivative/Derivatives.dat
   :language: text
   :caption: Derivatives.dat describes the non-labelable carbon introduced by the reagent.

The measured precursor contains three carbon atoms, but only two
can originate from the tracer. F retains the labelable atom C1
and the additional reagent carbon. The ``atoms`` column therefore
contains C1, while ``fragment_derivative`` contains C. The derivative
name in the measurements links to its formula in Derivatives.dat.
An inline ``derivative_formula`` in Method.dat could alternatively
describe this extra carbon (in that case omit the derivative name
from the measurements).

Load Measurements.tsv, check that the corresponding derivative
table is active (Databases > Show active files), and load Settings.json.
The tracer is pure ¹³C and its natural-abundance option is off.
The natural abundance of the reagent carbon is nevertheless
corrected. There are signals at M+3 of the precursor and M+2
of the product, even though neither can contain three or
two tracer-derived carbon atoms, respectively.

After correction, the precursor tracer fractions are 0.1, 0.5
and 0.4 (0 to 2 tracer atoms) and the fragment fractions are
0.3 and 0.7 (0 to 1 tracer atom). The extra carbon is not counted
when calculating mean enrichment. See :ref:`Formulas` for how to
describe a real derivatized ion.

.. _tutorial_quality_control:

Review a corrected batch in the quality control report
========================================================

The simulated ``Quality_control`` example contains several metabolites
and samples in a multiple-tracer MS experiment. The method specifies
the local resolving power for each ion. Both tracers have 95% purity,
and their natural abundances are corrected.

1. Load Simulated_measurements.tsv, check the selected Method.dat
   and load Settings.json. Choose an output folder and process.
2. Open Simulated_measurements_QC.html in the results folder.
   The overview separates the quality of the fit from the information
   that can be obtained from the measurements.
3. Filter for entries that require review. Glycine in Labeling 2
   contains two explicitly missing peak areas. Its reconstruction
   is good, but the precursor distribution cannot be determined
   uniquely. Open the metabolite entry and inspect the unresolved
   fractions. The reference report also displays feasible ranges
   (generated with the CLI --bounds option, or bounds=True in Python).
   These ranges are not experimental confidence intervals. Routine single-file
   GUI correction does not calculate the optional ranges.
4. Glutamate in Labeling 2 has a deliberately inconsistent spectrum.
   The corrected distribution is mathematically identifiable under the
   model, but the measured and reconstructed signals differ substantially.
   Inspect the peak-level residuals. Changing the review threshold
   filters the report without changing the corrected results.
5. In the case of Aspartate, nominal mass measurements cannot distinguish
   all isotope compositions. The good reconstruction does not imply
   that every individual joint fraction is quantified.
6. Inspect any entries marked **Not corrected** or **Partial correction**.
   Read the explanation in the detail view. A partial correction uses
   only the spectra indicated as contributing to the shared composition.

Compare your report with Reference/Quality_control.html. The reference
HTML was generated using the same simulated measurements and may be
opened directly. See :ref:`quality_control_report` for the mathematical
definition and interpretation of the reconstruction residuals and
the indicator thresholds.
