.. _tutorial_joint:

Joint correction of several datasets
************************************

Why combine measurements?
=========================

The same metabolite can be measured by different analytical methods,
for example by intact MS and by MS/MS, or with different precursor
and product ion selections. Each acquisition may provide only part of
the isotopic information of interest. IsoCor can correct the data
together, using the complementarity of the measurements to identify
additional isotopologue fractions or mean enrichments.

The datasets need not have comparable areas. For instance, the signal
of an intact ion may be much larger than that of its fragment. Each
dataset has its own acquisition settings and intensity groups. All
measurements of the same sample and metabolite constrain the same
labeling distribution.

.. _joint_consistency:

Which datasets can be combined?
===============================

A method describes the ions as measured in a particular acquisition.
Each measurements file can have its own Method.dat, including product
formulas, atom mappings, charge and resolution. A single method file
can also serve several acquisitions if it describes all of their ions.

Before correction, check the following:

* The sample and metabolite names agree **exactly** across files for
  observations to be combined. Use different sample names for biological
  replicates, sampling times or different biological materials.
* The same tracer identities, natural-abundance options, purity and
  isotopic reference table apply to the labeling experiment.
* The precursor formulas describe the same labelable molecular backbone.
  Different adduct or derivative atoms that cannot acquire tracer
  labeling must be described as non-labelable moieties where appropriate.
  The number of accessible atoms of each tracer element must agree.
* Use the same atom numbering for all fragments and methods. For any
  fragment retaining some but not all atoms of a tracer element,
  explicitly list the retained atoms, even if it is the only fragment
  in that file. For example, C1,C2 and C2,C3 share exactly one carbon
  position. If the second fragment actually retains C1,C2, assigning
  C2,C3 falsely introduces complementary information.
* For different precursor formulas, charges, derivatives or InChIs,
  use the same nonempty ``molecule_id`` in the corresponding definitions
  in each method (the **Shared molecule ID** field of the Method editor).
  Retain the same measured metabolite name as well. This ID documents
  the common molecule and atom numbering convention. It does
  not provide an atom map by itself. Use a separate file for each
  derivative of a given metabolite when combining them.

.. warning::

   **Carefully verify the consistency of differently described ions
   before performing a joint correction.** A matching metabolite
   name, a shared molecule ID or a successful numerical fit cannot
   establish chemical equivalence. In particular, verify that ion
   formulas, the labelable and non-labelable atoms, fragment atom
   retention, relative responses and sample correspondence are
   compatible. An incorrectly mapped or unrelated ion may yield
   apparently complete and plausible corrected fractions. If these
   assumptions cannot be verified, correct the measurements separately.

Example: combine nominal MS and MS/MS
=====================================

Consider the hypothetical C2N ion used in other tutorials, with two
tracers (¹³C and ¹⁵N). Its six joint precursor isotopologue fractions correspond to
tracer-derived carbon counts 0, 1 or 2 and nitrogen counts 0 or 1. In MS at nominal
resolution the M+1 signal contains both the singly ¹³C-labeled and
singly ¹⁵N-labeled tracer isotopologues. The C2 product contains both carbon atoms
but loses nitrogen. If all precursor masses are transmitted, its
mass fractions yield the ¹³C isotopologue distribution after correction,
irrespective of nitrogen labeling.

To see how these data complement each other, open the folder
``Joint_MS_MSMS`` in the :download:`example archive <_static/IsoCor_examples.zip>`.
The files describe a common sample S1 and metabolite X.

.. literalinclude:: ../examples/Joint_MS_MSMS/MS.tsv
   :language: text
   :caption: MS.tsv — nominal precursor distribution

.. literalinclude:: ../examples/Joint_MS_MSMS/MSMS.tsv
   :language: text
   :caption: MSMS.tsv — nominal C2 product distribution

.. literalinclude:: ../examples/Joint_MS_MSMS/Method.dat
   :language: text
   :caption: Method.dat — shared method for this example

The signals were simulated with pure tracers and no naturally
occurring heavy isotopes in the tracer elements to make the example
easy to interpret. The two spectra have different total areas
(36,000 and 360). Those totals are not used to establish a precursor
to product ratio.

1. Load and configure the files
-------------------------------

1. Start IsoCor and choose **Load measurements…**. Select MS.tsv.
2. Select **Add measurements…** and select MSMS.tsv. You can also select
   both files at once in the initial file dialog. Check the dataset list
   (D1 and D2). Selecting a row displays its measurement table, method
   and resolution settings. The File menu offers the same load/add
   operations. Select a row and click **Remove** to remove it from this run.
3. Select **Correction > Load correction settings…** and open Settings.json
   from the example. Alternatively, select ¹³C and ¹⁵N, with 1.0 heavy-isotope
   purity for each, and uncheck **Correct natural abundance** for both.
   The tracer settings are common to the run.
4. Select each dataset and set its resolution mode to **Low**. If the
   methods of your own datasets differ, select each row and choose its
   method with **Method…**. Analyser parameters can be specified in
   each method or in the measurements, as described in :doc:`settings`.
   They take precedence where supplied. A separate derivative table
   can be selected for each dataset if required.
5. Keep **Combine matching samples and metabolites** checked and
   select your output folder. To compare independent corrections
   without combining the data, uncheck this option.

.. figure:: _static/joint_datasets.png
   :alt: Dataset list with nominal MS and MS/MS files, with the MS/MS file selected and the shared tracer settings displayed.
   :width: 100%

   Multi-file correction. The settings of the selected acquisition are
   displayed below the common tracer controls.

2. Check the information provided by the files
----------------------------------------------

Select **Correction > Check measurements**. IsoCor fits the individual
spectra and, if requested, their combination. No files are written.

.. figure:: _static/joint_comparison.png
   :alt: Comparison showing two of six fractions identified by MS, none by MS/MS alone and six by joint correction.
   :width: 100%

   Measurement comparison. Fractions gives the number of determined
   joint precursor isotopologue fractions out of the number of possible
   joint isotopologues.
   Enrichment lists the tracers for which precursor mean enrichment
   can be determined. Max. residual measures agreement with the data.

Here nominal MS determines two of the six precursor isotopologue
fractions (M+0 and M+3). The all-precursor C2 product spectrum alone
determines none of the six joint precursor isotopologue fractions, but
gives the ¹³C isotopologue distribution irrespective of nitrogen
labeling, and the mean ¹³C enrichment. In combination all six joint
isotopologue fractions and both enrichments are determined.

3. Process and interpret the results
------------------------------------

Click **Process** and confirm that matching names refer to the same
material and that the atom numbering agrees. IsoCor saves a new
IsoCor_results folder (or a numbered variant). Open Comparison.tsv
and Results.tsv. The combined precursor quantities have dataset
Combined. Fragment quantities retain the acquisition identifier
(for example fragment/D2/F/...). The six precursor fractions are:

.. list-table::
   :header-rows: 1

   * - ¹³C count
     - ¹⁵N count
     - Fraction
   * - 0
     - 0
     - 0.0278
   * - 0
     - 1
     - 0.0556
   * - 1
     - 0
     - 0.2222
   * - 1
     - 1
     - 0.2778
   * - 2
     - 0
     - 0.1944
   * - 2
     - 1
     - 0.2222

The carbon and nitrogen enrichments are approximately 0.6667 and
0.5556. For example, the fraction with one ¹⁵N is the sum of the
three fractions in the table for which the nitrogen count is 1.

Results for individual and combined measurements are summarized in
Comparison.tsv. The full quantity-level results refer to the selected
correction mode. If joint correction is disabled, they describe the
individual datasets. Samples and metabolites unique to one file are
corrected individually even when joint correction is enabled. Input
copies and acquisition settings are saved for reproducibility
(see :doc:`outputs`).

.. _joint_scales:

How does IsoCor use independently scaled signals?
=================================================

The correction matrix of each acquisition describes how the same
labeling distribution contributes to its measured channels.
Let :math:`x` be the vector of labeling state fractions (nonnegative, summing
to one), :math:`A_g` the correction matrix for group :math:`g`,
:math:`y_g` its measured areas, and :math:`s_g` its unknown positive
signal scale. For noiseless measurements,

.. math::

   y_g = s_g A_g x.

For example, one group may be the intact MS spectrum and another the
product spectrum from a different instrument. The scale may depend
on sample amount, ion yield and instrumental response. Only the
relative responses within each group must be known (or assumed
equal). A common scale within the group cancels on normalization:

.. math::

   p_g = \frac{y_g}{\mathbf{1}^{T}y_g}
       = \frac{A_g x}{\mathbf{1}^{T}A_g x}.

Here :math:`p_g` denotes the vector of measured within-group proportions (normalized peak areas).
This yields a set of linear constraints for each group,

.. math::

   (A_g-p_g\mathbf{1}^{T}A_g)x=0.

Joint correction stacks these constraints across all groups and files,
using labeling states that account for the atoms retained by all
measured fragments. With imperfect experimental data, IsoCor can fit the
within-group proportions by constrained least squares (equal
weight per group in the sum of squared proportion residuals).
The optimization may reach a local optimum. Inspect the residuals
in the comparison and Channels.tsv. In particular, a normalized
residual of 0.02 means that the discrepancy in a channel is 2% of
the total observed area of its group. Channels.tsv also reports
residuals on the original intensity scale.

When the spectra contain complementary information, more linear
isotopic quantities can be determined. For the ideal C2N example,
the MS mass fractions give the sums of isotopologue fractions with
the same nominal mass. The C2 fragment gives the ¹³C isotopologue
distribution irrespective of ¹⁵N labeling. Together, these
measurements determine the six joint precursor isotopologue
fractions. In a different fragment scheme there may
still be unresolved quantities. Additional acquisitions do not
guarantee complete identification. Feasible limits refer to the
fitted spectra and do not quantify uncertainty due to experimental
noise (see :doc:`identifiability` and :ref:`inverse`).

The same procedure can combine datasets from MS/MS with independently
selected precursors or different mass resolutions, for a single
tracer or multiple tracers. For automated joint correction see
:doc:`cli` and :doc:`library_doc`.

MS and MS/MS measurements in the same file
==========================================

You can also combine intact-ion and product measurements within one
method-based measurements file when they share the same method
definition. In Joint_MS_MSMS, open Combined_measurements.tsv instead
of the two separate files. The MS rows have an empty fragment field
and the MS/MS rows name fragment F. The group column separates the
intact-ion and product signals because their total areas are not
comparable. Load the same Settings.json and process the single
file. The six joint precursor isotopologue fractions agree with the separate
MS and MS/MS file correction. In this case the ordinary single-file
results and quality control report are produced.

Joint correction of differently described ions
===============================================

The Joint_different_ion_forms example contains two separate acquisition
folders, Intact and Fragment, each with a matching Method.dat.
The hypothetical precursor in the first acquisition is C2N.
In the second acquisition an additional non-labelable carbon is
present (specified in derivative_formula), but the product F
contains the same two labelable carbon atoms and loses the added
carbon. The two method files share the same molecule_id,
example_X. Both ions describe the same labeling distribution in this simulated
example.

Select Intact/Measurements.tsv and add Fragment/Measurements.tsv.
Check that each file uses its own adjacent Method.dat, then load the
Settings.json from the parent folder. Keep the two isotope tracers
and the low resolution settings, check **Combine matching samples
and metabolites**, and process. The six precursor fractions should
again be determined. Compare with Reference/Comparison.tsv and
Reference/Results.tsv.

This example illustrates how the isotope model can account for
consistent ion definitions that differ in their non-labelable
moieties. It is not a proposed chemical fragmentation pathway.
For real experimental acquisitions, check all the conditions
described in :ref:`joint_consistency` before combining the data.
