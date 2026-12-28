IsoCor
******

.. rubric:: Isotope Correction for mass spectrometry labeling experiments

**IsoCor corrects mass spectrometry (MS) and tandem mass spectrometry
(MS/MS) data for naturally occurring isotopes and, when appropriate,
tracer impurities.** It can be used at any mass resolution in single-
and multiple-isotope labeling experiments (e.g. ¹³C and ¹⁵N). It
calculates tracer isotopologue distributions and mean enrichments of
metabolites and their fragments.

The isotopic information obtained depends on the tracers, mass resolution
and, in MS/MS, precursor selection and retained atoms. IsoCor identifies
which isotopologue fractions and mean enrichments can be uniquely
quantified, and can calculate compatible ranges for other quantities.
This helps both to interpret labeling data and to choose what to measure
when developing a new analytical method.

IsoCor is one of the tools developed at the Toulouse Biotechnology
Institute for quantitative studies of metabolism. It is open source
and available under the :doc:`license`.

.. rubric:: Key features

* Correction for naturally occurring isotopes of all elements, including
  (optionally) the tracer elements, and for tracer isotopic purity.
* Intact MS and MS/MS with all precursor masses transmitted or specific
  precursor masses selected, in single- and multiple-isotope labeling
  experiments.
* Low- and high-resolution corrections, with independent precursor and
  product analyser settings, including resolution and isolation windows
  supplied with the measurements.
* Account for ion charge, derivatization, and the atoms retained in measured
  fragments, including overlapping fragments from the same precursor.
* Joint correction of complementary measurements (e.g. MS and MS/MS),
  with independent signal scales and acquisition settings.
* Automatic calculation of theoretical m/z and generation of measurements
  templates.
* MS method designer to compare proposed acquisitions and resolution settings.
* Correction method editor to develop, test and save analytical methods, with graphical
  display of identified fractions and compatible ranges.
* Interactive HTML quality control reports, including fit residuals,
  missing measurements and information that can be uniquely identified.
* Calculation of joint and individual-tracer isotopologue distributions,
  conditional product distributions, mean enrichments and isotopically
  resolved InChIs where applicable.
* Graphical and command-line interfaces and a Python library.

.. rubric:: Where to start?

**I have labeling data and want to correct them.** Follow the
:ref:`first_correction` in :doc:`quickstart`. Select the tutorial corresponding
to the data you have received. See :doc:`input_files` if you need to prepare
input files, :doc:`settings` to choose correction options, and :doc:`outputs`
to read your results. The :doc:`own_data` tutorial illustrates how to
prepare the input files from an analytical-service dataset.

**I want to develop or adapt an analytical method.** Follow the
:ref:`build_method` tutorial. It shows how to describe an ion and its
fragments, generate the expected masses or transitions, test the correction,
evaluate what information can be obtained, and save the validated definition
for routine use. If you have not yet acquired the data, the
:doc:`designer` helps compare candidate fragments, precursor selection
and resolution settings before committing to an acquisition. See also
:ref:`tutorial_templates` and :doc:`identifiability`.

**I want to automate correction.** See :doc:`cli` and :doc:`library_doc`.

.. rubric:: Which correction should I use?

.. list-table::
   :header-rows: 1
   :widths: 28 40 16 16

   * - Acquisition
     - Information potentially accessible
     - One tracer
     - Multiple tracers
   * - MS (intact ion)
     - Isotopologue distributions of the intact ion.
     - :ref:`Single tracer <tutorial_ms_single>`
     - :ref:`Multiple tracers <tutorial_ms_multiple>`
   * - MS/MS, all precursor masses transmitted
     - Distribution of labels retained by each fragment.
     - :ref:`Single tracer <tutorial_all_single>`
     - :ref:`Multiple tracers <tutorial_all_multiple>`
   * - MS/MS, selected precursors
     - Joint precursor and product isotopologue distributions, including
       product distributions conditional on precursor selection.
     - :ref:`Single tracer <tutorial_selected_single>`
     - :ref:`Multiple tracers <tutorial_selected_multiple>`

Several acquisitions of the same sample can also be integrated in a
:ref:`joint correction <tutorial_joint>` to determine additional fractions
and enrichments.

All these acquisition types can be used at low or high resolution. In
selected-precursor MS/MS, precursor and product selection can use different
resolutions. What can be determined depends on the channels actually measured,
not only on the instrument or the number of tracers (see :doc:`identifiability`).

The example collection is included in the installed package. See :doc:`examples`
to save it locally and choose the example corresponding to your acquisition.

.. toctree::
   :maxdepth: 2
   :caption: Using IsoCor

   quickstart
   own_data
   examples
   input_files
   settings
   tutorials
   joint_correction
   method_editor
   designer
   outputs
   cli
   library_doc

.. toctree::
   :maxdepth: 2
   :caption: Principles of isotope correction

   definitions
   theory
   identifiability

.. toctree::
   :maxdepth: 1
   :caption: Further information

   faq
   tests
   cite
   license
