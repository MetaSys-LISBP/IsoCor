IsoCor
******

Isotope Correction for mass spectrometry labeling experiments
=============================================================

**IsoCor corrects mass spectrometry (MS) and tandem mass spectrometry
(MS/MS) data for naturally occurring isotopes and for the isotopic
purity of the tracers.** It calculates isotopologue distributions and
mean isotopic enrichments of metabolites and their fragments. It can be
used in labeling experiments with one or several isotopic tracers (e.g.
¹³C and ¹⁵N).

The isotopic information that can be obtained depends on the ions measured,
which atoms of the molecule they contain, and the mass resolution of the
analysers. IsoCor determines which isotopic quantities can be estimated
from the data, and indicates when the data are insufficient to resolve a
distribution. This is useful both for processing labeling data and for
choosing what to measure when developing a new analytical method.

IsoCor is one of the tools developed at the Toulouse Biotechnology
Institute for quantitative studies of metabolism. It is open source
and available under the :doc:`license`.

Key features
------------

* Correction for naturally occurring isotopes of all elements, including
  (optionally) the tracer elements, and for tracer isotopic purity.
* Intact MS and MS/MS with all precursor masses transmitted or specific
  precursor masses selected, in single- and multiple-isotope labeling
  experiments.
* Low- and high-resolution corrections, with independent precursor and
  product analyser settings; support for resolution and isolation windows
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
* Estimation of joint, marginal and conditional isotopic distributions,
  mean enrichments and their identifiability; isotopically resolved InChI
  layers where applicable.
* Graphical and command-line interfaces and a Python library.

Where to start?
---------------

**I have labeling data and want to correct them.** Follow the
:ref:`first_correction` in :doc:`quickstart`. Select the tutorial corresponding
to the data you have received. See :doc:`experiment` if you need to prepare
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

Which correction should I use?
------------------------------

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
     - Joint distributions of precursor and product labels; conditional
       distributions of product labels for a given precursor.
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
   experiment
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
