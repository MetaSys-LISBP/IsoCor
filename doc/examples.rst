.. _example_files:

Example datasets
****************

Getting the examples
====================

IsoCor includes the example collection when installed. In the GUI,
select **Help > Save example files…** and choose an existing writable
folder. A new folder named IsoCor_examples will be created inside it
(or IsoCor_examples_2, etc., if a copy already exists). No files in
an existing example folder are replaced.

.. figure:: _static/help_examples.png
   :alt: Help menu with Save example files command
   :width: 100%

   Save a local copy of the complete example collection using the Help menu.

You can also save the complete collection from a terminal::

    isocor-examples .

or from Python:

.. code-block:: python

    from isocor.examples import save_examples
    folder = save_examples(".")
    print(folder)

These options work without Internet access after installation.
Alternatively, :download:`download the example archive <_static/IsoCor_examples.zip>`
and extract it. The source repository contains the same files in
its examples directory.

Each standard example contains Measurements.tsv, Method.dat (or
Metabolites.dat), Settings.json, the relevant isotope and optional
derivative reference tables, and expected results in the Reference
folder. Load the measurements, select the matching method if it is
not found automatically, then use **Correction > Load correction
settings…** to load Settings.json. Follow :ref:`first_correction` to
choose an output folder and process the dataset. For special cases
with more than one file, follow the instructions in the relevant
tutorial. Reference files are for comparison, not for loading as
measurements.

All examples use simulated signals with known or illustrative
labeling distributions. Some minimal formulas (e.g. C2N) are hypothetical ions
designed to clarify the calculations. They do not represent proposed
analytical transitions.

Choose an acquisition
======================

The following folders (relative to the examples directory) cover the
core acquisition combinations. In MS/MS with all precursors, Q1 does
not isolate individual precursor masses.

.. list-table::
   :header-rows: 1
   :widths: 23 19 29 29

   * - Acquisition
     - Resolution
     - One tracer
     - Multiple tracers
   * - MS
     - Low
     - MS/Single_13C_low_resolution
     - MS/Multiple_13C_15N_low_resolution
   * - MS
     - High
     - MS/Single_13C_high_resolution
     - MS/Multiple_13C_15N_high_resolution
   * - MS/MS, all precursors
     - Low product
     - MSMS_all_precursors/Single_13C_low_resolution
     - MSMS_all_precursors/Multiple_13C_15N_low_resolution
   * - MS/MS, all precursors
     - High product
     - MSMS_all_precursors/Single_13C_high_resolution
     - MSMS_all_precursors/Multiple_13C_15N_high_resolution
   * - MS/MS, selected precursors
     - Low Q1, low product
     - MSMS_selected_precursors/Single_13C_low_resolution
     - MSMS_selected_precursors/Multiple_13C_15N_low_resolution
   * - MS/MS, selected precursors
     - High Q1, low product
     - MSMS_selected_precursors/Single_13C_high_Q1_low_product
     - MSMS_selected_precursors/Multiple_13C_15N_high_Q1_low_product
   * - MS/MS, selected precursors
     - Low Q1, high product
     - MSMS_selected_precursors/Single_13C_low_Q1_high_product
     - MSMS_selected_precursors/Multiple_13C_15N_alanine_low_Q1_high_product
   * - MS/MS, selected precursors
     - High Q1, high product
     - MSMS_selected_precursors/Single_13C_high_Q1_high_product
     - MSMS_selected_precursors/Multiple_13C_15N_high_Q1_high_product

The :doc:`tutorials` page gives step-by-step correction options and
interpretation for these situations. For a first MS experiment, the
:doc:`own_data` example shows how to prepare your own input files.
For analysts, the :doc:`method_editor` tutorial describes method
development and generation of theoretical measurement channels.

Other examples
==============

* **Preparing your own dataset**: MS/Single_13C_alanine_own_data
  (analytical-service table, reformatted measurements and multiple samples,
  including a sample without tracer incorporation).
* **Ideal tracers**: MS/Multiple_13C_15N_low_resolution_ideal.
* **Missing peaks**: MS/Multiple_13C_15N_high_resolution_missing_peaks.
* **Tracer element with several isotopes**: MS/Single_34S_low_resolution.
* **Established MS format and variable resolution**:
  MS/Single_13C_fumarate_low_resolution and
  MS/Single_13C_fumarate_high_resolution.
* **Overlapping fragments**:
  MSMS_all_precursors/Single_13C_low_resolution_two_fragments.
* **Independently scaled selected-precursor spectra**:
  MSMS_selected_precursors/Multiple_13C_15N_low_resolution_separate_spectra.
* **Explicit integration and isolation intervals and known response factors**:
  MSMS_selected_precursors/Multiple_13C_15N_windows_and_response.
* **Non-labelable atoms retained in a fragment, named derivative**:
  MSMS_selected_precursors/Single_13C_derivative.
* **MS and MS/MS in one file or in separate files**: Joint_MS_MSMS.
* **Joint correction of differently described ions with explicitly matched
  labelable atoms**: Joint_different_ion_forms.
* **Correction quality control**: Quality_control, with an
  interactive reference HTML report and simulated cases of missing peaks
  and a poor reconstruction.
* **Partial correction and invalid samples**: Quality_control_partial, with
  nominal MS and selected-precursor MS/MS, illustrating a compatible
  fit, an excluded spectrum and a sample with zero total signal.

Refer to the :doc:`tutorials`, :doc:`joint_correction` and :doc:`outputs`
pages to interpret these examples. The README in the example collection
lists the full folder names and file contents.
