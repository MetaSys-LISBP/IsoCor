Identifiability
***************

What information can we obtain from our measurements?
=====================================================

A measured peak (mass fraction) may contain contributions from
several isotopologues. The fact that a tracer isotopologue is
possible does not mean its fraction can be uniquely determined
after correction. For example, a mass spectrometer may distinguish
¹³C from ¹⁵N, but it does not follow that all possible combinations
of these tracers were actually measured. Conversely, several nominal
precursor/product transitions can together determine isotope counts
that cannot be resolved by either analyser individually.

IsoCor evaluates which quantities are invariant among compositions
compatible with the fitted signals. This evaluation accounts for
the isotope distributions, tracer purity, atom retention, measured
channels and the relative scaling of signals.

Examples
--------

.. list-table::
   :header-rows: 1
   :widths: 37 63

   * - Experiment (tutorial directory)
     - Accessible information
   * - MS/Multiple_13C_15N_low_resolution_ideal
     - Four measured mass fractions for six possible joint precursor
       tracer isotopologues. Only the unlabeled and fully labeled
       fractions can be quantified individually. The two singly
       labeled fractions can be quantified only as a sum.
   * - MS/Multiple_13C_15N_low_resolution
     - With different isotope backgrounds and purities, even
       nominal corrected sums may depend on the unknown composition.
   * - MS/Multiple_13C_15N_high_resolution
     - All six precursor fractions from resolved peaks.
   * - MSMS_all_precursors/Multiple_13C_15N_high_resolution
     - All fragment fractions and the precursor nitrogen enrichment.
       Carbon retained in the unmeasured loss is undetermined.
   * - MSMS_selected_precursors/Multiple_13C_15N_low_resolution
     - All six precursor fractions from nominal precursor/product
       transitions, because the loss contains N but no C.
   * - MSMS_selected_precursors/Multiple_13C_15N_high_Q1_low_product
     - Both precursor and fragment distributions, including
       information on label retention in the fragment.
   * - MSMS_selected_precursors/Multiple_13C_15N_low_resolution_separate_spectra
     - Conditional quantities, with ambiguous unconditional
       composition due to separately normalized Q1 spectra.
   * - MS/Multiple_13C_15N_high_resolution_missing_peaks
     - Incomplete information even with resolved targets, because
       two peak areas are missing.
   * - Joint_MS_MSMS
     - Nominal MS identifies two of six joint precursor fractions, the
       C2 product spectrum alone identifies none, and joint correction
       identifies all six. See :ref:`tutorial_joint`.

These results apply to the given simulated populations and acquisition
models. A different fragment, resolution or grouping can change the
information available.

Interpreting the diagnostics
============================

In the GUI a joint distribution is **complete** if all its count
combinations have identified fractions, **partial** if only some have
identified fractions, and **unresolved** if none have identified
fractions. Summary counts include the precursor and measured products
for each sample/analyte.

For multiple files the measurement comparison reports the number of
identified joint **precursor** fractions and the tracer elements whose
precursor mean enrichment is identified, separately and jointly.
The per-quantity status is more detailed:

* **identified** means the quantity is invariant among compositions
  compatible with the fitted proportions, according to the numerical
  row-space criterion. IsoCor reports its fraction.
* **ambiguous** means the data and model do not determine the quantity
  by that criterion. The fraction field is empty.
* **constraint-limited** means that optional nonnegative bounds
  coincide within numerical tolerance, although the row-space
  criterion does not establish invariance. The coincident bounds
  are provided and the fraction field remains empty.
* **if precursor present** indicates an identifiable conditional
  ratio where the corresponding precursor abundance is positive.
  The conditional distribution does not establish how much of
  that precursor is present. If the denominator vanishes at the
  selected solution, no conditional ratio is returned.

Individual-tracer isotopologue fractions (marginal fractions in the
results) or mean enrichments may be identifiable even when the joint
isotopologue distribution is not.
Use the quantity-level results to determine what information
is available.

Compatible ranges and matrix rank
=================================

The calibrated matrix rank describes the number of independent
linear combinations of state intensities accessible from the
measured channels, if all intensities have a common scale.
The composition rank includes normalization and the fitted
proportions of the independent groups. See :ref:`inverse`.

Before acquiring data, generate a measurement template and use
matrix assessment (the assess option in Python or CLI) to examine
the rank of the proposed design. For example, for C2N at nominal
resolution the matrix has rank four with six columns. High
resolution can increase this to six. Matrix assessment with
blank areas and a nonempty sample name describes the design.
It assumes a common calibrated scale and does not assess independently
normalized spectra. To compare several datasets with
independent scales, supply nonzero measured or simulated areas and
use the measurement check or joint correction (:doc:`joint_correction`).
Missing measurements or
independently normalized signals reduce the information
available from the actual data.

When requested, IsoCor calculates the minimum and maximum values
of a quantity compatible with the fitted measurements and
nonnegative labeling state fractions. For instance, in MSMS_all_precursors/Single_13C_low_resolution the
precursor ¹³C enrichment may be between 0.35 and 0.85. The :ref:`build_method` tutorial shows the graphical representation
of these bounds in the Method editor. Bounds
include limiting compositions at which a group's signal tends
to zero. Bounds of different quantities need not be attainable
simultaneously.

Identifiability and experimental precision
==========================================

Rank and invariance are mathematical properties of the
specified correction model and fitted data. They do not measure
the accuracy of calibration, atom maps or isotope abundances.
A uniquely identifiable fraction can still have high uncertainty
when correction is ill-conditioned or measurements are noisy.
IsoCor does not calculate experimental confidence intervals.

A small residual alone does not establish identifiability.
Inspect residuals, the rank and condition diagnostics, and validate
the acquisition and correction against appropriate standards.
Acquiring additional independent peaks or fragments, selecting
more precursor channels, increasing actual resolving power
or establishing comparable response scales may improve
identifiability. Repeated measurements of identical channels
improve precision but do not by themselves improve structural
identifiability.
