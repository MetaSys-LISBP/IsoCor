Correction parameters
*********************

.. _Isotopic purity and natural abundance of the tracer:

Isotopic tracer(s)
==================

Select the heavy isotope used in the labeling experiment. For multiple
labeling, click **+ Add tracer** and select one tracer for each labeled element, for instance ¹³C
and ¹⁵N. Each tracer has its own purity and an option to correct for
the natural abundance of that element. At present a model represents
one heavy tracer isotope per element. A mixture of different heavy
tracers of the *same* element cannot be treated as independent tracers.

Isotopic purity
---------------

The isotopic purity of the labeled substrate is generally given by the
supplier. If the purity of the ¹³C tracer is 99%, enter 0.01 for ¹²C
and 0.99 for ¹³C. In the case of ¹⁸O or ³⁴S, fill in the fractions
of all the isotopes in the database, including zero-abundance entries.
Their sum must be one. By default, the tracer is assumed to be pure.

The isotope distributions of incorporated tracer atoms depend on this
purity. For example, if a molecule actually contains two atoms
originating from a 99% ¹³C tracer, the probabilities of observing zero,
one and two heavy isotopes at these two positions are 0.0001, 0.0198
and 0.9801, respectively (assuming independent isotope incorporation
at the labeled positions). These contributions enter the correction
matrix.

Natural abundance of the tracer element
---------------------------------------

Naturally occurring isotopes of non-tracer elements and of additional
non-labelable atoms are always corrected. The check box determines
whether the natural abundances of the isotopes of the tracer element
at *labelable sites not originating from the tracer* are also corrected.

For a ¹³C-labeling experiment, with this option checked, a carbon not
derived from the tracer has its natural probability of being ¹³C.
Without the option, it is modeled as ¹²C. Use the option when the
unlabeled positions in the substrate follow natural abundance (e.g.
a mixture of a uniformly labeled substrate and its unlabeled
counterpart). For a substrate containing deliberately depleted
or specified light-isotope positions, the light-isotope model may
be appropriate. Consider the actual isotopic composition of the
substrate and the interpretation of the labeling sought.

The default GUI and Method.dat command-line settings represent an
ideal tracer and no correction of natural abundance of the tracer
element until these options are chosen. Use the corresponding
settings for each tracer in multiple-labeling experiments.

.. _Resolution of the MS analyzer:

Resolution of the MS analyser
=============================

The resolution of the MS analyser determines which isotopic species
can be resolved and thus which contribute to each measured mass
fraction or transition. For example, ¹³C and ¹⁵N
produce mass increments of approximately 1.003355 and 0.997035 Da.
At low resolution their contributions are grouped in the M+1
peak. At high resolution they may be distinguished. For an ion with
charge +2, the separation in m/z is half the difference in mass.

In **Low** mode, IsoCor groups ions according to nominal mass
increments. In **High** mode, the resolving power is used to
construct the correction of exact-mass peaks. Enter the resolving
power specified by the instrument and its reference m/z where
applicable.

.. list-table::
   :header-rows: 1

   * - Model
     - Local resolving power at m/z :math:`m`
   * - Constant
     - :math:`R(m)=R_0`
   * - Orbitrap
     - :math:`R(m)=R_0\sqrt{m_0/m}`
   * - FT-ICR
     - :math:`R(m)=R_0 m_0/m`

Here :math:`R_0` is the specified resolving power and :math:`m_0`
the reference m/z. IsoCor uses a minimum separation of 1.66
times the full width at half maximum (FWHM), i.e.
:math:`1.66 m/R(m)`. This is a pragmatic binary criterion for
interference between isotopic species. It is not a continuous peak
shape model or a calibration of the instrument.

For generated exact-mass channels, intersecting regions around
targets are conservatively combined. Two targets may therefore be
grouped even when their centres differ by more than one such width.
If the extraction or isolation limits are known, supply those
limits explicitly in the measurements. The limits define the
effective channel directly.

In MS/MS, **Precursor (Q1)** and **Product** settings are independent.
A quadrupole isolation window is not necessarily described by the
resolving power of a mass analyser. Use the actual isolation limits
if available. The Q1 model is used only when its resolution
description is appropriate for the acquisition. With complete
transmission, no Q1 setting is necessary.

Resolution given in individual measurement rows specifies the local
resolving power at that peak. Method-specific analyser settings
take precedence over the GUI or command-line defaults. With a
mixture of specified and unspecified settings, supply global
defaults for the remaining rows. For single-tracer MS with resolution specified for a complete cluster,
**From measurements** appears automatically instead of the global
resolution controls.

For a high-resolution example, see :ref:`tutorial_ms_multiple`. The
same visibility rules apply to the correction controls in the Method
editor. A method can supply its own resolution settings. These override
the global controls. Save and load the correction settings using the
**Correction** menu if several datasets were acquired and labeled
under the same conditions. The settings file stores the shared tracer
settings and the resolution controls for the selected acquisition. It
does not save a list of loaded datasets.

.. note:: Choosing High mode cannot reconstruct peaks that were not
          resolved or integrated separately. See :doc:`identifiability`.
