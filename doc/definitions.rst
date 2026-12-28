Definitions
***********

.. _isotopologues:

Isotopologues
=============

Molecular entities that differ only in their isotopic composition
(number of substitutions by each isotope).
For instance, ¹³C¹²CH₄ and ¹³C₂H₄ differ in the number of ¹³C
atoms. ¹³C¹⁴N and ¹²C¹⁵N are isotopologues with particularly close
masses. They can contribute to one peak at insufficient resolution.

Isotopomers
============

Isomers with the same isotope composition that differ in the
positions of isotopic substitution. For example, [1-¹³C]- and
[2-¹³C]-alanine contain the same number of ¹³C atoms. The intact
mass does not distinguish them. Fragments retaining different
carbon positions can provide information about the positions.

.. _tracer isotopologues:

Tracer isotopologues
====================

Tracer isotopologues are defined by the number of atoms derived
from each isotopic tracer. IsoCor estimates their fractions by accounting for naturally
occurring isotopes and, when appropriate, tracer impurities. For a molecule containing :math:`n` labelable atoms
of one tracer element in a single-isotope labeling experiment, there are :math:`n+1` tracer isotopologues.

In a multiple-isotope labeling experiment, both individual-tracer and
joint distributions are useful. For instance, a C2N ion labeled with
¹³C and ¹⁵N has three ¹³C isotopologues (0, 1 or 2 tracer-derived carbon
atoms, irrespective of nitrogen labeling) and two ¹⁵N isotopologues
(0 or 1 tracer-derived nitrogen atom, irrespective of carbon labeling).
There are six joint tracer isotopologues, defined by the (¹³C, ¹⁵N)
counts (0,0), (0,1), (1,0), (1,1), (2,0) and (2,1). In general,
there are :math:`\prod_e (n_e+1)` joint tracer isotopologues, where
:math:`n_e` is the number of labelable atoms of each tracer element.

Tracer isotopologues need not have different nominal masses in a
multiple-isotope labeling experiment. MS/MS may also provide information
on the positions of tracer-derived atoms within a molecule.

.. _isotopic cluster:

Isotopic cluster
================

Group of MS peaks originating from molecular entities with the same
elemental composition but different isotopic compositions. A peak
can contain several isotopologues that are not resolved from one
another. The number and nature of the overlapping isotopic species
depend on the ion formula, the acquisition and the mass resolution.
The peak intensities depend on their abundances.

.. _mass fractions:

Mass fractions
==============

Measured peak areas of the isotopic cluster that contain information
on tracer incorporation, or their relative abundances when normalized
to a common total. They can include contributions from naturally
occurring isotopes and tracer impurities that must be accounted for.
For example, in nominal MS of a ¹³C/¹⁵N labeling experiment both
singly labeled tracer isotopologues contribute to M+1.

Mass fractions are the input of isotope correction, not the corrected
isotopologue fractions. IsoCor accepts integrated peak areas directly,
so normalization before correction is not necessary. Areas must be
comparable within each group of measurements. In MS/MS, the measured
areas can refer to precursor-product transitions rather than individual
peaks of an intact-ion spectrum.

.. _isotopologue distribution:

Isotopologue distribution
==========================

Relative abundances of tracer isotopologues, obtained by correcting
the measured mass fractions. A complete distribution sums to one.
In a multiple-isotope labeling experiment, the joint isotopologue
distribution describes the simultaneous incorporation of all tracers.
An individual-tracer distribution (called marginal in the results)
is obtained by summing over the counts of the other tracers. For
example, the fraction with one tracer-derived carbon is the sum of
the (1,0) and (1,1) joint fractions in the C2N example above.
A conditional product isotopologue distribution describes products formed from precursors with specified tracer counts.
Each distribution has its own normalization and should be interpreted
separately.

.. _resolution:

Mass resolution
===============

The ability to distinguish species with similar mass-to-charge ratios.
Resolving power is conventionally defined by :math:`m/\Delta m`,
with :math:`\Delta m` the width at half maximum at m/z :math:`m`.
See :doc:`settings` for the resolution functions and the separation
criterion used by IsoCor.

Stable isotope and isotope labeling
===================================

Isotopes of an element have the same number of protons but different
numbers of neutrons. Natural carbon contains mostly ¹²C and a small amount
of ¹³C. A substrate enriched in ¹³C can be supplied to a biological system
to trace the carbon incorporated into its metabolites. The heavy isotope
used in this experiment is the **isotopic tracer**. In multiple-isotope
labeling experiments more than one element is labeled (e.g. ¹³C and ¹⁵N).
In IsoCor, each tracer is described by one isotope of one element and a
purity distribution across all the isotopes of that element.

Natural isotopic abundance and isotopic purity
==============================================

The natural abundance of an isotope is its fraction among atoms of the
corresponding element in a naturally occurring sample. The isotopic purity
of a tracer is the fraction of atoms at a tracer-labeled site that actually
contain the intended isotope. A 99% ¹³C tracer contains 99% ¹³C and about
1% ¹²C at the positions intended to be labeled. These are distinct sources
of interference in a measured spectrum. See :doc:`settings`.

Isotopic enrichment
===================

After correction, the mean enrichment of an element is the mean fraction
of its labelable atoms originating from the tracer. For a molecule with two
labelable carbons and tracer fractions 0.1, 0.5 and 0.4 (0, 1 and 2 labels),
the ¹³C enrichment is (0 × 0.1 + 1 × 0.5 + 2 × 0.4)/2 = 0.65. This is a
fraction of atoms, not the fraction of molecules containing any label.
For a fragment the denominator is the number of labelable atoms retained
in that fragment. Enrichments are estimated separately for each tracer.

.. _def_mz:

Mass-to-charge ratio (m/z) and nominal mass
===========================================

A mass spectrometer measures the mass-to-charge ratio of an ion, not its
neutral molecular mass. The elemental formula and signed charge must
therefore describe the actual ion (e.g. [M+H]⁺ or [M−H]⁻). In IsoCor the
baseline m/z is calculated with the lightest isotope in the isotope table
for each element (including additional non-labelable atoms), taking into
account electrons and the magnitude of the charge. The **nominal mass
increment** M+k is the integer increase from this light-isotope mass
resulting from isotopic substitutions. One ¹³C or one ¹⁵N adds nominally
one mass unit, while one ³⁴S in place of ³²S adds two. At charge +2, an
increment of one mass unit shifts m/z by approximately 0.5.

.. _def_msms:

MS, MS/MS, precursor and product ions
=====================================

In **MS**, the mass fractions of an intact ion are measured.
In **tandem MS (MS/MS)**, ions (the **precursor ions**) are transmitted or
selected in a first stage, often called Q1, fragmented, and one or several
**product ions** (also called fragments) are measured. In a triple
quadrupole the latter are selected by Q3. The **complementary loss**
contains the atoms of the precursor not retained in the product. For
example, an illustrative C2N precursor may yield a C2 product: the loss
contains the N atom. IsoCor calculates the precursor mass and product mass
jointly, because the two ions share the retained atoms.

If all precursor masses are transmitted, the measured product distribution
reflects all molecules that generate that product. If an M+1 precursor is
selected, the observed products originate only from ions transmitted in
that channel. Selection of M+1 is not equivalent to selection of exactly
one tracer atom before natural abundance and purity correction.

Atom mapping
============

The correspondence between atoms in the precursor and product. For
example, the two products C1,C2 and C2,C3 of a precursor with three carbon
atoms both retain carbon 2 but differ in their other carbon. This
information is necessary to combine the labels obtained from overlapping
fragments without assuming that labels are distributed randomly across the
molecule. The formula describes the numbers of atoms, whereas the
atom mapping describes which positions are retained. The analyst must know or validate this mapping.

Measurement (acquisition) channel and transition
================================================

A measurement channel describes one integrated signal. An MS channel
can be a nominal mass (M+1), an m/z value associated with a resolved target,
or an explicit m/z interval. A selected-precursor MS/MS **transition**
combines a precursor channel and product channel (e.g. M+2 to M+1). The
integrated area is the sum of the contributions of all isotopic species
transmitted and detected in those channels. See :doc:`input_files`.

Labelable atoms and derivatives
===============================

The atoms considered sites for incorporation of a tracer are the labelable
atoms. Atoms from a reagent used to derivatize a metabolite or from a
non-labelable adduct may also contribute to the measured mass and natural
isotopic background, but not to metabolic tracer incorporation. IsoCor can
represent these atoms separately as a derivative moiety, including the part
retained in a fragment.

Analytical method and measurements
==================================

In IsoCor a **method** is the description of what the analytical method
measures: names, formulas, charges, and (for MS/MS) product ions and their
retained atoms. It is generally stored in Method.dat and reused across
samples and experiments. The **measurements file** provides the sample
names and integrated peak areas for the measured peaks or transitions. Correction
settings describe how to model the tracers, their purity and the acquisition
resolution. The same method may be applied to different isotope labeling
experiments with different settings.

Identifiability
===============

A fraction or enrichment is identifiable if the measured data (with the
specified correction model) determine its value uniquely. If two different
isotopic compositions can reproduce the same measurements, some individual
fractions cannot be determined, but their sum or the mean enrichment may
still be identifiable. Identifiability is not the same as the experimental
precision of a value. See :doc:`identifiability`.

Dataset, joint correction and signal scale
==========================================

A **dataset** is a measurements file describing an acquisition on one
or several samples. The same sample can be measured with different
methods (e.g. intact MS and MS/MS, or two fragment acquisitions).
Joint correction uses complementary measurements of the same sample
and metabolite to estimate a common labeling distribution. It may
recover isotopologue fractions and mean enrichments that cannot be
obtained from either acquisition alone.

A **signal scale** is the proportionality between the amount of an ion
population and its measured intensities in one group of measurements.
For example, fragment spectra can have different yields, or the same
sample can be injected on two different instruments. Relative
intensities within a group are informative, even if the group totals
cannot be compared. See :ref:`joint_scales`.
