.. _Input data:

Input files and databases
*************************

The information required for correction is stored in text files. Two
files describe a method-based experiment:

* **Method.dat** describes what is measured by the analytical method
  (ions, formulas, charges, and fragments).
* The **measurements file** contains the peak areas for each sample.

The isotopes and derivatives databases provide information common to
multiple methods. The tracer and correction settings are specified
when running IsoCor.

.. _method_file:

Method.dat
==========

This is a tab-separated text file with a header. Use one row per
measured ion for MS. For MS/MS, use one row per measured fragment
and give each fragment a name. Several rows can share the same
precursor. For example, the following file describes an alanine
fragment measured in positive mode.

.. literalinclude:: ../examples/MSMS_selected_precursors/Multiple_13C_15N_alanine_low_Q1_high_product/Method.dat
   :language: text

At the same time, you can have other metabolites measured by MS or
MS/MS in the same method. All rows referring to a given precursor
must agree on its properties.

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - Column
     - Description
   * - name
     - Metabolite identifier (or use ``metabolite``). Must match the
       name in the measurements file.
   * - molecule_id
     - Optional common identifier for the labelable molecule when
       different ion forms are described in separate methods. Required
       for joint correction if the precursor formula, charge, derivative
       or InChI differs. See :ref:`joint_consistency`.
   * - formula, charge
     - Formula of the precursor ion, excluding the derivative moiety,
       and signed integer charge (e.g. C3H8NO2 and 1 for protonated alanine).
   * - inchi
     - Optional InChI of the precursor, used to generate isotope-count
       identifiers.
   * - fragment
     - Fragment name for MS/MS. Leave empty (or use MS) for intact MS.
   * - fragment_formula, fragment_charge
     - Formula and signed charge of the product ion, required for each
       fragment.
   * - atoms
     - Comma-separated IDs of retained atoms in the precursor, e.g.
       C2,C3,N1. Required for tracer atoms when combining several
       fragments or datasets when only some atoms of a tracer element
       are retained. For a single fragment corrected alone its formula
       may suffice. Use consistent atom IDs across methods.
   * - fragment_inchi
     - Optional InChI of the product ion.
   * - derivative_formula, fragment_derivative
     - Additional atoms that cannot acquire tracer labeling, in the
       precursor and product respectively.
   * - derivative
     - Optional name from Derivatives.dat used when generating a template.
       In a correction the derivative name may be given in the measurements.
   * - mz, fragment_mz
     - Optional calibrated monoisotopic m/z overrides.
   * - resolution, model, reference
     - Optional resolving power, model (constant, orbitrap, ft-icr) and
       reference m/z of the intact ion or precursor. The aliases
       precursor_resolution, precursor_model and precursor_reference
       are also accepted.
   * - fragment_resolution, fragment_model, fragment_reference
     - Corresponding settings for the product ion.
   * - conditional_fit
     - For several response groups, least_squares (default) or exact.
       See :ref:`independent_groups`.

The tracer(s) do not need to be specified in Method.dat. This allows
the same analytical method to be used with different tracers and
tracer purities.

.. _Formulas:

Declaration of elemental formulas
---------------------------------

Provide the formula of the ion that gives rise to the mass spectrum,
including adducts and protonation or deprotonation. Use element symbols
and integer counts (no parentheses or charge suffix). For example,
the formula of alanine is C3H7NO2. For the [M+H]⁺ ion enter C3H8NO2
with charge +1. IsoCor calculates the monoisotopic m/z (90.054955).
For the product C2H6N⁺ it calculates 44.049476.

The mass is calculated from the lightest isotope in the isotope
database, corrected for the mass of missing or additional electrons,
then divided by the absolute ion charge. You can provide a calibrated
m/z in the method when needed. The reference m/z that defines the
instrument resolving power is a separate acquisition parameter.

.. topic:: About derivatives and other non-labelable atoms

   If some atoms in the measured ion cannot originate from the
   isotopic tracer, specify them in the derivative moiety. This can
   include atoms added by derivatization or an adduct. The metabolite
   formula and derivative formula together describe the measured
   ion. Do not count an atom twice. The isotope distribution of
   derivative atoms always follows natural abundance, including
   atoms of a tracer element.

   For instance, for glutamate derivatized with a reagent containing
   carbon, only the carbons originating from glutamate can contain
   metabolic ¹³C labeling. The carbon brought by the reagent must
   therefore be entered in the derivative formula. With MS/MS,
   specify the part of this moiety retained by each fragment.

For example, consider the simplified ion X with two labelable carbon
atoms, one labelable nitrogen atom and one additional, non-labelable
carbon atom. A fragment F retains carbon C1 and the additional carbon.
The method could be written as follows (the formulas are illustrative):

.. list-table::
   :header-rows: 1

   * - Field
     - Value
   * - name
     - X
   * - formula
     - C2N
   * - charge
     - 1
   * - derivative_formula
     - C
   * - fragment
     - F
   * - fragment_formula
     - C
   * - fragment_charge
     - 1
   * - fragment_derivative
     - C
   * - atoms
     - C1

The complete precursor ion contains three carbons, but at most two
can originate from the carbon tracer. The additional carbon contributes
only its natural abundance. Likewise the fragment contains two carbons,
of which only C1 can originate from the tracer. Incorporating all three
carbons into the precursor formula instead would describe the wrong
tracer labeling problem. These fields are columns of the method file,
with one row for X and F. For named derivatives, the formula of the
precursor derivative is obtained from Derivatives.dat instead. The
fragment derivative must still be defined.

.. _atom_mapping:

Atoms retained in fragments
---------------------------

For a single fragment, the numbers of retained atoms of each tracer
element are sufficient to describe its isotopologue distributions. If several fragments
originate from a three-carbon metabolite, two fragments described
by formula C2 may retain different carbons.

.. literalinclude:: ../examples/MSMS_all_precursors/Single_13C_low_resolution_two_fragments/Method.dat
   :language: text

Here fragment F12 contains carbons 1 and 2, and F23 contains carbons 2
and 3. Both retain carbon 2. Number the atoms within each element
(e.g. C1, C2, N1) consistently across all fragments. Specify all
retained atoms of every tracer element when combining fragments.
The formulas describe all atoms in the ions, whereas the IDs
describe the correspondence of positions.

The method assumes a known, fixed atom map and conservation of the
precursor atoms. If a product forms through several routes involving
different atom maps, its formula alone is insufficient to specify
its labeling. Use fragments with a known map or analyse them separately
when their overlap is unknown.

.. _Measurements file:

Measurements file
=================

This file contains the integrated peak areas (measured mass fractions
in MS, or product/transition areas in MS/MS). It is tab-separated,
with one row for each measured channel in each sample. Use a decimal
point, with no thousands separator.

.. literalinclude:: ../examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Measurements.tsv
   :lines: 1-5
   :language: text

.. list-table::
   :header-rows: 1
   :widths: 33 67

   * - Column
     - Description
   * - sample, metabolite
     - Sample and metabolite identifiers. Use different sample names
       for biological or technical replicates.
   * - derivative
     - Optional derivative name from Derivatives.dat.
   * - fragment
     - The product ion name for MS/MS. Empty or MS for intact MS.
   * - isotopologue
     - Nominal mass increment as an integer, e.g. 0 or 1. For a heavy
       tracer such as ³⁴S the increments are 0, 2, 4, etc.
       In the established single-tracer MS format (see below), the
       index instead denotes the number of tracer-derived atoms associated
       with the target mass fraction.
   * - mz
     - Integrated peak m/z, as an alternative to the integer increment.
       Particularly useful for multiple tracers.
   * - mz_min, mz_max
     - Alternative explicit integration interval in m/z, including
       the lower and excluding the upper bound.
   * - precursor_isotopologue
     - Q1 nominal mass increment, or blank (all) for full transmission.
   * - precursor_mz
     - Alternative selected precursor m/z.
   * - precursor_mz_min, precursor_mz_max
     - Explicit Q1 transmission interval, instead of a precursor index.
   * - area
     - Integrated area or intensity (finite, nonnegative).
   * - group, response
     - Optional common calibration group and positive response factor.
       See :ref:`independent_groups`.
   * - resolution, precursor_resolution
     - Optional local resolving powers for individual product (or MS)
       and precursor peaks.
   * - theoretical_mz, theoretical_precursor_mz, isotopic_inchi,
       precursor_isotopic_inchi
     - Informational columns generated in templates. They need not
       be provided.

Select one channel specification for each measured ion. **Do not
provide both mz and isotopologue for the same ion.** For MS leave
the precursor fields empty. For MS/MS using full precursor
transmission also leave them empty (or write all in
precursor_isotopologue).

Use measured m/z where multiple distinct peaks have the same nominal
mass. IsoCor matches m/z to theoretical tracer targets (default
5 ppm, configurable in the command line and Python). Unidentified
or ambiguous assignments are reported. This is a target-matching
procedure, not raw peak detection. Specify actual integration limits
when a measured peak covers a different region.

A zero area represents a measured zero. An empty area represents
a missing observation and is excluded from the fit. Do not insert
zeros for channels that have not been measured. Each calibrated group
must contain at least one positive measured area.

.. _independent_groups:

Comparable and independently normalized areas
---------------------------------------------

By default, the product peaks measured for one fragment, including
different Q1 settings, form one group. For intact MS, all peaks of
one ion form one group. If several fragments have been measured,
their overall yields may differ, so by default each fragment has
its own scale.

A common group can be specified explicitly when the intensities
are comparable. The optional response factor is a known multiplicative
sensitivity for that measurement. For example, a response of 2 means
that a unit amount gives twice the area of a measurement with response 1.

If each precursor spectrum has been normalized independently to
a sum of one, use a different group for each precursor setting.
Otherwise the relative abundance of precursors would be inferred
incorrectly from these normalized areas. A common group should only
be used if the signals are on a common calibrated scale.

For several independent groups, IsoCor fits one labeling distribution
to the measured within-group proportions. Small measurement errors can prevent exact
agreement, so by default (conditional_fit=least_squares) IsoCor
reports the closest fit and labels it "conditional local least
squares". Check the residuals and acquisition model before
interpreting such a fit (see :doc:`theory`). The method option
conditional_fit=exact rejects data whose proportions cannot be
reproduced to within 10⁻⁷.

A sample that cannot be fitted does not stop the other samples. Its
quantities are empty with the status "not corrected", and the reason is
shown in the messages and the quality control report. An error is raised
only when no sample can be corrected.

.. _templates:

Generation of theoretical measurements files
============================================

The list of tracer targets can be generated from Method.dat, the selected
tracers and the instrument settings. In the GUI open **Correction >
Correction method editor…**, then load or define the method. Select
the acquisition mode (MS, MS/MS with all precursors, or MS/MS with
selected precursors) and the analyser settings. Use **Export m/z list…**
to export the channels for the current metabolite or all metabolites
in the saved method. In the latter case the chosen MS/MS precursor
selection applies to all fragments. Intact MS ions are exported as MS
channels. See :ref:`tutorial_templates` for practical examples.

The template contains empty sample and area fields. Fill in the sample
name and measured areas and copy the channels for each sample. Keep the
method beside the measurements, or select it explicitly.
If a channel is not measured, delete its row or leave its area blank.
Keep measured zeroes. If several theoretical targets are unresolved,
IsoCor lists the nominal index or the integration interval and the
theoretical constituent masses.

The template lists channels of tracer isotopologues with a nonzero
predicted response. It does not list every isotope satellite from
natural abundance or tracer impurities. Additional integrated
channels can be supplied using their appropriate mass intervals.

.. _database_files:

Database files
==============

On first use, IsoCor creates an ``isocordb`` directory in the user's
home directory (e.g. ``C:\Users\<name>\isocordb`` on Windows).
It contains the default tables. You can keep analytical methods
elsewhere, for example in the folder containing the measurements or
in a shared folder containing methods developed by your analytical
platform. The three files are independent.

* **Method.dat** is specific to an analytical method. It defines
  what has been measured, not which tracer was used or which samples
  were analysed. Use a separate file for each method if appropriate.
* **Isotopes.dat** is common to all methods. It defines the isotope
  masses and natural abundances used for correction.
* **Derivatives.dat** is optional. It is only needed if the method or
  measurements refer to named derivative formulas. An inline derivative
  formula can be given in the method instead.

In the GUI you can select each file independently in the **Databases**
menu. An explicitly chosen file takes precedence until the selection
is reset. If there is no explicit selection, IsoCor searches in
the following order:

.. list-table::
   :header-rows: 1

   * - File
     - Automatic search order
   * - Method
     - Measurements folder, then personal isocordb folder.
       Within each folder, Method.dat takes precedence over
       Metabolites.dat or Metabolite.dat.
   * - Isotopes and derivatives
     - Active method folder, then personal isocordb folder,
       then packaged reference tables.

Use **Databases > Show active files…** to see which files will be
used, and **Reset file selections** to return to automatic lookup.
If you work with a method that has a different filename, select it
explicitly using **Select method…** or the main **Method…** button.

For CLI and Python use, see :doc:`cli` and :doc:`library_doc`.
You can select the method explicitly with either interface,
and the reference tables can be placed beside the method.

.. _Isotopes database:

Isotopes.dat
------------

Comma-separated text with columns ``element``, ``mass`` and
``abundance`` (exact isotope mass in Da and fraction of the element).
Isotope masses are read at the precision given in this file.
Abundances for each element must sum to one. The order used for
purity fractions is increasing isotope mass. See the
:download:`default database <../isocor/data/Isotopes.dat>`.

.. _Derivatives database:

Derivatives.dat
---------------

Tab-separated text with the columns ``name`` and ``formula``.
It describes the formula of each named derivative moiety.
See the :download:`default table <../isocor/data/Derivatives.dat>`.
For MS/MS, describe the derivative contribution retained in each
product explicitly.

.. _Metabolites database:

Metabolites.dat
---------------

The simple method format contains ``name``, ``formula``,
``charge`` and optionally ``inchi`` (tab-separated). It is suitable
for intact MS and can be named Method.dat or Metabolites.dat. An
existing metabolite database can be selected as the method without
conversion. The corresponding established single-tracer measurements
format uses sample, metabolite, derivative (which can be empty),
isotopologue and area. Here the isotopologue column identifies the
measured mass fraction associated with each tracer count (consecutive
indices from zero to the number of labelable atoms). It does not
indicate that the measured peak contains only that tracer isotopologue. If the resolution is provided in the measurements, it must be
identical for all peaks of a cluster. The GUI displays **From
measurements** automatically for these data.

See :ref:`tutorial_classic` and the
:download:`default Metabolites.dat <../isocor/data/Metabolites.dat>`.

Practical advice
================

Use a spreadsheet to prepare the files and export them as tab-separated
text (TSV), not Excel workbooks or comma-separated tables. Keep the
column names as specified. The names of metabolites and fragments must
match exactly. The example files can be used as starting points. For
large methods, generate the expected measurements template instead
of writing channels by hand (:ref:`tutorial_templates`). If you want
to verify a new ion or fragment before adding it, use the
:ref:`build_method` tutorial.

For example, the following minimal method and measurements describe a
nominal MS acquisition of a two-carbon ion in a carbon labeling experiment.
The areas are illustrative.

.. code-block:: text

    name    formula    charge
    X       C2N        1

.. code-block:: text

    sample  metabolite  isotopologue  area
    S1      X           0             10248
    S1      X           1             49835
    S1      X           2             39772

Separate the fields with actual tabs when saving the file. Repeat the
three measurements for S2, S3, etc. in the same file. Do not mix
measurements from different ions under the same metabolite name.

Retained atom ranges
====================

An atom map may contain single identifiers and inclusive ranges separated
by commas, for example ``C2-15,C20,N1``. ``C2-C15`` has the same
meaning as ``C2-15``. Indices are one-based within each element of the
precursor. Repeated, overlapping, reversed or out-of-range identifiers
are rejected. This notation is also accepted by the generalized Python
corrector in fragment ``atoms`` definitions, either as text or as a
list of identifiers and ranges. It does not change the mathematical atom
map or the interpretation of the resulting fractions.
