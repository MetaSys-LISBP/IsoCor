.. _FAQ:

Frequently asked questions
**************************

Getting started
===============

What does IsoCor correct?
-------------------------

The measured mass fractions contain information on tracer
incorporation, together with contributions from naturally occurring
isotopes and tracer impurities. IsoCor corrects these contributions to
calculate the tracer isotopologue distributions and mean enrichments. It does not
correct for instrument drift, quantify the total concentration of
metabolites, or infer metabolic fluxes. See :doc:`theory`.

What information do I need from the analytical platform?
--------------------------------------------------------

Ask for the peak areas per sample, the integrated nominal mass
increments or m/z, the elemental formula and charge of measured
ions, the precursor selection and product information for MS/MS,
and resolution or isolation windows. For fragmentation, obtain
the identity of the atoms retained in each fragment if several
fragments will be combined. You also need the isotopic purity
of your labeled substrate. The :doc:`quickstart` explains how
to use this information.

Can I load a raw mass spectrometry file or an Excel workbook?
-------------------------------------------------------------

No. IsoCor uses a tab-separated table of integrated peak areas.
Extract the areas with the software appropriate for your instrument,
prepare a measurements table and export it as TSV. See
:ref:`Measurements file`.

What is a method? Is it specific to my labeling experiment?
-----------------------------------------------------------

A method describes the ions and fragments measured by an analytical
procedure, with their elemental formulas, charges and atom maps.
It is stored in a text file usually named Method.dat. One method can
be used to correct data from several labeling experiments: the sample
names and areas are in the measurements file, and the tracer(s),
purity and general correction options are selected when performing
the correction. For a method with ion-specific resolution or
calibration, these settings can also be stored in Method.dat.

Can I reuse an existing Metabolites.dat file?
---------------------------------------------

Yes. Select it as the method. It contains the same information
needed for a simple intact-MS method, and the established single-tracer
MS measurements format is still supported. No conversion or
renaming is required. The name Method.dat is recommended for new
methods, but any filename can be selected explicitly.

Where are my databases? Do they have to be in the same folder?
--------------------------------------------------------------

No. The method is looked up beside the measurements and in the
personal isocordb folder unless explicitly selected. Isotope
and optional derivative tables are looked up independently.
Use Databases > Show active files to see the paths. You may
select the files independently and reset the selections.
See :ref:`database_files`.

Do I need a Derivatives.dat file?
---------------------------------

Only when a derivative name is used. It describes additional
non-labelable atoms, e.g. atoms introduced during chemical
derivatization. You can also specify the additional formula
directly in the method. For an underivatized metabolite without
additional non-labelable moieties there is nothing to specify.
For MS/MS, explicitly describe any derivative atoms retained by the
product (see :ref:`Formulas`).

I have a new method or metabolite. How can I update the database?
-----------------------------------------------------------------

Select Correction > Correction method editor. In the editor, load
your existing method, choose the metabolite to edit or add a new
one. Define the precursor and any product ions, choose the
acquisition and tracer settings, generate a measurement template,
provide test areas and test the correction. Review the corrected
fractions and the Fraction ranges tab to make sure the required
isotopic quantities can be determined. When satisfied, save changes
or append the metabolite. You can also create a new method, or edit
the tab-separated method directly. See :ref:`build_method`.

Where can I find files to try IsoCor?
-------------------------------------

Choose Help > Save example files in the GUI. A complete copy of the
example collection will be saved in the selected folder, even without
an Internet connection. The installed command isocor-examples provides
the same option for command-line users. See :doc:`examples`.

I received a spreadsheet of peak areas. How do I prepare my files?
------------------------------------------------------------------

Use the integrated areas and the ion definitions provided by the
analytical platform. Rearrange the areas into one row per sample,
metabolite and measured mass channel and save the table as a
tab-separated text file. The :doc:`own_data` tutorial goes through
this process, from the original spreadsheet-style table to the
corrected fractions and the report.

Preparing measurements
======================

How do I know if I have MS or MS/MS data?
-----------------------------------------

In MS the mass fractions of an intact ion are measured.
In MS/MS a precursor is fragmented and a product ion is measured.
Ask the analytical platform whether all precursor masses were
transmitted together, or a particular precursor mass (or isolation
window) was selected for each product spectrum. This distinction
determines which measurements and correction settings are needed.
See :doc:`definitions` and :doc:`tutorials`.

Can I put MS and MS/MS acquisitions together in one file?
---------------------------------------------------------

Yes, a method can contain intact ions and fragments. Leave the
fragment field empty (or use MS) for intact measurements, and leave
the precursor selection fields empty if all precursor masses were
transmitted. Use separate fragment names and precursor/product
channel fields for MS/MS. IsoCor detects the applicable controls
from the actual measurement rows.

Do I need to calculate the m/z of all isotopologues myself?
-----------------------------------------------------------

No. IsoCor calculates monoisotopic and theoretical target masses
from the ion formula, charge, isotope table and tracer(s).
Open **Correction > Correction method editor…**, select your method
and use **Export m/z list…** to generate a list of masses or transitions
for one metabolite or the whole saved method. Fill it with the integrated areas
for your samples. See :ref:`tutorial_templates`. The reference m/z
of an Orbitrap or FT-ICR setting is an instrument parameter, not
the calculated monoisotopic m/z of a particular ion.

How do I represent a missing peak?
----------------------------------

For the general method-based format, leave the area blank or omit
the row if it was not measured. Enter zero only if a zero area
was measured. A missing measurement reduces the information available
for correction and can leave some corrected fractions unresolved.
The established single-tracer MS format requires a complete cluster.
Use the method-based format for incomplete clusters.

Why does IsoCor refuse my measurements file?
--------------------------------------------

Check that it is tab-separated and includes the required sample,
metabolite, mass channel and area columns. Check the names against
the method, and verify that areas are finite, nonnegative numbers.
Reference population files and method files are not measurements,
and Excel workbooks cannot be loaded directly. For a newly generated
blank template, enter the sample names and measured areas first.
The error message indicates the problem. See :doc:`input_files`.

How should I specify the mass resolution?
-----------------------------------------

Use Low for nominal mass channels and High for exact-mass peaks
with the actual resolving power of the acquisition. For an Orbitrap,
ask at which reference m/z the manufacturer's resolving power is
specified. If necessary use separate precursor and product settings,
local resolution values in the input file, or measured integration
and Q1 isolation intervals. Do not select a high resolution just
to try to separate isotopologues that were integrated together.
See :doc:`settings`.

Do I have to identify the isotope composition behind each peak?
---------------------------------------------------------------

For method-based measurements, provide the integrated m/z and
the resolving power if the species are resolved. IsoCor calculates
theoretical target masses from the formula, charge and tracers.
For overlapping peaks provide one integrated channel (e.g. a
nominal index or explicit m/z limits). Do not duplicate the area of a peak that contains several
isotopologues.

Correction options
==================

Should I correct the natural abundance of the tracer element?
-------------------------------------------------------------

It depends on the composition of the labeling substrate.
Correct it when unlabeled accessible positions follow natural
abundance. If the other positions follow a light-isotope model,
leave the option unchecked. See :doc:`settings`.

Where do the isotope abundances come from?
------------------------------------------

The isotope table supplied with IsoCor contains standard
isotope masses and abundances based on IUPAC compilations.
It can be adapted to a measured or otherwise specified isotope
distribution when appropriate. For a reference see the
IUPAC technical report https://doi.org/10.1515/pac-2016-0302.
Check that isotope fractions of each element sum to one.

Can I correct several labeled elements at once?
------------------------------------------------

Yes. Select one tracer per element, and its individual purity
and natural-abundance option. The identifiable quantities may
depend on the mass resolution and acquisition type.

What if not every tracer element is present in every metabolite?
----------------------------------------------------------------

In batch correction, tracers of elements not present in the
labelable ion formula are omitted for that metabolite. If none of
the selected tracer elements is present, the metabolite cannot be
corrected for those tracers and IsoCor reports an error. For a test
of a single ion in the Method editor, select only tracer elements
present in that formula.

Understanding the results
=========================

What if a result is empty although there is a measured peak?
------------------------------------------------------------

A measured peak can contain contributions from several isotopic
species. A corrected fraction is empty when the measurements and
correction model do not determine it uniquely. Check whether sums
of isotopologue fractions or mean enrichments can be quantified
and, where available, inspect the compatible ranges. See :doc:`identifiability`.

Why is the mean enrichment of my fragment different from the precursor?
-----------------------------------------------------------------------

A fragment contains only a subset of the precursor atoms. The
mean enrichment is defined relative to the labelable atoms of
that element retained by the ion. If the precursor has three
carbon atoms and a product has two, the two enrichments need not
coincide.

What is the difference between a mass fraction and an isotopologue fraction?
----------------------------------------------------------------------------

Mass fractions are the measured peak areas (or their relative
abundances). A peak can include contributions from several
isotopologues because of natural isotope abundance, tracer impurities
and insufficient mass resolution. Corrected tracer isotopologue fractions
quantify tracer incorporation. For example, a ¹³C-labeled metabolite
may have a measured M+1 peak containing naturally occurring ¹⁵N.
Correction accounts for this contribution. See :doc:`definitions`.

What are joint and individual-tracer isotopologue distributions?
----------------------------------------------------------------

In a ¹³C and ¹⁵N experiment, the fraction of molecules with one
tracer-derived carbon and one tracer-derived nitrogen is a joint tracer
isotopologue fraction. The fraction with one tracer-derived carbon,
irrespective of nitrogen labeling, is a ¹³C isotopologue fraction
(called marginal in the results). These answer different biological
questions. A complete distribution sums to one, so do not sum fractions
from different distributions. See :doc:`outputs`.

What does unresolved or partial mean? Is my correction wrong?
-------------------------------------------------------------

These messages indicate that the measurements do not uniquely
determine all isotope fractions. It is not necessarily a failure
of the correction. As an example, a low-resolution M+1 peak in
a ¹³C/¹⁵N labeling experiment can contain contributions from both
singly labeled tracer isotopologues.
Inspect the individual result quantities: sums or enrichments
may still be determined. The Method editor displays feasible
ranges. These are not experimental confidence intervals.
See :doc:`identifiability`.

How can I speed up correction of a large dataset?
-------------------------------------------------

Load samples acquired with the same method together. IsoCor reuses
correction matrices and other sample-independent calculations whenever
the measured channels and correction settings are the same. You do not
need to change the isotope correction options or split the measurements
into small files to benefit from this.

For non-identifiable quantities, calculating the compatible fraction
ranges may take additional time. Routine single-file GUI correction
does not calculate these optional ranges. When using the command line
or Python interface, request them with ``--bounds`` or ``bounds=True``
only if you need the lower and upper limits. Without bounds, identified
fractions and the basic identifiability diagnostics are still reported.
See :doc:`identifiability`, :doc:`cli` and :doc:`library_doc`.

Why can I obtain product fractions but not precursor fractions?
----------------------------------------------------------------

If all precursor masses are transmitted, a product spectrum
measures isotopes retained in the fragment, but not those in
the atoms lost during fragmentation. Additional product
measurements, precursor selection or intact MS may be required.
See :ref:`tutorial_all`.

Can I correct product spectra that were normalized independently?
-----------------------------------------------------------------

Yes, if the measurements file identifies the independently
scaled spectra using the group column. When only the relative
product intensities in each precursor spectrum are available,
the relative abundances of precursors generally cannot be inferred.
Do not place such spectra in a common calibrated group.
See :ref:`independent_groups`.

Why are the corrected isotopologue fractions very different from the measured mass fractions?
---------------------------------------------------------------------------------------------

Check the chemical formulas, tracer purity, tracer natural-abundance
settings, channel assignments and instrument settings. Incorrect
formula or resolution may result in an inappropriate correction
matrix. Different elements can contribute substantially to the
measured isotope peaks, especially for large derivatized ions.
Review correction residuals and validate your method against
appropriate standards.

What files should I keep after correction?
------------------------------------------

Keep the original measurements, correction settings, results,
log, HTML quality control report and associated copies of the method and relevant reference
databases. Use a separate output folder if repeating the correction
with different settings. The files are described in :doc:`outputs`.

How do I check the quality of my corrected results?
---------------------------------------------------

Open the HTML quality control report saved with the numerical
results. It lists entries with large reconstruction residuals,
blank measurements or numerical sensitivity warnings and shows
which fractions are uniquely identified. You can inspect each
measured peak and compare it with the reconstruction.

A small residual does not prove that the isotope distribution
is fully determined or that the analytical method is correct.
See :ref:`quality_control_report` for suggestions on interpreting
and investigating the report.

Does IsoCor calculate uncertainty?
----------------------------------

IsoCor assesses whether a quantity is mathematically determined by
the measurements under the specified model. Optional feasible
intervals describe ambiguity in the isotope distribution, not
measurement uncertainty. A determined fraction can still have
substantial experimental uncertainty, e.g. owing to noisy signals.
See :doc:`identifiability`.

Technical questions
===================

Can I use IsoCor without the graphical interface?
--------------------------------------------------

Yes. The command-line and Python interfaces can be used to
automate correction, generate channels and calculate feasible
bounds. See :doc:`cli` and :doc:`library_doc`. The original
single-tracer commands and Python factory are maintained.

Does IsoCor require an Internet connection?
-------------------------------------------

No, not after installation. It checks for a newer version in the
background when it starts, without blocking the correction if the
connection is unavailable.

.. _failed_gui:

I cannot start the graphical user interface
-------------------------------------------

Check the Python environment and type python -m tkinter.
If this fails, install Tk in your Python environment.
If the software raises an exception, keep the traceback.
Report the issue through the GitHub issue tracker with the IsoCor
version, operating system, settings and a small reproducible
example of the problem.

I would like to suggest a feature
---------------------------------

Please suggest it via
https://github.com/MetaSys-LISBP/IsoCor/issues.

Joint correction of several datasets
====================================

Can I combine MS and MS/MS data from the same sample?
-----------------------------------------------------

Yes. Load the first file, then use **Add measurements…**. Select
each dataset to check its method and resolution. With matching sample
and metabolite identifiers, IsoCor can correct the data jointly and
compare the information determined by each file and their combination.
See :ref:`tutorial_joint`.

Do the areas in different files need to be on the same scale?
-------------------------------------------------------------

No. IsoCor models their within-group proportions with independent
scales. Do not normalize the areas across files or append them to a
single calibrated group. Within each group, relative ion responses
must still be comparable or known.

Can I combine different adducts or derivatives of a metabolite?
---------------------------------------------------------------

Yes, provided they describe the same labeling distribution and the
same labelable sites. Different ion definitions need the same
``molecule_id`` (Shared molecule ID in the Method editor), matching
metabolite and sample names, and a consistent atom map. A common name
or an ID does not verify chemical equivalence. Carefully review
:ref:`joint_consistency` before combining the measurements.

Can I combine data from different biological samples or labeling experiments?
-----------------------------------------------------------------------------

Only measurements of the same sample and metabolite should be
combined. They must describe the same labeling distribution, with
consistent tracer settings.
Use separate sample names for biological replicates and different
time points, or uncheck **Combine matching samples and metabolites**.
Different tracer experiments generally require separate corrections.

Why do the separate corrections agree poorly with the combined correction?
--------------------------------------------------------------------------

Check the sample identities, ion and fragment definitions, tracer
purities, peak integration, resolution and response factors. Compare
the residuals in the measurement comparison. A joint approximate fit
can be computed even if spectra disagree. A small residual is not
proof that the ion definitions or sample correspondence are correct.

Do I need to generate the mass list again if I change tracer purity?
--------------------------------------------------------------------

No. In the Method editor, changing tracer purity or the natural
abundance correction for a tracer element leaves the template and
peak areas in place. Test the correction again. If you change the
tracer identities, ion composition, fragment or acquisition settings,
generate the list again and verify the corresponding areas.

Why was a sample not corrected while the other samples were processed?
======================================================================

A problem with the measurements of one sample and metabolite need not
prevent correction of the others. IsoCor leaves its corrected values
empty and reports the reason, for example a negative area, duplicated
mass index or a spectrum with zero total signal. Check the original file
and the indicated sample. A blank corrected fraction is not zero.
A malformed file or an invalid method description must be corrected
before processing.

What does a partial correction mean?
====================================

Some independently scaled spectra could not be accounted for together
with the other measurements. IsoCor reports the composition supported
by the remaining spectra and indicates which ones were not used.
Check every involved spectrum, not only the excluded one. This may
indicate an integration problem, an inconsistent method or a numerical
limitation. Try the simulated Quality_control_partial example
(see :doc:`examples`) to see exact, partial and failed corrections in
the same batch. See :ref:`quality_control_report`.

Why are there areas in the Method editor before I enter my measurements?
========================================================================

These are simulated peak areas generated from a simple illustrative
labeling distribution in which each labelable atom has an independent
50% probability of originating from the tracer. They allow you to test what information the method
can determine immediately. You can replace them with your own peak
areas. Exported measurements templates are always blank. Simulated
areas are never exported as measurements.

How can I enter retained atoms in a large fragment?
===================================================

Use inclusive ranges, for example ``C2-15,C20``. This means carbon
atoms 2 to 15 and carbon atom 20 of the precursor. The explicit list
of atom identifiers is also accepted. Use the same numbering convention
for every fragment of a metabolite. See :ref:`atom_mapping`.

Can I compare two fragments before acquiring data?
--------------------------------------------------

Yes. In **Correction > MS method designer…**, define both products
and their retained atoms. Add one candidate acquisition per fragment.
Choose the quantities you need and compare the results. To test the
two products together, enter their candidate numbers, e.g. ``1+2``.
See :doc:`designer` for the worked example and limitations.

Which editor should I use to add a metabolite?
-----------------------------------------------

Use **Correction > Correction method editor…** to test and save a
definition. Use the MS method designer if you are still deciding which
ions to acquire. Routine correction does not require either window.


Why does IsoCor report that a correction matrix or isotope cluster is too large?
================================================================================

The number of possible isotopic species can increase rapidly with molecule
size, the number of tracers and the number of distinct fragment atom mappings.
Selecting every precursor and product mass can also generate many measurements.

IsoCor checks the size of large arrays before allocating them. The diagnostic
indicates the limit reached and, for dense matrices, the number of channels,
isotopic states and approximate size of the matrix. These limits prevent
excessive memory allocations. They do not remove low-probability isotope
species.

First check the ion and derivative formulas, the tracer selection and the
retained atoms. For MS/MS, consider fewer precursor selections or fragments,
or use the MS method designer to find a smaller informative acquisition.
Only separate datasets if independent correction is appropriate for the
biological quantities of interest. Advanced Python users may adjust
``max_states`` and ``max_peaks`` for the generalized corrector within the
other allocation limits.

Why did correction fail for one metabolite or sample?
=====================================================

Read the error in the log and check the indicated input file, row, metabolite
or sample. Common causes are mismatched metabolite names, invalid atom
mappings, missing measurements, non-numeric peak areas or incorrectly
specified resolution and tracer purity. Purities are fractions between 0 and
1 whose sum is 1. Peak areas must be finite and nonnegative. An omitted
measurement is not equivalent to a measured zero.

If the problem persists with a valid method and dataset, retain the input
files and the log (including the software and dependency versions) when
reporting the issue. A quantity that cannot be uniquely determined is not
necessarily a correction failure: its compatible range can still provide
useful information.
