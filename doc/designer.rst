MS method designer
******************

Which measurements should I acquire?
=====================================

Suppose you wish to distinguish molecules labeled with one atom of ¹³C
from molecules labeled with one atom of ¹⁵N. Both contribute to M+1 in
nominal MS. Could fragmentation provide the missing information? Would a
higher resolution help? You can explore these questions before measuring
a sample. Open **Correction > MS method designer…**. If the analytical
method is already established and you have measured areas, go directly
to :doc:`own_data`. To edit the database, use :doc:`method_editor`.

A first comparison
==================

1. Describe the ion
-------------------

Select **Load Method.dat…** and choose the file in
``MSMS_selected_precursors/Multiple_13C_15N_low_resolution`` in the
:doc:`examples` collection. Select X. Alternatively, enter X, C2N and
charge 1. Add fragment F with formula C2, charge 1 and retained atoms
C1-2. These small formulas illustrate the calculation. An analyst must
establish the fragmentation pathway experimentally.

.. image:: _static/designer_ion.png
   :alt: Imported precursor X and product F retaining C1 and C2.

Enter the actual ion formula, accounting for protons gained or lost.
Specify any additional non-labelable derivative atoms separately for
the precursor and product. For multiple products use the same numbering
for each precursor atom. Select a row to edit it, then use **Update
selected**. Save results before switching metabolites, as this starts
a new list of acquisitions. The designer imports ion definitions.
Set the analyser parameters for each proposed acquisition separately.

2. Add the acquisitions
-----------------------

In **Acquisitions**, select ¹³C and add ¹⁵N. For this demonstration,
use pure tracers and leave both natural abundance boxes unchecked.
For your experiment use the appropriate :doc:`settings`. The two
tracer rows apply to every candidate. Each candidate describes an
intact ion or one fragment. Choose **Low** at each active stage and
click **Add candidate** after each of the following choices.

* A1. **MS** measures the intact precursor.
* A2. **MS/MS · all precursors** measures F without distinguishing
  which precursor produced it.
* A3. **MS/MS · selected precursors** measures F separately for each
  nominal precursor mass. Leave Q1 limits blank and the independent
  scale option unchecked in this example.

.. image:: _static/designer_acquisitions.png
   :alt: Three acquisitions with the same two tracers and nominal resolution.

Select an acquisition and click **Duplicate** to create a variant.
Select the new row, edit the settings and click **Update selected**.
Only stored rows are evaluated. Removing a candidate renumbers the
rows and clears the combination field.

3. Choose what you want to quantify
------------------------------------

Under **Objectives and simulations**, keep **Joint precursor fractions**
and enter ``1+2`` in the combination field. Click **Evaluate acquisitions**.
The button becomes available once the ion, at least one candidate
acquisition and at least one objective are defined. Hover over the
settings for help, including explanations of the isotopic quantities.
While the calculation runs, inputs are locked and the button becomes **Stop**.
Click it to interrupt the evaluation immediately. The ion definition and
candidate acquisitions are retained, so you can change them and evaluate again.
No measured areas are needed. Read the numerator in **Determined** as the
number of requested isotopic quantities that can be uniquely
determined for all three simulated labeling distributions.

.. image:: _static/designer_options.png
   :alt: Selecting joint fractions and combining the first two acquisitions.

.. image:: _static/designer_results.png
   :alt: Comparison showing two, zero, six and six determined fractions for A1, A2, A3 and A1 plus A2.

For X there are six joint tracer isotopologues, corresponding to
zero, one or two tracer-derived carbon atoms and zero or one
tracer-derived nitrogen atom.

* A1 determines two individual fractions. Only M+0 and M+3 contain a
  single tracer isotopologue. The four measured mass fractions give
  the sums of tracer isotopologue fractions at each nominal mass.
* A2 determines the ¹³C isotopologue distribution irrespective of
  nitrogen labeling. Every carbon count is
  compatible with either nitrogen count, including zero carbon labels.
  None of the six joint precursor isotopologue fractions is determined.
* A3 determines all six. If the precursor has k labels and F has j,
  then j are carbon labels and k minus j are nitrogen labels.
* A1 + A2 also determines all six. For instance, subtract the M+0
  precursor fraction from the fraction of F with zero labels. The
  remainder corresponds to one nitrogen label and no carbon label.
  This subtraction applies to the idealized example.

Now add G with formula CN, charge 1 and retained atoms C1,N1. Repeat
A3 with G. Only two of six fractions are determined. The product can
now contain either label. Resolution, fragmentation and the choice of
measurements all matter.

To compare several products in the same experiment, add a candidate
for each and enter their numbers, e.g. ``3+4``. Separate combinations
with commas. IsoCor allows each acquisition its own signal scale.
Within one selected-precursor acquisition, areas for different Q1
settings are assumed comparable. Check **Independent scale per Q1
spectrum** if each spectrum is normalized separately. This can remove
information on the abundance of the precursors.

What do the other objectives mean?
==================================

* **Nominal precursor fractions** group tracer counts according to their
  nominal mass shift. **Per-tracer distributions** sum over the counts
  of the other tracers. **Mean precursor enrichments** give the fraction
  of accessible positions occupied by each tracer on average.
* **Joint fragment fractions** asks for each combination of tracer counts
  in every defined fragment, including those omitted from an acquisition.
* **Product fractions given precursor** asks how the labels are distributed
  in the product among molecules with a specified precursor composition.
  A conditional fraction requires that precursor to be present.
* To focus on one quantity, copy its exact **Quantity** name from
  **Identifiability**, e.g. ``precursor/13C=1,15N=0``, into the additional
  names field and clear the broader checkboxes. Separate names with
  a vertical bar.

Resolution and isotope interference
====================================

To compare available settings, enter e.g. ``10000,20000,40000,60000``
in the resolution scan field, choose the stage and update the candidate.
A scan from Low uses constant resolving power. To model an Orbitrap or
FT-ICR, select High and specify the analyser and reference m/z first.
**Resolution** gives the outcome at each tested setting. Compare the
identified quantities as well as their number. The lowest satisfactory
setting tested need not be the exact threshold. To use it for an export,
set that resolution on the candidate and evaluate again.

For known rectangular Q1 windows, leave Q1 at Low and enter lower and
upper m/z limits, for example ``37.9:38.1,38.9:39.1`` for X. This replaces
automatic precursor selection. The upper endpoint is excluded. Scan
only the product stage when Q1 limits are explicit. Confirm that the
effective transmission is adequately described by these windows.

In **Measurements**, inspect grouped targets and their isotope identifiers.
The Natural columns indicate single natural isotope substitutions from
the light background that fall in each stage's window. They are a quick
check for possible interference. They do not enumerate mixed substitutions
or establish transmission through both stages simultaneously. The
:doc:`correction matrix <theory>` includes the full isotope distributions.

How reliable is a proposed design?
===================================

Use the selector above the results to inspect each design.
**Identifiability** tests one population with independent 50% labeling
and two different labeling distributions. The latter are drawn from
symmetric Dirichlet distributions with parameters 1 and 2, using the
specified random seed. The same labeling distributions are used across designs.
Every candidate fragment contributes to the common partition of atom
positions. If the state space is too large, compare fewer fragments at
a time. The standard state and matrix limits apply.

.. warning:: A result across three patterns does not establish uniqueness
   for all samples. Independently scaled spectra can yield different
   constraints at other compositions. See :doc:`identifiability`. Validate
   the proposed acquisition using representative standards.

Select **Calculate ranges** to obtain feasible limits for ambiguous
linear quantities using noiseless areas. Blank limits mean no interval
was reported. Conditional ratios have no interval calculation.
For a first precision check try 30 simulations per pattern with a
5% coefficient of variation (CV). IsoCor multiplies each area by an
independent lognormal factor with mean one and the specified CV.
It corrects each simulated dataset. **Robustness** reports the number
of usable estimates, their mean and sample standard deviation (SD),
and the root mean square error (RMSE) relative to the simulated value.
Examine the number
of estimates and failed or partial fits before interpreting these values.
This noise model excludes detection limits, correlated errors, chemical
interference from other compounds and systematic errors in calibration.

To test a missing transition, evaluate the complete candidate first.
Enter its one-based row number in **Omit rows** on the Acquisitions tab.
Separate several numbers with commas. Update the candidate and enable
suggestions. IsoCor tests each omitted row individually against the
remaining channels on the same scale. Clear the resolution scan before
omitting rows because channel numbers can change. Use the exported
tables for a design with omitted rows.

**Suggest complementary acquisitions** compares all candidate pairs.
**Suggestions** lists the additional quantities gained relative to
the starting acquisition. **Find a reduced set** removes one channel
at a time in reverse order when all quantities determined across the
three patterns remain determined. An optional channel budget flags
designs that fit the limit and filters suggestions. A channel corresponds
to one integrated area. A single scan may supply many areas. The search
does not guarantee a minimum or optimize precision. Ranges and noise
results refer to the full design. Recheck a reduced list experimentally.

Saving and using a design
=========================

**Open in correction method editor** transfers a single acquisition for
testing before saving. For a combination open each component separately.
Use **Export report and m/z lists…** for independent Q1 scales or explicit
windows. Export creates a new folder. Open **Report.html** in a browser.
Each A folder contains a method, settings and a blank measurements table.
Fill in sample names and integrated areas, preserve the group column
and load the corresponding settings. A reduced list is numbered by the
position of its design in the comparison, starting at one. Use the
matching reduced tables together. An omitted channel is unmeasured.
Do not enter zero in its place. See :doc:`joint_correction`.

Reproducing the comparison in Python or from the command line
=============================================================

From the examples folder run the following command with a new output
directory. The example also includes G and high-resolution MS.

.. code-block:: console

   isocor-design Design.json -o Comparison

An exported Design.json can be used in the same way. Results.json contains
the numerical results, including the grouped targets at each scan setting.
Isotope masses in saved design plans may be represented as decimal strings
to preserve their precision. Plans containing numerical masses can also be loaded.
In Python the noise CV is a fraction. The GUI expresses it as a percentage.

.. code-block:: python

   import json
   import isocor
   from pathlib import Path

   plan = json.loads(Path("Design.json").read_text())
   plan.update(repeats=30, cv=0.05, seed=42)
   result = isocor.design_method(**plan, output="Precision")
   for row in result["results"]:
       print(row["name"], row["identified"], row["total"])

Use ``isocor.file_io.read_ion("Method.dat", "X")`` to obtain the ion,
fragment and isotope arguments from an existing method. Candidate modes
are ``MS``, ``all`` and ``selected``. Use ``windows=[[37.9, 38.1]]`` for a
specific isolation interval and ``separate=True`` for independent Q1 scales.
