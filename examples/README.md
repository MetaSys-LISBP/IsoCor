# IsoCor correction examples

The example collection provides complete corrections, with the method,
measurements, relevant reference tables, correction settings and reference
results. To access the examples after installing IsoCor, choose
**Help → Save example files…** in the GUI or run `isocor-examples .`. The examples illustrate different isotope labeling
experiments and acquisitions. They use simulated areas with known labeling
states, including cases in which some fractions cannot be uniquely determined.
The small hypothetical ions (e.g. C<sub>2</sub>N) illustrate isotope counting
and are not proposed analytical transitions.

## How to use the examples

1. Extract the whole example folder. For the joint example use the instructions below. Start IsoCor and click **Load measurements…**
   to open Measurements.tsv.
2. The method beside the measurements is normally selected automatically.
   If a different method has previously been chosen explicitly, close the
   previous data and use **Databases → Reset file selections**; alternatively,
   select the method explicitly using **Method…**. The two fumarate examples
   use Metabolites.dat, which can be used directly as the method.
3. Select **Correction → Load correction settings…** and choose Settings.json
   from the example. It contains the appropriate tracer purity, natural
   abundance options and resolution settings.
4. Choose an output folder, use **Correction → Check measurements**, then
   click **Process**. Compare the fractions with Reference/Results.tsv.

For a complete illustrated walkthrough, see the [IsoCor documentation](https://isocor.readthedocs.io/), in particular *Correct your own dataset*, *Tutorials*, and *Method editor*.

## Examples by acquisition

### MS — intact ions

| Folder in MS/ | What it illustrates |
| --- | --- |
| Single_13C_low_resolution | Nominal MS with <sup>13</sup>C, three tracer fractions. |
| Single_13C_alanine_own_data | Multiple samples, including a sample without tracer incorporation; conversion of a spreadsheet-style peak table to the measurements format. |
| Single_13C_high_resolution | Resolved <sup>13</sup>C targets, same underlying fractions. |
| Multiple_13C_15N_low_resolution_ideal | Two ideal tracers; nominal sums identifiable but individual compositions ambiguous. |
| Multiple_13C_15N_low_resolution | Two impure tracers and natural abundance; nominal sums may also be ambiguous. |
| Multiple_13C_15N_high_resolution | Resolved joint <sup>13</sup>C/<sup>15</sup>N fractions. |
| Multiple_13C_15N_high_resolution_missing_peaks | Missing integrated peaks despite sufficient theoretical resolution. |
| Single_13C_fumarate_low_resolution | Standard single-isotope MS file format. |
| Single_13C_fumarate_high_resolution | Same file format with resolving power provided for the measured cluster. |
| Single_34S_low_resolution | Tracer element with several isotopes; nominal peak increments of two. |

### MS/MS — all precursor masses transmitted

| Folder in MSMS_all_precursors/ | What it illustrates |
| --- | --- |
| Single_13C_low_resolution | Nominal fragment isotope distribution. |
| Single_13C_high_resolution | High-resolution fragment distribution. |
| Single_13C_low_resolution_two_fragments | Two overlapping atom maps (C1,C2 and C2,C3). |
| Multiple_13C_15N_low_resolution | Nominal fragments with two tracers and ambiguous individual species. |
| Multiple_13C_15N_high_resolution | Resolved fragment species, information on retained labels. |

### MS/MS — selected precursor masses

Q1 denotes precursor selection; product denotes fragment measurement.

| Folder in MSMS_selected_precursors/ | What it illustrates |
| --- | --- |
| Single_13C_low_resolution | Low Q1 and low product resolution; precursor/product labeling distributions. |
| Single_13C_high_Q1_low_product | High Q1, low product. |
| Single_13C_low_Q1_high_product | Low Q1, high product. |
| Single_13C_high_Q1_high_product | High Q1, high product. |
| Multiple_13C_15N_low_resolution | Nominal precursor/product transitions distinguish two tracers via atom retention. |
| Multiple_13C_15N_high_Q1_low_product | High Q1 with two tracers, low product resolution. |
| Multiple_13C_15N_high_Q1_high_product | Both stages resolve fine structure. |
| Multiple_13C_15N_alanine_low_Q1_high_product | Protonated alanine, low Q1 and Orbitrap product resolution. |
| Multiple_13C_15N_low_resolution_separate_spectra | Independently normalized precursor spectra; conditional distributions. |
| Multiple_13C_15N_windows_and_response | Explicit precursor isolation and product integration intervals, with calibrated response factors. |
| Single_13C_derivative | Named derivative and non-labelable atoms retained in a fragment. |

### Joint correction of MS and MS/MS

The [Joint_MS_MSMS](Joint_MS_MSMS) folder contains nominal MS and all-precursor MS/MS of C<sub>2</sub>N labeled with <sup>13</sup>C and <sup>15</sup>N. The files have independent scales. Load MS.tsv and add MSMS.tsv, apply Settings.json and check the measurements. The individual spectra determine 2/6 and 0/6 precursor fractions, and together they determine all six. Reference contains the expected results and theoretical fractions. Alternatively, load Combined_measurements.tsv alone to correct the same two independent groups from one file. See the joint correction tutorial in the documentation.

The [Joint_different_ion_forms](Joint_different_ion_forms) example demonstrates two differently described ions with the same labelable population. Load Intact/Measurements.tsv and add Fragment/Measurements.tsv. Check that the corresponding methods are active and load Settings.json from the parent folder. The simulated precursor fractions are fully identified. For real acquisitions the consistency of the molecular labeling populations and atom numbering must be verified before combining them.

### Quality control

The [Quality_control](Quality_control) folder contains a simulated batch of MS measurements with both identified and unresolved fractions, missing peaks and a deliberately inconsistent spectrum. The [reference HTML report](Quality_control/Reference/Quality_control.html) illustrates the different review criteria. The joint example also includes a [reference report](Joint_MS_MSMS/Reference/Quality_control.html) comparing individual and combined fits. The [Quality_control_partial](Quality_control_partial) example explains exact, partial and failed fits in the same batch, including a [reference report](Quality_control_partial/Reference/Quality_control.html).

## File contents

- Measurements.tsv: the data to load into the main correction interface.
- Method.dat (or Metabolites.dat): ion definitions, including fragments and atom maps where applicable.
- Isotopes.dat: reference masses and abundances.
- Derivatives.dat: optional reference formulas for named derivatives.
- Settings.json: reusable GUI correction settings.
- Reference/Results.tsv: expected correction results.
- Reference/Expected_fractions.tsv (where supplied): independently specified tracer fractions for the illustrative population.
- Where provided, Reference/Results.json contains detailed diagnostics,
  Template.tsv is the blank acquisition table, Population.tsv describes
  the simulated isotope compositions and Truth.tsv contains theoretical
  fractions before isotope interferences.

Measurements.tsv (or MS.tsv and MSMS.tsv for the joint example) contains the sample observations. The files in Reference
are available for comparison with the correction results. Bounds in reference
results may require the bounds option in Python/CLI or the Method editor.

## Designing an acquisition

Run `isocor-design Design.json -o Comparison` in this folder to compare MS
and MS/MS for C<sub>2</sub>N labeled with <sup>13</sup>C and <sup>15</sup>N.
Open Comparison/Report.html. The two products retain C1–2 and C1,N1 respectively.
