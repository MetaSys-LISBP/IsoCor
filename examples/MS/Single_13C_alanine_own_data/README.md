# From an analytical-service table to corrected fractions

Simulated nominal MS of protonated alanine (C3H8NO2, charge +1) with
99% <sup>13</sup>C tracer purity and natural-abundance correction for carbon.

- Analytical_platform.tsv: illustrative wide table that a service might supply. Do **not** load this table as measurements.
- Measurements.tsv: the same data reshaped to one row per peak, sample and metabolite.
- Method.dat: measured ion definition.
- Settings.json: precision and tracer settings for the GUI.
- Reference/Expected_fractions.tsv: known tracer population, used to verify correction.
- Reference/Results.tsv and Results.json: numerical correction results.

Load Measurements.tsv and Settings.json, select a writable output folder
and click Process. For Labeled_1, the four tracer fractions are 0.1, 0.2,
0.3 and 0.4 and mean enrichment is 0.6667; for Labeled_2, the four fractions
are 0.25 and enrichment is 0.5. The control has zero tracer-origin enrichment.
The complete illustrated workflow is in the *Correct your own dataset* guide.
