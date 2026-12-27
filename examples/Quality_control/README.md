# Quality control of simulated MS measurements

This example contains **simulated** single-file MS data for four metabolites in a simultaneous <sup>13</sup>C and <sup>15</sup>N labeling experiment with three samples (one has zero tracer-origin enrichment). High-resolution or nominal acquisition is specified per ion in the method. The tracer purities are 95% for each element, and natural abundance is corrected for both tracer elements.

Four cases illustrate why fit and identifiability should be reviewed separately:

- Alanine has well-reconstructed and identified distributions.
- Nominal Aspartate measurements are well reconstructed but do not identify all joint precursor fractions.
- Glycine in Labeling 2 has two explicitly blank areas, reducing the identifiable information.
- Glutamate in Labeling 2 contains a deliberately inconsistent spectrum to illustrate a fit warning.

From this directory, generate the report and corrected fractions:

```bash
isocor3 Simulated_measurements.tsv -t 13C -t 15N -p 13C=0.05,0.95 -p 15N=0.05,0.95 -n 13C -n 15N --bounds -o corrected.tsv
```

Open corrected_QC.html in your browser. The supplied [reference report](Reference/Quality_control.html) illustrates the expected result and also explains the simulated cases. These data are not experimental validation data.
