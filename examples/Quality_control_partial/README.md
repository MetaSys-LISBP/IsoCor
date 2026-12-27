# Partial correction and invalid samples

This deliberately simple simulated example uses pure <sup>13</sup>C, without
correction of natural carbon abundance, and nominal MS and MS/MS of C<sub>2</sub>.
Fragment F retains C1. MS and the selected M+2 precursor spectrum have
independent signal scales. Load Measurements.tsv and Settings.json in
IsoCor, then process. Open the HTML report and compare Reference/Results.tsv.

- **Consistent**: MS areas [90, 0, 10] imply precursor fractions
  [0.9, 0, 0.1]. The M+2 precursor contains two <sup>13</sup>C tracer
  atoms and necessarily gives an M+1 one-carbon fragment. Both spectra
  agree, so the correction is exact.
- **Partial**: MS areas [100, 0, 0] imply no M+2 precursor, but a signal
  is reported for its M+1 product. The common fit cannot explain that
  spectrum. IsoCor explicitly flags a partial correction and identifies
  the excluded group. The fitted fractions describe the retained MS
  information and should not be used without investigating the inconsistency.
- **Not corrected**: All signals are zero. No fractions can be reported.
  This sample does not prevent the other samples from being processed.

No sample is treated differently on the basis of its name or expected
labeling. The example is not an analytical transition recommendation.
