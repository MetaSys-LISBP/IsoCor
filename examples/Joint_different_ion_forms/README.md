# Joint correction of differently described ions

This simulated experiment uses nominal MS of C<sub>2</sub>N and nominal
MS/MS of a hypothetical ion with the same labelable molecule and one
additional non-labelable carbon. F retains both labelable carbons and
does not retain the added carbon. The methods have the same molecule_id,
example_X, and consistent labeling atom identifiers.

1. Load Intact/Measurements.tsv.
2. Add Fragment/Measurements.tsv.
3. Check that each dataset uses its own Method.dat, then load Settings.json
   from this folder. Both acquisitions have nominal resolution.
4. Keep Combine matching samples and metabolites checked, select an output
   folder, and process. Compare Reference/Comparison.tsv and Reference/Results.tsv.

All six joint precursor fractions are determined by combining the
acquisitions, as in Joint_MS_MSMS. The chemical formulas are illustrative.
For real acquisitions, carefully verify the common labeling population,
ion compositions and consistent atom numbering before combining files.
