# IsoCor - **Iso**tope **Cor**rection for mass spectrometry labeling experiments

[![PyPI version](https://badge.fury.io/py/IsoCor.svg)](https://badge.fury.io/py/IsoCor) [![Documentation Status](https://readthedocs.org/projects/isocor/badge/?version=latest)](https://isocor.readthedocs.io/) [![License](https://img.shields.io/badge/license-GPLv3-blue.svg)](LICENSE.md)

## What is IsoCor?

**IsoCor is a scientific software dedicated to the correction of mass spectrometry (MS and MS/MS) data for naturally occurring isotopes and isotopic tracer purity.** It calculates isotopologue distributions and mean enrichments of metabolites and their fragments in labeling experiments with one or several isotopic tracers (e.g. <sup>13</sup>C and <sup>15</sup>N).

The information that can be obtained depends on the ions measured, the acquisition channels, and the mass resolution of the analysers. IsoCor determines which isotopic quantities can be estimated from the data.

IsoCor is one of the tools developed at the Toulouse Biotechnology Institute for quantitative studies of metabolism. The code is open source and available under the GPLv3 license.

![IsoCor GUI](doc/_static/isocor_msms.png)

## Key features

- Correction for natural isotopic abundance and tracer isotopic purity.
- MS and MS/MS, with transmission of all precursor masses or selection of specific precursor channels.
- Single and multiple tracer experiments, including elements with more than two isotopes.
- Integrated correction of complementary MS and/or MS/MS datasets of the same metabolite, with independent intensity scales and instrument settings.
- Low- and high-resolution corrections, with distinct precursor and product analyser settings and specialized convolution and exact-mass algorithms without an automatic isotope probability cutoff.
- Account for ion charge, derivatization and the atoms retained in fragments.
- Automatic calculation of theoretical m/z, with generation of measurements templates for MS and MS/MS.
- [MS method designer](doc/designer.rst) for comparing acquisitions, resolution settings, informative channels and sensitivity to measurement errors before collecting data.
- Correction method editor for adding and testing metabolites/fragments, evaluating compatible fraction ranges, and saving verified method definitions.
- Estimation of joint, marginal and conditional isotopic distributions, mean enrichments and identifiability.
- Generation of isotope-count InChI identifiers.
- Standalone, interactive HTML quality control reports, with measured versus reconstructed signals, missing measurements, identifiability, partial corrections and numerical sensitivity.
- Graphical and command-line interfaces and a Python library.

## Quick start

IsoCor requires Python 3.7 or later (Python 3.12+ recommended for new installations). Tk is required for the graphical interface.

To install from PyPI:

``` bash
python -m pip install isocor
```

Then start IsoCor:

``` bash
isocor
```

Load a measurements file and set the correction parameters. For MS and MS/MS experiments, Method.dat describes the analytical method. It can contain several measured ions and their fragment formulas and atom maps. The interface adapts automatically to the loaded measurements.

To combine measurements of the same sample and metabolite, load additional files and check their individual acquisition settings. Verify that the measurements describe the same labeling distribution and that atom mappings are consistent, especially for different ion forms. See the [joint correction tutorial](doc/joint_correction.rst).

After correction, open the HTML quality control report saved with the numerical results to review measurement consistency and isotope-distribution identifiability. See [interpretation of the report](doc/outputs.rst#quality-control-report).

Use `isocorcli --help` for command-line correction, including MS/MS, multiple tracers and theoretical measurements templates. Existing IsoCor v2 files, command-line calls and Python scripts remain compatible.

## Documentation and examples

The documentation is available at [Read the Docs](https://isocor.readthedocs.io/). The [documentation source](doc/index.rst) contains the guide to input files, correction settings, MS and MS/MS tutorials, interpretation of the results, scientific principles and the API. The [Jupyter notebook](https://isocor.readthedocs.io/en/latest/showcase_isocor.html) illustrates the correction algorithms, comparisons with existing tools, and correction of experimental MS and MS/MS data.

The [examples](examples/README.md) cover each acquisition type (intact MS, MS/MS with all precursor masses, MS/MS with selected precursors), with single- and multiple-isotope labeling at different resolutions, as well as joint correction, missing peaks, derivative atoms, explicit isolation/integration windows, and quality control. The collection includes measurements, methods, correction settings and reference results. The example files are included in the installed package and can be copied to a writable folder using **Help → Save example files…** or `isocor-examples .` (no network connection required).

The illustrated documentation guides users through routine correction, preparation of the input files, generation of masses to measure, analytical method development, and interpretation of identified and unresolved fractions. For a first dataset, see the [step-by-step guide to correcting your own data](doc/own_data.rst). Use the [MS method designer](doc/designer.rst) to compare acquisitions and the [Correction method editor](doc/method_editor.rst) to test and save a method.

![Method editor showing the compatible ranges of unresolved isotopologue fractions](doc/_static/editor_ranges.png)

## Developers guide

Contributions are welcome! Work on your own fork, follow PEP8 and make sure all tests pass before opening a pull request.

Install the package in editable mode and run the test suite:

``` bash
python -m pip install -e ".[testing]"
python -m pytest --collect-only -q
python -m pytest -q
```

Build the HTML documentation locally:

``` bash
python -m pip install -r requirements-docs.txt
python -m sphinx -W -b html doc doc/_build/html
```

Open `doc/_build/html/index.html`. When modifying examples, run `python validation/package_examples.py` before rebuilding the documentation or the installation packages to keep both bundled archives synchronized.

All original and extended tests are collected from `isocor/tests/`. The suite includes independent analytical solutions and covers the acquisition models, identifiability, file formats and interfaces. Run it from the source repository; a graphical display is needed for native GUI tests. Run `python validation/benchmark_matrix.py --output timings.csv` to benchmark matrix construction and reuse independently of the inverse correction.

The source code separates chemical definitions, scientific calculations and file management.

- `base.py` defines and validates labeled chemicals and fragment compositions.
- `correctors/` groups the corrector factory, specialized low- and high-resolution single-tracer MS correctors, and the generalized MS/MS and multiple-tracer corrector with its matrix builder.
- `isotope_clusters.py` and `resolution.py` describe isotope mass distributions and instrumental resolution. The inverse calculation and compatible ranges for unresolved isotopic compositions are handled by `least_squares.py`, `composition_fitting.py` and `identifiability.py`.
- `correction_method.py`, `measurements.py` and `datasets.py` define analytical methods, measured channels and sample-level correction, including joint acquisitions. `file_io.py` handles importing and exporting the associated files.
- `ms_method_design.py` evaluates candidate acquisitions, and `qc.py` prepares quality-control reports. The desktop and command-line interfaces are in `ui/`.

Python users may directly construct a corrector with `MetaboliteCorrectorFactory`, or use `correct_records` and `correct_record_datasets` to process tables held in memory. All file-based workflows use the same scientific functions. See the [Python library documentation](doc/library_doc.rst) for examples.

## Bug and feature requests

Please use the [GitHub issue tracker](https://github.com/MetaSys-LISBP/IsoCor/issues).

## How to cite

IsoCor: isotope correction of MS and MS/MS data in single- and multiple-isotope labeling experiments. [Reference to be added when available.]

## Author

Pierre Millard, [millard@insa-toulouse.fr](mailto:millard@insa-toulouse.fr)

Toulouse Biotechnology Institute, Toulouse, France
