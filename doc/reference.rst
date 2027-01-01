Reference
********************************************************************************

Chemical description
====================

.. autoclass:: isocor.base.LabelledChemical
   :members:

.. autofunction:: isocor.ion_mz

Corrector factory
=================

.. autoclass:: isocor.correctors.factory.MetaboliteCorrectorFactory

Specialized MS correction
=========================

.. autoclass:: isocor.base.InterfaceMSCorrector
   :members:

.. autoclass:: isocor.correctors.single_tracer_ms.LowResMetaboliteCorrector
   :members:
   :show-inheritance:

.. autoclass:: isocor.correctors.single_tracer_ms.HighResMetaboliteCorrector
   :members:
   :show-inheritance:

General MS and MS/MS correction
===============================

.. autoclass:: isocor.correctors.generalized.GeneralizedMetaboliteCorrector
   :members:
   :inherited-members:

File-based workflows
====================

.. autofunction:: isocor.correct_file

.. autofunction:: isocor.measurements_template

.. autofunction:: isocor.correct_datasets

.. autofunction:: isocor.examples.save_examples

In-memory workflows
===================

.. autofunction:: isocor.correct_records

.. autofunction:: isocor.correct_record_datasets

MS method design and reports
============================

.. autofunction:: isocor.file_io.read_ion

.. autofunction:: isocor.design_method

.. autofunction:: isocor.export_design

.. autofunction:: isocor.write_qc_report

Source code
===========

The source is organized by responsibility. The public Python functions and
the graphical and command-line interfaces use the same correction models.

* ``base.py``: chemical formulas, isotope databases, tracer definitions and
  validation. ``LabelledChemical.DEFAULT_ISODATA`` provides the defaults for
  direct Python use without reading a database file. The distributed
  ``Isotopes.dat`` contains the same isotope data.
* ``correctors/``: corrector factory, single-tracer MS algorithms,
  generalized MS and MS/MS response matrices, and the shared isotope-count
  state space and composition correction.
* ``numerics/``: isotope-cluster simulation, least-squares fitting,
  composition estimation and identifiability analysis.
* ``acquisition/``: analytical method descriptions, resolution models and
  assignment of measured peaks to theoretical channels.
* ``workflows/``: correction of individual and complementary datasets,
  file-based correction, and tools for editing correction methods and
  designing acquisitions.
* ``file_io.py``: reading, validating and writing tables and reference files.
* ``reports/``: quality-control information and standalone HTML reports.
* ``ui/``: the graphical and command-line interfaces, including common
  graphical widgets.

The numerical models do not rely on the user interfaces or require
measurement files. The file-based and in-memory workflows therefore use
the same correction and identifiability calculations. Sample-independent
response operators and peak assignments can be reused for identical
acquisitions, while the fitting and calculation of compatible ranges
remain specific to each sample.
