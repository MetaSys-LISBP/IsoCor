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

The ``base.py`` module describes and validates the chemical system. The
``correctors`` package contains the factory, the specialized single-tracer
MS algorithms and the general MS and MS/MS algorithm. Isotope distributions
and resolving power are implemented in ``isotope_clusters.py`` and
``resolution.py``. The construction of the generalized correction matrix
is in ``correctors/generalized_matrix.py``, while fitting and identifiability
are implemented in ``composition_fitting.py``, ``least_squares.py`` and
``identifiability.py``.

Analytical method definitions and peak assignment are in
``correction_method.py`` and ``measurements.py``. The sample-level functions
in ``datasets.py`` work with records in memory. Reading and exporting files
are handled by ``file_io.py``, and the user interfaces call these same
functions. The MS method designer uses the correction models to evaluate
acquisitions before data are collected.
