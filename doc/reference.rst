Reference
********************************************************************************

:file:`base.py`
-----------------------

.. automodule:: isocor.base
   :members:
   :undoc-members:
   :show-inheritance:


:file:`mscorrectors.py`
-----------------------

.. automodule:: isocor.mscorrectors
   :members:
   :undoc-members:
   :show-inheritance:

Method-based interface
----------------------

.. autofunction:: isocor.correct_file

.. autofunction:: isocor.measurements_template

.. autofunction:: isocor.correct_datasets

.. autofunction:: isocor.examples.save_examples

.. autofunction:: isocor.method.run_method

General isotope correction
--------------------------

.. autoclass:: isocor.generalized_corrector.GeneralizedMetaboliteCorrector
   :members:

.. autofunction:: isocor.experiment.ion_mz

JSON and explicit-channel interface
------------------------------------

.. automodule:: isocor.advanced
   :members: load_config, load, read, run, export, save
