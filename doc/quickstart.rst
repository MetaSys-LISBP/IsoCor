.. _Quick start:

Quick start
***********

Installation
============

IsoCor is a Python package available on Windows, macOS and Linux. We
recommend installing it in a dedicated Python environment (e.g. Python 3.12).
You do not need to know Python to use the graphical user interface.

If you use Conda, open a terminal (Anaconda Prompt on Windows) and type::

    conda create -n isocor python=3.12 pip tk
    conda activate isocor

For a release available on PyPI, install IsoCor with::

    python -m pip install isocor

To install from the source repository instead, download and extract the
repository, change to the directory containing ``pyproject.toml``, and type::

    python -m pip install .

The graphical interface requires Tk. Type ``python -m tkinter`` to check
that a small Tk window opens. On Linux you may need to install your
distribution's Python Tk package. A Conda environment created as above
includes Tk. For command-line and Python use, Tk is not necessary.

Start IsoCor
============

In the activated environment, type::

    isocor

.. figure:: _static/start.png
   :alt: Empty main window, with a single isotope tracer and low resolution selected.
   :width: 100%

   Main window when IsoCor starts. The controls adapt to the measurements
   loaded. Only the relevant settings are displayed. Hover over a control
   to display its tooltip. Window appearance depends on the operating system.

What files do I need?
=====================

If an analytical platform has sent you a dataset, ask for the following
information (see :doc:`definitions` for the terminology):

* A table of integrated peak areas, with the sample name, metabolite or
  measured ion name, and mass increment or integrated m/z of each peak.
  For MS/MS, also ask for the product ion and whether the precursor was
  selected at a specific mass or all precursor masses were transmitted.
* The elemental formula and charge of each measured precursor ion and, if
  applicable, each product ion, and the correspondence of atoms retained in
  the fragments if several fragments measure different positions.
* The mass resolution of the acquisition and, for selected-precursor
  MS/MS, the isolation settings. If known, ask for the actual m/z limits
  for peak integration and precursor isolation.
* The isotope(s) used in your labeling experiment and their isotopic
  purity (usually given by the supplier of the labeled substrate).

IsoCor reads integrated areas, not raw instrument files. Peak detection and
integration must have been performed before correction. The first two items
are described in :doc:`input_files`. A method file (usually ``Method.dat``)
can be prepared once by the analytical platform and reused for all samples
measured by the same method. The method is independent of the labeling
experiment: the tracer and its purity are selected when performing the
correction. You do not need to list the theoretical isotope masses by hand.

.. tip:: If the method file is not available, see :ref:`build_method` for
   how to create it with the Method editor. If you have an existing
   Metabolites.dat file, select it as your method. There is no need to
   rename or convert it.

.. _first_correction:

Your first correction
=====================

Select **Help > Save example files…** and choose a writable folder. IsoCor
creates a new IsoCor_examples folder containing the examples. Alternatively
:download:`download and extract the example files <_static/IsoCor_examples.zip>`.
See :doc:`examples` for the complete collection. Here we use
``MS/Single_13C_low_resolution``. The ion contains two carbon atoms and
one nitrogen atom. Three measured mass fractions (M+0, M+1 and M+2) were simulated
using 99% ¹³C tracer purity and natural isotopic abundances. The corrected
fractions are known.

1. Click **Load measurements…** (also available from the **File** menu)
   and select ``Measurements.tsv`` in the example folder. The table on
   the left displays the data. IsoCor automatically finds the adjacent
   ``Method.dat`` and indicates that the measurements are MS data.
2. In **Isotopic tracer(s)** select ¹³C. Enter 0.01 for ¹²C and 0.99 for ¹³C,
   and check **Correct natural abundance**. These options concern the
   tracer element. Other elements are corrected automatically.
3. Set **Resolution** to **Low**. As the experiment is MS at nominal mass
   resolution, no precursor selection or instrument model is needed.
   Alternatively, apply all these settings at once using
   **Correction > Load correction settings…** and select ``Settings.json``
   from the example folder.
4. Check the method path below the measurements. If the correct method
   was not found, click **Method…** to select it. Set **Output folder…**
   to a writable folder where you wish to keep the correction results.

.. figure:: _static/isocor_GUI.png
   :alt: Low-resolution single carbon tracer example, before correction.
   :width: 100%

   The first example loaded with the settings used to generate its data.
   The right-hand panel contains one tracer and one low-resolution MS row.

5. Select **Correction > Check measurements**. IsoCor attempts the
   correction and reports its findings without saving results. Correct any
   errors before continuing. A warning about an unresolved distribution
   means that the data do not determine every isotopic fraction. It does
   not necessarily mean that the measurements are erroneous.
6. Click **Process**. The moving bar at the bottom of the window shows
   that IsoCor is working. The counter shows how many items in the current
   step are complete. For example, when correcting one metabolite in
   100 samples, **Correcting 23/100** means that IsoCor has processed
   23 samples. One large molecule may take longer than several small ones.
   The counter can therefore stay unchanged while the bar moves.

   To interrupt a calculation, click **Stop**. IsoCor displays **Stopping…**
   until it reaches a safe point. The correction settings and input files cannot
   be changed while processing. A numerical operation already in progress
   may take some time to finish. A stopped calculation leaves previous
   results intact. Once **Saving…** appears, allow IsoCor to finish writing
   the files. The button then returns to **Process**.

   The same controls apply when checking measurements or generating a
   template from the main window. After a correction, the log summarizes
   the samples, analytes and distributions that could be determined.

.. figure:: _static/correction_complete.png
   :alt: Main correction window with the correction-complete message and output path in the log.
   :width: 100%

   The log at the bottom of the window shows where the results are saved.

7. Select **File > Open results folder** and open ``Measurements_res.tsv``
   in a spreadsheet (tab-separated text). In the column ``quantity``,
   locate the rows ``precursor/13C=0``, ``precursor/13C=1`` and
   ``precursor/13C=2``. Their fractions are 0.1, 0.5 and 0.4. The row
   ``precursor/enrichment/13C`` is 0.65, i.e. 65% of the carbon atoms
   originate from the tracer. Compare with ``Reference/Results.tsv``.

.. note:: The result also contains other quantities, including mean enrichments.
   In multiple-isotope labeling experiments the individual-tracer
   distributions (marginal fractions) and joint distributions may both
   be present. Do not add all rows into a single distribution. See :doc:`outputs`
   to learn which rows to use for each biological question.

8. Open Measurements_QC.html in your browser. Review the measured and
   reconstructed peak signals, missing measurements and identified
   fractions (see :ref:`quality_control_report`).

You can now follow :doc:`own_data` to prepare and correct your own files.
The same workflow is used for MS and MS/MS in single- and
multiple-isotope labeling experiments.
Choose the tutorial corresponding to your acquisition (:doc:`tutorials`).

Menus and main controls
=======================

File
----

.. figure:: _static/file_menu.png
   :alt: File menu containing Load measurements, Close measurements and Open results folder.
   :width: 100%

* **Load measurements…** opens a tab-separated measurements file
  (or several files at once) and checks their structure, names and numeric values. If an invalid file
  is selected, an error is displayed and the previous measurements remain
  loaded. A valid preview is not a guarantee of correct isotope assignments:
  use **Check measurements** with the correct tracer and analyser settings.
* **Add measurements…** adds one or more files without closing the
  current file. When several files are loaded, select a row in the
  dataset list to inspect its data and change its acquisition settings.
  See :ref:`tutorial_joint` for how to combine their information.
* **Close measurements** clears the current data and restores the simple
  MS controls. It preserves correction settings and any explicitly chosen
  database files. When changing to an unrelated method, close the current
  measurements first and reset any explicit file selections if appropriate.
* **Open results folder** opens the current output location.

Databases
---------

.. figure:: _static/databases.png
   :alt: Databases menu with independent selections for method, isotope and optional derivative tables.
   :width: 100%

**Select method…** has the same function as the **Method…** button. It
accepts any tab-separated method file, including an existing Metabolites.dat
or a file with a custom name. It is not necessary to store the method in
IsoCor's personal database folder. **Select isotope table…** and
**Select derivative table (optional)…** independently override the
corresponding files. You only need a derivative table when a named
non-labelable moiety is used. **Show active files…** shows the actual paths.
**Reset file selections** restores automatic discovery. You can open the
isotope or method location from this menu. See :ref:`database_files` for
lookup order.

Correction
----------

.. figure:: _static/isocor_menu.png
   :alt: Correction menu with Method editor, settings, template generation, checking and processing.
   :width: 100%

* **MS method designer…** compares candidate acquisitions before collecting data. See :doc:`designer`.
* **Correction method editor…** opens a separate window to define an ion or
  fragments, generate their expected measurement channels, test the
  correction and visualize compatible fraction ranges. This does not
  change the correction settings or data loaded in the main window.
  See :ref:`build_method` for the complete tutorial.
* **Load correction settings…** / **Save correction settings…** reuse tracer,
  purity and the selected dataset's analyser settings. The files are independent of samples and
  methods. File-specific resolution settings take precedence.
* **Generate measurements template** is a shortcut for batch generation.
  The Method editor also generates and exports these lists. It calculates the theoretical mass
  channels from the method, tracers and resolution. It can generate
  intact MS or all-precursor product data, or selected-precursor transitions.
  See :ref:`tutorial_templates` for two practical examples.
* **Check measurements** tests the current measurements and settings
  before correction. It does not write output files.
* **Process** is equivalent to the main button.

Help
----

The **Help** menu provides links to the IsoCor project and documentation.
**Save example files…** creates a fresh working copy of the bundled example
collection in a folder of your choice. This works offline, does not overwrite
existing copies and does not change the active measurements or settings.
IsoCor checks for a newer version in the background when started. This check
is not necessary for correction, and failure to connect to the Internet does
not prevent use of the software.

.. warning:: Output files with the same base name in a folder can be
   overwritten in single-file correction. Multi-file correction creates a
   new results subfolder each time. Use a separate output folder for different correction
   settings. Never overwrite your original measurements with a template.

Other interfaces
================

The same correction workflows are available from the command line and
Python. Use ``isocorcli`` for single- and multiple-isotope labeling,
MS and MS/MS correction, and theoretical measurements templates
(:doc:`cli`). Use :doc:`library_doc` to call the corrections directly
from Python. Existing single-tracer MS files and Python calls remain supported.
