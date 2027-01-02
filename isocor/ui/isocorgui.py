import tkinter as tk
from tkinter import ttk
from tkinter import scrolledtext
from tkinter import filedialog
from tkinter import messagebox
from isocor.ui.isocordb import EnvComputing
import logging
import isocor as hr
from pathlib import Path
import re
import webbrowser
import threading
from contextlib import contextmanager
from functools import partial
from copy import copy
from queue import SimpleQueue
from tempfile import TemporaryDirectory
from isocor._progress import begin_save
from isocor.diagnostics import user_error, numeric_input, runtime_versions
from isocor.ui.progress import RunPanel
import urllib.request

from isocor.ui.widgets import (Tooltip, TextHandler, PurityTracerManager,
                               IsotopeControlsMixin, UTF8_TABLE_SUBCRIPS_INT)

class GUIinterface(IsotopeControlsMixin, ttk.Frame):
    """GUI interface for isocor in tk widget"""

    def __init__(self, master=None):
        super().__init__(master)
        self.pack(fill='both',expand=True)
        self.rowconfigure(0,weight=1)
        self.columnconfigure(0,weight=1)
        self.db_files = {}
        self.baseenv = EnvComputing()
        # check the database files exists in the default path,
        # otherwise copy them from the example folder
        self.baseenv.initializeDB()
        # Start with the personal isotope table until a method or override is loaded.
        isotopesfile = Path(self.baseenv.db_path, "Isotopes.dat")
        try:
            self.baseenv.registerIsopotes(isotopesfile)
            self.baseenv.dfIsotopes = self.baseenv.dfIsotopes.sort_values(["element", "mass"])
        except Exception as err:
            messagebox.showerror("Error", err)
            quit()

        self.addSubcriptingName()
        self.cleanListTracer()
        self.log_level = 'INFO'
        self.createWidgets()
        self._thread = None
        self.master.protocol("WM_DELETE_WINDOW", self.progress.request_close)

    def start_process(self, check=False):
        if self._thread is not None or not self.varInputPath.get():
            return
        if len(self.datasets.items)>1:
            return self.datasets.start(check)
        if not self.method_controls.legacy_ms or self.method_controls.extra:
            path=Path(self.varInputPath.get())
            out=Path(self.varOutputPath.get())/(path.stem+"_res.tsv")
            self.method_controls.start(path,self.method_controls.method,out,check=check)
            return
        try:
            work = self.classic_task(check)
        except Exception as exc:
            messagebox.showerror("IsoCor", user_error(exc))
            return
        self.progress.start("Checking" if check else "Correcting", work)

    def process(self, check=False):
        """Synchronous entry for direct callers of the classic MS interface."""
        try:
            self.classic_task(check)()
        except Exception as exc:
            messagebox.showerror("IsoCor", user_error(exc))

    def classic_task(self, check):
        """Read all Tk variables once, before starting the background thread."""
        self.cleanLog()
        env = copy(self.baseenv)
        selected = env.dfIsotopes[env.dfIsotopes['subscriptName']
                                  == self.isotopictracerCBB.get()]['name']
        if selected.empty:
            raise ValueError("Select an isotopic tracer from the isotope database.")
        tracer = selected.values[0]
        try:
            purity = [numeric_input(v.get(), f"{tracer} purity, isotope {i+1}")
                      for i, v in enumerate(self.purityManager.tracer_purity)]
        except ValueError as exc:
            raise ValueError(f"Enter a numerical purity for each isotope. {exc}") from exc
        if any(v < 0 or v > 1 for v in purity) or sum(purity) != 1:
            raise ValueError("Purity values should be within the range [0, 1], and their sum should be 1.")
        high = self.chVarHR.get()
        model = self.formulaEntered.get()
        useformula = not (self.method_controls.product_auto or (high and model == "datafile"))
        resolution, reference = 1, 1
        if high and useformula:
            resolution = numeric_input(self.varMass.get(), "Resolution", positive=True)
            if model in ("orbitrap", "ft-icr"):
                reference = numeric_input(self.varMZ.get(), "Reference m/z", positive=True)
        method = self.method_controls.method
        derivatives = (self.reference_file("Derivatives.dat", method)
                       if self.method_controls.uses_derivatives else None)
        return partial(self.correct_classic, env, check, self.varInputPath.get(),
                       Path(self.varOutputPath.get()), method, derivatives,
                       self.method_controls.isotope_path, tracer, purity,
                       self.chVarNatAbTracer.get(), high, useformula, model,
                       resolution, reference)

    def correct_classic(self, env, check, input_file, output, metabolitesfile,
                        derivativesfile, isotope_path, tracer, tracer_purity,
                        correct_NA_tracer, high, useformula, resolution_formula_code,
                        resolution, mz_of_resolution):
        data_isotopes = env.dictIsotopes
        if derivativesfile:
            env.registerDerivativesDB(derivativesfile)
        env.registerMetabolitesDB(metabolitesfile)
        env.registerDatafile(input_file, useformula)
        fin_base = Path(input_file).stem
        with self.classic_log(None if check else output / (fin_base + ".log")):
            # log general information on the process
            self.logger.info('------------------------------------------------')
            self.logger.info("Checking measurements" if check else "Correction process")
            self.logger.info('------------------------------------------------')
            self.logger.info("   data files")
            self.logger.info("      data file: {}".format(input_file))
            self.logger.info("      derivatives database: {}".format(derivativesfile))
            self.logger.info("      method: {}".format(metabolitesfile))
            self.logger.info("   correction parameters")
            self.logger.info("      isotopic tracer: {}".format(tracer))
            self.logger.info("      correct natural abundance of the tracer element: {}".format(correct_NA_tracer))
            self.logger.info("      isotopic purity of the tracer: {}".format(tracer_purity))
            if not useformula:
                self.logger.info("      mode: resolution from measurements")
            elif high:
                self.logger.info("      mode: high-resolution")
                self.logger.info("         formula code: {}".format(resolution_formula_code))
                if useformula:
                    self.logger.info("         instrument resolution: {}".format(resolution))
                if resolution_formula_code not in ['datafile', 'constant']:
                    self.logger.info("         at mz: {}".format(mz_of_resolution))
            else:
                self.logger.info("      mode: low-resolution")
            self.logger.info("   natural abundance of isotopes")
            self.logger.info("   {}".format(data_isotopes))
            self.logger.info("   IsoCor version: {}".format(hr.__version__))
            self.logger.info("   Calculation environment: %s", runtime_versions())

            from isocor.workflows.single_tracer_ms import correct_classic
            from isocor.reports.quality_control import report_path, save_qc_report
            labels, errors, completed, df, qc_records = correct_classic(
                env, tracer, tracer_purity, correct_NA_tracer, high, useformula,
                resolution_formula_code, resolution, mz_of_resolution,
                self.logger, check=check)

            # save results
            out_file = output.joinpath(fin_base + '_res.tsv')
            if not check:
                begin_save()
                from isocor.file_io import save_sources, staged_outputs
                with staged_outputs(out_file) as staged_file:
                    df.to_csv(str(staged_file), sep='\t')
                    sources = {"Method.dat": metabolitesfile.read_bytes(),
                               "Isotopes.dat": isotope_path.read_bytes()}
                    if derivativesfile:
                        sources["Derivatives.dat"] = derivativesfile.read_bytes()
                    save_sources(staged_file, sources)
                    path = save_qc_report(report_path(staged_file), qc_records, settings=dict(
                        measurements=Path(input_file).name, method=Path(metabolitesfile).name,
                        version=hr.__version__, environment=runtime_versions(),
                        tracer=tracer, tracer_purity=tracer_purity, correct_natural_abundance=correct_NA_tracer,
                        resolution="from measurements" if not useformula else resolution if high else "nominal",
                        resolution_model=resolution_formula_code if high and useformula else None,
                        reference_mz=mz_of_resolution if high and useformula else None))
                if path:
                    self.logger.info("Quality control report: %s", output / path.name)
                else:
                    self.logger.warning("Quality control report could not be saved.")

            # summary results for logs
            self.logger.info('------------------------------------------------')
            self.logger.info("Correction process summary")
            self.logger.info('------------------------------------------------')
            self.logger.info("   number of samples: {}".format(len(env.getSamplesList())))
            if useformula:
                self.logger.info("   number of (metabolite, derivative): {}".format(len(labels)))
            else:
                self.logger.info("   number of (metabolite, derivative, resolution): {}".format(len(labels)))
            nb_errors = len(errors['labels']) + len(errors['measurements'])
            self.logger.info("   errors: {}".format(nb_errors))
            if nb_errors:
                self.logger.info("      {} errors during construction of (metabolite, derivative) correctors".format(
                    len(errors['labels'])))
                self.logger.info("      {} errors during correction of measurements".format(len(errors['measurements'])))
                self.logger.info("      detailed information on errors are provided above.")

            self.logger.info("%s   ·   Samples %d   ·   Metabolites %d",
                             "Check complete" if check else "Correction complete",
                             len(env.getSamplesList()),len({label[0] for label in labels}))
            (self.logger.warning if nb_errors else self.logger.info)(
                "%d distributions %s   ·   %d failed",completed,"checked" if check else "corrected",len(errors['measurements']))
            self.logger.info("No files written." if check else "Results saved in "+str(out_file))

    @contextmanager
    def classic_log(self, destination):
        """Publish the log only after the run has finished and closed its file."""
        if destination is None:
            yield
            return
        with TemporaryDirectory(dir=destination.parent) as tmp:
            log_file = Path(tmp) / destination.name
            handler = logging.FileHandler(log_file, mode="w")
            handler.setLevel(self.log_level)
            handler.setFormatter(logging.Formatter(
                '%(asctime)s - %(name)s - %(levelname)s - %(message)s', "%Y-%m-%d %H:%M:%S"))
            self.logger.addHandler(handler)
            try:
                yield
            finally:
                self.logger.removeHandler(handler)
                handler.close()
            log_file.replace(destination)

    def cleanLog(self):
        self.scroll_handler.pending = SimpleQueue()
        self.logstream.config(state="normal")
        self.logstream.delete(1.0, tk.END)
        self.logstream.config(state="disabled")

    def cleanData(self):
        self.datatext.config(state="normal")
        self.datatext.delete(1.0, tk.END)
        self.datatext.config(state="disabled")

    def loadData(self, append=False):
        """Open measurements only after background corrections have finished."""
        if self._thread is not None:
            messagebox.showinfo("IsoCor", "Please wait for the correction to finish.")
            return
        name = filedialog.askopenfilenames(
            filetypes=(("Measurements", "*.tsv"), ("All files", "*.*")),
            title="Load measurements")
        if name:
            try:
                self.datasets.load(name,append)
            except Exception as exc:
                messagebox.showerror("Cannot load measurements", user_error(exc))

    def design_method(self):
        """Compare candidate acquisitions independently of routine correction."""
        from isocor.ui.designer import Designer
        return Designer(self)

    def edit_method(self):
        """Open a method editor with a copy of the active correction settings."""
        from isocor.ui.method_editor import MethodEditor
        try:
            return MethodEditor(self, self.method_controls.snapshot())
        except Exception as exc:
            messagebox.showerror("Method editor", user_error(exc))

    def resolve_method(self, path):
        """Honor the selected method or locate one relative to the measurements."""
        from isocor.ui.input_files import locate_method
        return self.db_files.get("Method.dat") or locate_method(path, self.baseenv.default_db)

    def show_method(self, path):
        """Show the active method path, including the filename when the path is long."""
        self.method_path.set(str(path.resolve()))
        self.after_idle(lambda: self.databaseEntry.xview_moveto(1))

    def open_measurements(self, name):
        self.datasets.load([name])

    def _display_measurements(self, name):
        """Validate the new measurements before replacing the preview and enabling correction."""
        from isocor.ui.input_files import validate
        name = Path(name)
        validate(name, self.resolve_method(name))
        text = name.read_text(encoding="utf-8-sig")
        self.method_controls.configure(name)
        self.cleanLog()
        self.cleanData()
        self.winfo_toplevel().geometry("")
        self.processButon.configure(state="normal")
        self.varInputPath.set(name)
        self.varOutputPath.set(Path(name).parent)
        self.after_idle(lambda:self.inputDataEntry.xview_moveto(1))
        self.datatext.configure(state='normal')
        self.datatext.insert(tk.INSERT, text)
        self.datatext.configure(state='disabled')

    def close_measurements(self):
        """Clear loaded data and acquisition-specific controls while preserving explicit database choices."""
        if self._thread:
            return
        if self.datasets.implicit_isotope:
            self.db_files.pop("Isotopes.dat",None)
            self.datasets.implicit_isotope = False
        self.datasets.items.clear()
        self.datasets.active = None
        self.datasets.redraw()
        self.varInputPath.set("")
        self.cleanData()
        self.cleanLog()
        controls = self.method_controls
        controls.table.delete(*controls.table.get_children())
        controls.preview.grid_remove()
        self.datatext.grid()
        controls.q.grid_remove()
        controls.selected = False
        controls.product_auto = controls.q_auto = controls.legacy_ms = controls.uses_derivatives = False
        controls.ion.title.configure(text="MS ion")
        controls.ion.auto = controls.q.auto = ""
        self.processButon.configure(state="disabled")
        self.select_database_files_after_close()
        controls.refresh()

    def select_database_files_after_close(self):
        """Restore automatic reference lookup for an empty measurement window."""
        method = self.resolve_method(Path(self.varDatabasePath.get())/"unused")
        self.method_controls.sync_isotopes(method)
        self.method_controls.method = method
        self.method_controls.selected = False
        self.show_method(method)

    def outputDir(self):
        "gui output path"
        if self._thread is not None:
            return
        path = filedialog.askdirectory()
        if path:
            self.varOutputPath.set(path)

    def select_database(self, kind=None):
        """Update one reference file or reset selections, checking compatibility with current measurements."""
        from isocor.ui.input_files import method_ions, validate
        if self._thread:
            return
        previous = self.db_files
        files = dict(previous) if kind else {}
        try:
            if kind:
                name = filedialog.askopenfilename(title="Select method" if kind=="Method.dat" else "Choose " + kind, filetypes=[("Database", "*.dat"), ("All files", "*.*")])
                if not name:
                    return
                path = Path(name)
                if kind == "Method.dat":
                    method_ions(path)
                else:
                    tmp = EnvComputing()
                    {"Isotopes.dat":tmp.registerIsopotes,
                     "Derivatives.dat":tmp.registerDerivativesDB}[kind](path)
                files[kind] = path
            self.db_files = files
            current = self.varInputPath.get()
            if current:
                validate(current, self.resolve_method(current))
                self.method_controls.configure(current)
            else:
                self.select_database_files_after_close()
            if self.datasets.items:
                self.datasets.capture()
                if kind in (None,"Isotopes.dat"):
                    self.datasets.implicit_isotope = not kind and len(self.datasets.items)>1
                    if len(self.datasets.items)>1:
                        for d in self.datasets.items:
                            d["files"]["Isotopes.dat"] = self.method_controls.isotope_path
                        self.db_files["Isotopes.dat"] = self.method_controls.isotope_path
            self.logger.info("Selected database files:\n%s", self.method_controls.database_paths())
        except Exception as exc:
            self.db_files = previous
            messagebox.showerror("Cannot select database", user_error(exc))
            return False

    def enableHR(self):
        self.method_controls.refresh()

    def updateLogLevel(self):
        if self.chVarVerboseLog.get():
            self.log_level = "DEBUG"
        else:
            self.log_level = "INFO"
        self.logger.setLevel(self.log_level)

    def enablePurity(self):
        pass

    def update_DBpath(self):
        self.baseenv.db_path = Path(self.varDatabasePath.get())

    def createWidgets(self):
        content = ttk.Frame(self, padding=(3, 3, 12, 12))
        self.classic = content
        self.adaptive = None
        dataFrame = ttk.Frame(content, padding=(3, 3, 12, 12))
        optionFrame = ttk.Frame(content, padding=(3, 3, 12, 12))

        self.chVarVerboseLog = tk.IntVar()
        self.chVarPurityTracer = tk.IntVar()
        footer = ttk.Frame(content)
        footer.grid(row=3, column=0, columnspan=2, sticky="ew")
        footer.columnconfigure(1, weight=1)
        self.progress = RunPanel(footer, self)
        self.progress.grid(row=0, column=1, sticky="ew")
        self.progress.grid_remove()
        self.chVerboseLog = ttk.Checkbutton(
            footer, text="Verbose logs", variable=self.chVarVerboseLog, command=self.updateLogLevel)
        style=ttk.Style(self)
        from tkinter.font import nametofont
        self.processfont=nametofont('TkDefaultFont').copy()
        self.processfont.configure(weight='bold')
        style.configure('Run.TButton',font=self.processfont,padding=(4,6))
        self.processButon = ttk.Button(
            content, text="Process",style="Run.TButton", command=self.start_process)
        self.varInputPath = tk.StringVar()
        self.varOutputPath = tk.StringVar()
        self.varOutputPath.set(self.baseenv.home)
        self.varDatabasePath = tk.StringVar()
        self.varDatabasePath.set(self.baseenv.default_db)
        self.inputDataEntry = ttk.Entry(
            dataFrame, textvariable=self.varInputPath, state='readonly')
        self.loadbutton = ttk.Button(
            dataFrame, text="Load measurements…", command=self.loadData)
        self.outputDataEntry = ttk.Entry(
            dataFrame, textvariable=self.varOutputPath, state='readonly')
        self.outputPathSubmit = ttk.Button(
            dataFrame, text=" Output folder… ", command=self.outputDir)
        self.method_path = tk.StringVar(self)
        self.databaseEntry = ttk.Entry(
            dataFrame, textvariable=self.method_path, state='readonly')
        self.databasePathSubmit = ttk.Button(
            dataFrame, text="Method…", command=lambda:self.select_database("Method.dat"))
        scrolH = 9
        self.datatext = scrolledtext.ScrolledText(
            dataFrame, width=40, height=scrolH, wrap=tk.WORD)
        self.datatext.configure(state='disable')
        self.logstream = scrolledtext.ScrolledText(
            content, height=5, width=50, wrap=tk.WORD, state="disabled")

        self.logstream.tag_configure("ERROR",foreground="#b02626")
        self.logstream.tag_configure("WARNING",foreground="#8d5100")
        content.columnconfigure(0,weight=1)
        content.rowconfigure(0,weight=1)
        dataFrame.columnconfigure(0,weight=1)
        content.grid(column=0, row=0, sticky='NSWE')
        dataFrame.grid(column=0, row=0, sticky='NSWE')
        optionFrame.grid(column=1, row=0, sticky='NSW')
        for i,entry,button in [(0,self.inputDataEntry,self.loadbutton),(3,self.outputDataEntry,self.outputPathSubmit),(4,self.databaseEntry,self.databasePathSubmit)]:
            entry.grid(row=i,column=0,columnspan=1 if i==0 else 2,sticky='ew',pady=2)
            button.configure(width=21)
            button.grid(row=i,column=1 if i==0 else 2,sticky="ew",pady=2,padx=(5,0))
            Tooltip(entry,text=entry.get)
        self.datatext.grid(row=2,column=0,columnspan=3,sticky="nsew")
        self.processButon.grid(column=0, row=1, columnspan=2, sticky='NWE')
        self.logstream.grid(column=0, row=2, columnspan=2, sticky='NWE')
        self.chVerboseLog.grid(column=0, row=0, sticky='NW')
        ttk.Label(footer,text="Hover over a setting for help",foreground="#515960").grid(column=2,row=0,sticky="e")

        # create tooltip helpers
        Tooltip(self.chVerboseLog, text="Useful in case of trouble. Join it to the issue on github.")
        Tooltip(self.databasePathSubmit, text="Select a method file anywhere. Existing Metabolites.dat files are accepted. See Databases for isotope and optional derivative tables.")

        # create texthandler and formatter to display logs
        self.scroll_handler = TextHandler(self.logstream)
        formatter = logging.Formatter(
            '%(levelname)s - %(message)s')
        self.scroll_handler.setFormatter(formatter)

        # create logger (should be root to catch 'mscorrectors' logger)
        self.logger = logging.getLogger()
        self.updateLogLevel()

        # add the text handler to logger
        self.logger.addHandler(self.scroll_handler)
        from isocor.ui.method_controls import MethodControls
        self.method_controls = MethodControls(self,optionFrame)
        from isocor.ui.datasets import DatasetPanel
        self.datasets = DatasetPanel(self,dataFrame)

        # Keep the original layout on large screens. On small screens, let
        # the file-name fields and buttons request only the space they need.
        self.update_idletasks()
        available = (
            self.winfo_screenwidth()
            - self.method_controls.res.winfo_reqwidth()
            - 100
        )
        def file_controls_width():
            return (
                self.inputDataEntry.winfo_reqwidth()
                + self.loadbutton.winfo_reqwidth()
                + max(w.winfo_reqwidth() for w in (
                    self.datasets.add,
                    self.outputPathSubmit,
                    self.databasePathSubmit
                ))
                + 25
            )
        if file_controls_width() > available:
            for entry in (
                self.inputDataEntry,
                self.outputDataEntry,
                self.databaseEntry
            ):
                entry.configure(width=8)
            for button in (
                self.loadbutton,
                self.outputPathSubmit,
                self.databasePathSubmit
            ):
                button.configure(width=0)
            self.update_idletasks()
            if file_controls_width() > available:
                self.loadbutton.configure(text="Load meas.…")
                self.datasets.add.configure(text="Add meas.…")

        self.select_database_files_after_close()
        self.processButon.configure(state="disabled")


def openDoc():
    webbrowser.open_new(r"https://isocor.readthedocs.io/en/latest/")


def openGit():
    webbrowser.open_new(r"https://github.com/MetaSys-LISBP/IsoCor/")


def checkupdateto():
    """Compare local and distant IsoCor version."""
    try:
        # Get the distant __init__.py and read its version as it done in setup.py
        response = urllib.request.urlopen("https://github.com/MetaSys-LISBP/IsoCor/raw/master/isocor/__init__.py", timeout=3)
        data = response.read()
        txt = data.decode('utf-8').rstrip()
        lastversion = re.findall(r"^__version__ = ['\"]([^'\"]*)['\"]", txt, re.M)[0]
        def version_tuple(value):
            return tuple(map(int, re.fullmatch(r"(\d+)\.(\d+)\.(\d+)", value).groups()))
        if version_tuple(lastversion) > version_tuple(hr.__version__):
            messagebox.showwarning('Version {} available'.format(lastversion),
                                   'You can update IsoCor with:\n"pip install --upgrade isocor"\nCheck the documentation for more information.')
    except:
        pass  # silently ignore everything that just happened


def save_example_files():
    """Copy the bundled examples to a location selected by the user."""
    from isocor.examples import save_examples
    directory = filedialog.askdirectory(title="Choose where to save the example files")
    if not directory:
        return
    try:
        destination = save_examples(directory)
    except Exception as exc:
        messagebox.showerror("IsoCor", f"Could not save example files: {exc}")
        return
    messagebox.showinfo("IsoCor example files",
                        f"Example files saved in:\n{destination}\n\n"
                        "Open README.md to choose an example. "
                        "Use Load measurements… to open its measurements.")



def start_gui():
    root = tk.Tk()
    # The experiment panel changes size when different ions are selected.
    # Let the window adapt to different screen sizes and tracer counts.
    root.resizable(width=True, height=True)
    # create menu
    menubar = tk.Menu(root)
    root.config(menu=menubar)
    filemenu = tk.Menu(menubar, tearoff=0)
    menubar.add_cascade(label="File", menu=filemenu)

    filemenu.add_command(label="Load measurements…", command=lambda: app.loadData())
    filemenu.add_command(label="Add measurements…", command=lambda: app.loadData(True))
    filemenu.add_command(label="Close measurements", command=lambda: app.close_measurements())
    filemenu.add_separator()
    filemenu.add_command(label="Open results folder",command=lambda:app.method_controls.open_folder("results"))
    filemenu.add_separator()
    filemenu.add_command(label="Exit", command=lambda: app.progress.request_close())

    databases = tk.Menu(menubar, tearoff=0)
    menubar.add_cascade(label="Databases", menu=databases)
    for label, kind in (("Select method…", "Method.dat"), ("Select isotope table…", "Isotopes.dat"),
                        ("Select derivative table (optional)…", "Derivatives.dat")):
        databases.add_command(label=label, command=lambda k=kind: app.select_database(k))
    databases.add_separator()
    databases.add_command(label="Show active files…", command=lambda: messagebox.showinfo("Database files", app.method_controls.database_paths()))
    databases.add_command(label="Reset file selections", command=lambda: app.select_database())
    databases.add_command(label="Open isotope folder",command=lambda:app.method_controls.open_folder("database"))
    databases.add_command(label="Open method folder",command=lambda:app.method_controls.open_folder("method"))

    correction = tk.Menu(menubar, tearoff=0)
    menubar.add_cascade(label="Correction", menu=correction)
    correction.add_command(label="Correction method editor…", command=lambda:app.edit_method())
    correction.add_command(label="MS method designer…", command=lambda:app.design_method())
    correction.add_separator()
    correction.add_command(label="Load correction settings…",command=lambda:app.method_controls.settings_file(False))
    correction.add_command(label="Save correction settings…",command=lambda:app.method_controls.settings_file(True))
    correction.add_separator()
    templates=tk.Menu(correction,tearoff=0)
    templates.add_command(label="MS or all precursor masses",command=lambda:app.method_controls.generate(False))
    templates.add_command(label="Selected precursor masses",command=lambda:app.method_controls.generate(True))
    correction.add_cascade(label="Generate measurements template",menu=templates)
    correction.add_command(label="Check measurements",command=lambda:app.start_process(check=True))
    correction.add_command(label="Process",command=lambda:app.start_process())

    def update_menu(menu):
        for i in range(menu.index("end")+1):
            if menu.type(i) == "separator":
                continue
            label = menu.entrycget(i,"label")
            enabled = app._thread is None or label == "Exit"
            if label in ("Check measurements", "Process", "Close measurements"):
                enabled = enabled and bool(app.varInputPath.get())
            menu.entryconfigure(i,state="normal" if enabled else "disabled")
    for menu in (filemenu, databases, correction):
        menu.configure(postcommand=lambda m=menu:update_menu(m))
    helpmenu = tk.Menu(menubar, tearoff=0)
    menubar.add_cascade(label="Help", menu=helpmenu)
    helpmenu.add_command(label="IsoCor project", command=openGit)
    helpmenu.add_command(label="Documentation", command=openDoc)
    helpmenu.add_separator()
    helpmenu.add_command(label="Save example files…", command=save_example_files)
    # start GUI
    app = GUIinterface(master=root)
    app.master.title("IsoCor {}".format(hr.__version__))
    # check version in a specific thread
    threadUpd = threading.Thread(target=checkupdateto, daemon=True)
    threadUpd.start()
    app.mainloop()
