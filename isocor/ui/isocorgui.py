import tkinter as tk
from tkinter import ttk
from tkinter import scrolledtext
from tkinter import filedialog
from tkinter import messagebox
from isocor.ui.isocordb import EnvComputing, legacy_results_frame
import logging
import isocor as hr
from pathlib import Path
import numpy as np
import re
import webbrowser
import threading
import urllib.request

UTF8_TABLE_SUBCRIPS_INT = {'0': '\u2070', '1': '\u00B9', '2': '\u00B2', '3': '\u00B3',
                           '4': '\u2074', '5': '\u2075', '6': '\u2076', '7': '\u2077', '8': '\u2078', '9': '\u2079'}


class Tooltip:
    """
    It creates a tooltip for a given widget as the mouse goes on it.

    see:

    http://stackoverflow.com/questions/3221956/
           what-is-the-simplest-way-to-make-tooltips-
           in-tkinter/36221216#36221216

    http://www.daniweb.com/programming/software-development/
           code/484591/a-tooltip-class-for-tkinter

    - Originally written by vegaseat on 2014.09.09.

    - Modified to include a delay time by Victor Zaccardo on 2016.03.25.

    - Modified
        - to correct extreme right and extreme bottom behavior,
        - to stay inside the screen whenever the tooltip might go out on
          the top but still the screen is higher than the tooltip,
        - to use the more flexible mouse positioning,
        - to add customizable background color, padding, waittime and
          wraplength on creation
      by Alberto Vassena on 2016.11.05.
    """

    def __init__(self, widget,
                 *,
                 bg='#FFFFEA',
                 pad=(5, 3, 5, 3),
                 text='widget info',
                 waittime=400,
                 wraplength=250):

        self.waittime = waittime  # in miliseconds, originally 500
        self.wraplength = wraplength  # in pixels, originally 180
        self.widget = widget
        self.text = text
        self.widget.bind("<Enter>", self.on_enter, add="+")
        self.widget.bind("<F1>", self.on_enter, add="+")
        self.widget.bind("<FocusOut>", self.on_leave, add="+")
        self.widget.bind("<Escape>", self.on_leave, add="+")
        self.widget.bind("<Destroy>", self.on_leave, add="+")
        self.widget.bind("<Leave>", self.on_leave)
        self.widget.bind("<ButtonPress>", self.on_leave)
        self.bg = bg
        self.pad = pad
        self.id = None
        self.tw = None

    def on_enter(self, event=None):
        self.hide()
        self.schedule()

    def on_leave(self, event=None):
        self.unschedule()
        self.hide()

    def schedule(self):
        self.unschedule()
        self.id = self.widget.after(self.waittime, self.show)

    def unschedule(self):
        id_ = self.id
        self.id = None
        if id_:
            self.widget.after_cancel(id_)

    def show(self):
        def tip_pos_calculator(widget, label,
                               *,
                               tip_delta=(10, 5), pad=(5, 3, 5, 3)):

            w = widget

            s_width, s_height = w.winfo_screenwidth(), w.winfo_screenheight()

            width, height = (pad[0] + label.winfo_reqwidth() + pad[2],
                             pad[1] + label.winfo_reqheight() + pad[3])

            mouse_x, mouse_y = w.winfo_pointerxy()

            x1, y1 = mouse_x + tip_delta[0], mouse_y + tip_delta[1]
            x2, y2 = x1 + width, y1 + height

            x_delta = x2 - s_width
            if x_delta < 0:
                x_delta = 0
            y_delta = y2 - s_height
            if y_delta < 0:
                y_delta = 0

            offscreen = (x_delta, y_delta) != (0, 0)

            if offscreen:

                if x_delta:
                    x1 = mouse_x - tip_delta[0] - width

                if y_delta:
                    y1 = mouse_y - tip_delta[1] - height

            offscreen_again = y1 < 0  # out on the top

            if offscreen_again:
                # No further checks will be done.

                # TIP:
                # A further mod might automagically augment the
                # wraplength when the tooltip is too high to be
                # kept inside the screen.
                y1 = 0

            return x1, y1

        bg = self.bg
        pad = self.pad
        widget = self.widget

        # creates a toplevel window
        self.tw = tk.Toplevel(widget)

        # Leaves only the label and removes the app window
        self.tw.wm_overrideredirect(True)

        win = tk.Frame(self.tw,
                       background=bg,
                       borderwidth=0)
        label = tk.Label(win,
                         text=self.text() if callable(self.text) else self.text,
                         justify=tk.LEFT,
                         background=bg,
                         relief=tk.SOLID,
                         borderwidth=0,
                         wraplength=self.wraplength)

        label.grid(padx=(pad[0], pad[2]),
                   pady=(pad[1], pad[3]),
                   sticky=tk.NSEW)
        win.grid()

        x, y = tip_pos_calculator(widget, label)

        self.tw.wm_geometry("+%d+%d" % (x, y))

    def hide(self):
        tw = self.tw
        if tw:
            tw.destroy()
        self.tw = None


class TextHandler(logging.Handler):
    """This class allows you to log to a Tkinter Text or ScrolledText widget"""

    def __init__(self, text):
        # run the regular Handler __init__
        logging.Handler.__init__(self)
        # Store a reference to the Text it will log to
        self.text = text

    def emit(self, record):
        msg = self.format(record)

        def append():
            self.text.configure(state='normal')
            self.text.insert(tk.END, msg + '\n', record.levelname)
            self.text.configure(state='disabled')
            # Autoscroll to the bottom
            self.text.yview(tk.END)

        # This is necessary because we can't modify the Text from other threads
        self.text.after(0, append)


class PurityTracerManager(tk.Canvas):
    def __init__(self, master=None, **kwargs):
        tk.Canvas.__init__(self, master, **kwargs)
        #  self._initFrameInWindows()
        self.tracer_purity = []

    def _initFrameInWindows(self):
        self.frame = ttk.Frame(self)
        self.create_window((0, 0), anchor="nw", window=self.frame)

    def changeEntries(self, df, tracer):
        row = 0
        self.tracer_purity = []
        # canvas clear all method
        self.delete("all")
        self._initFrameInWindows()
        purity = (df['subscriptName'] ==
                  tracer.iloc[0]['subscriptName']).astype(int)
        for entry in df.itertuples():
            purityentry = tk.StringVar()
            purityentry.set(str(purity[entry.Index]))
            label_entry = ttk.Label(
                self.frame, text=entry.subscriptName).grid(row=row, column=0, sticky="news")
            purity_entry = ttk.Entry(
                self.frame, textvariable=purityentry).grid(row=row, column=1, sticky="news")
            self.tracer_purity.append(purityentry)
            row += 1
        self.create_window((0, 0), anchor="nw", window=self.frame)
        self.frame.update_idletasks()


class IsotopeControlsMixin:
    """Common database access for the main window and independent editor."""
    def addSubcriptingName(self):
        self.baseenv.dfIsotopes['subscriptName'] = self.baseenv.dfIsotopes['isotope'].apply(
            self.subscriptingInt) + self.baseenv.dfIsotopes['element']

    def subscriptingInt(self, myint):
        return ''.join([UTF8_TABLE_SUBCRIPS_INT[i] for i in str(myint)])

    def cleanListTracer(self):
        self.cleanDfIsotopes = self.baseenv.dfIsotopes[(self.baseenv.dfIsotopes.abundance > 0) & (
                self.baseenv.dfIsotopes.abundance < 1.)]
        self.cleanDfIsotopes = self.cleanDfIsotopes[self.cleanDfIsotopes.abundance != self.cleanDfIsotopes.groupby("element").abundance.transform("max")]

    def reference_file(self, kind, method):
        from .input_files import reference_file
        return reference_file(kind, method, self.baseenv.default_db, self.db_files)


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
        self._thread, self._stop = None, True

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
        if self._thread is None:
            self._stop = False
            self._thread = threading.Thread(target=self.guarded_process,args=(check,))
            self._thread.start()
        self.processButon.configure(text="Checking…" if check else "Processing…",state="disabled")

    def guarded_process(self,check):
        handlers=list(self.logger.handlers)
        try:
            self.process(check)
        except Exception as exc:
            self.logger.error(str(exc))
            messagebox.showerror("IsoCor",str(exc))
        finally:
            for handler in list(self.logger.handlers):
                if handler not in handlers and isinstance(handler,logging.FileHandler):
                    self.logger.removeHandler(handler)
                    handler.close()
            self.stop_process()

    def stop_process(self):
        if self._thread is not None and self._thread is not threading.current_thread():return
        if self._thread is not None:
            self._thread, self._stop = None, True
        self.processButon.configure(text="Process",state="normal", command=self.start_process)

    def process(self,check=False):
        "process Callback"

        # clean GUI logs frame
        self.cleanLog()

        # get correction parameters
        tracer = self.baseenv.dfIsotopes[self.baseenv.dfIsotopes['subscriptName']
                                         == self.isotopictracerCBB.get()]['name'].values[0]
        correct_NA_tracer = self.chVarNatAbTracer.get()
        data_isotopes = self.baseenv.dictIsotopes
        # check critical parameters and cancel processing if errors
        try:
            tracer_purity = [float(i.get()) for i in self.purityManager.tracer_purity]
            if any(i < 0 for i in tracer_purity) or any(i > 1 for i in tracer_purity) or sum(tracer_purity) != 1:
                self.stop_process()
                messagebox.showerror("Error",
                                     "Purity values should be within the range [0, 1], and their sum should be 1.")
                return
        except:
            self.stop_process()
            messagebox.showerror("Error", "Purity values should be within the range [0, 1], and their sum should be 1.")
            return
        if self.chVarHR.get() and not self.method_controls.product_auto:
            resolution_formula_code = self.formulaEntered.get()
            try:
                resolution = float(self.varMass.get()) if resolution_formula_code!='datafile' else 1
                if resolution <= 0:
                    self.stop_process()
                    messagebox.showerror("Error", "Resolution should be a positive number.")
                    return
            except:
                self.stop_process()
                messagebox.showerror("Error", "Resolution should be a positive number.")
                return
            try:
                mz_of_resolution = float(self.varMZ.get()) if resolution_formula_code in ('orbitrap','ft-icr') else 200
                if mz_of_resolution <= 0:
                    self.stop_process()
                    messagebox.showerror("Error", "mz at which resolution is measured should be a positive number.")
                    return
            except:
                self.stop_process()
                messagebox.showerror("Error", "mz at which resolution is measured should be a positive number.")
                return

        try:
            derivativesfile = None
            if self.method_controls.uses_derivatives:
                derivativesfile = self.reference_file("Derivatives.dat", self.method_controls.method)
                self.baseenv.registerDerivativesDB(derivativesfile)
        except Exception as err:
            self.stop_process()
            messagebox.showerror("Error", err)
            return
        try:
            metabolitesfile = self.method_controls.method
            self.baseenv.registerMetabolitesDB(metabolitesfile)
        except Exception as err:
            self.stop_process()
            messagebox.showerror("Error", err)
            return
        if self.method_controls.product_auto or (self.chVarHR.get() and self.formulaEntered.get() == 'datafile'):
            useformula = False
        else:
            useformula = True

        try:
            input_file = self.varInputPath.get()
            self.baseenv.registerDatafile(input_file, useformula)
            fin_base = str(Path(input_file).stem)
        except Exception as err:
            self.stop_process()
            messagebox.showerror("Error", err)
            return

        # add a filehandler to the logger (to redirect logs to a file)
        formatter = logging.Formatter(
            '%(asctime)s - %(name)s - %(levelname)s - %(message)s', "%Y-%m-%d %H:%M:%S")
        log_file = Path(self.varOutputPath.get()).joinpath(fin_base + '.log')
        file_handler = logging.NullHandler() if check else logging.FileHandler(str(log_file), mode='w+')
        file_handler.setLevel(self.log_level)
        file_handler.setFormatter(formatter)
        self.logger.addHandler(file_handler)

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
        if self.method_controls.product_auto:
            self.logger.info("      mode: resolution from measurements")
        elif self.chVarHR.get():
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

        # initialize error dict
        errors = {'labels': [], 'measurements': []}

        # construct correctors for all (metabolite, derivative)
        labels = self.baseenv.getLabelsList(useformula)
        self.logger.info('------------------------------------------------')
        self.logger.info('Constructing correctors for all (metabolite, derivative)...')
        self.logger.info('------------------------------------------------')
        dictMetabolites = {}
        for label in labels:
            try:
                self.logger.debug("constructing {}...".format(label))
                if self.chVarHR.get() or not useformula:
                    if not useformula:
                        mz_of_resolution = 200
                        resolution = label[2]
                        resolution_formula_code = 'constant'
                    dictMetabolites[label] = hr.MetaboliteCorrectorFactory(
                        formula=self.baseenv.getMetaboliteFormula(label[0]), tracer=tracer, resolution=resolution,
                        label=label[0],
                        data_isotopes=data_isotopes, mz_of_resolution=mz_of_resolution,
                        derivative_formula=self.baseenv.getDerivativeFormula(label[1]), tracer_purity=tracer_purity,
                        correct_NA_tracer=correct_NA_tracer, resolution_formula_code=resolution_formula_code,
                        charge=self.baseenv.getMetaboliteCharge(label[0]),
                        inchi=self.baseenv.getMetaboliteInChI(label[0]))
                else:
                    dictMetabolites[label] = hr.MetaboliteCorrectorFactory(
                        formula=self.baseenv.getMetaboliteFormula(label[0]), tracer=tracer, label=label[0],
                        data_isotopes=data_isotopes,
                        derivative_formula=self.baseenv.getDerivativeFormula(label[1]), tracer_purity=tracer_purity,
                        correct_NA_tracer=correct_NA_tracer, inchi=self.baseenv.getMetaboliteInChI(label[0]))
                self.logger.info("{} successfully constructed.".format(label))
            except Exception as err:
                dictMetabolites[label] = None
                errors['labels'] = errors['labels'] + [label]
                self.logger.error("cannot construct {}: {}".format(label, err))

        # correct measurements for naturally occuring isotopes
        # note: the correction matrix is constructed only once (at first correction of a (metabolite, derivative))
        self.logger.info('------------------------------------------------')
        self.logger.info('Correcting raw MS data...')
        self.logger.info('------------------------------------------------')
        from ..qc import legacy_record, report_path, save_qc_report
        qc_records = []
        completed = 0
        result_indices, result_values = [], []
        for label in labels:
            metabo = dictMetabolites[label]
            series, series_err = self.baseenv.getDataSerie(label, useformula)
            for sample, error, raw in series_err:
                if not check:
                    qc_records.append(legacy_record(sample, label, tracer, error=error))
                errors['measurements'].append(f"{sample} - {label}")
                self.logger.error(f"{sample} - {label}: {error}")
                if not check:
                    for index, value in raw:
                        # Keep the original measured row, but no invented correction.
                        result_indices.append((sample, label[0], label[1], index, ''))
                        result_values.append((value, np.nan, np.nan, np.nan, np.nan))
            for serie in series:
                error = None
                if metabo:
                    try:
                        isotopic_inchi = metabo.isotopic_inchi
                        if not np.all(np.isfinite(serie[1])) or np.min(serie[1]) < 0 or np.sum(serie[1]) <= 0:
                            raise ValueError("Check peak areas. Supply finite nonnegative intensities with a positive sum.")
                        valuesCorrected = metabo.correct(serie[1])
                        completed += 1
                        self.logger.info("{} - {}: processed".format(serie[0], label))
                    except Exception as err:
                        error = str(err) or type(err).__name__
                        isotopic_inchi = [''] * len(serie[1])
                        valuesCorrected = (
                        [np.nan] * len(serie[1]), [np.nan] * len(serie[1]), [np.nan] * len(serie[1]), np.nan)
                        self.logger.error("{} - {}: {}".format(serie[0], label, err))
                        errors['measurements'] = errors['measurements'] + ["{} - {}".format(serie[0], label)]
                else:
                    error = "Corrector could not be constructed."
                    isotopic_inchi = [''] * len(serie[1])
                    valuesCorrected = (
                    [np.nan] * len(serie[1]), [np.nan] * len(serie[1]), [np.nan] * len(serie[1]), np.nan)
                    errors['measurements'] = errors['measurements'] + ["{} - {}".format(serie[0], label)]
                    self.logger.error(
                        "{} - {}: (metabolite, derivative) corrector could not be constructed.".format(serie[0], label))

                if check:
                    continue
                qc_records.append(legacy_record(serie[0], label, tracer, serie[1], valuesCorrected,
                    metabo.correction_matrix if not error else None, error))
                for i, line in enumerate(zip(*(serie[1], valuesCorrected[0], valuesCorrected[1], valuesCorrected[2],
                                               [valuesCorrected[3]] * len(valuesCorrected[0])))):
                    result_indices.append((serie[0], label[0], label[1], i, isotopic_inchi[i]))
                    result_values.append(line)

        # save results
        out_file = Path(self.varOutputPath.get()).joinpath(fin_base + '_res.tsv')
        if not check:
            df = legacy_results_frame(result_indices, result_values)
            df.to_csv(str(out_file), sep='\t')
            from isocor.file_io import save_sources
            sources = {"Method.dat": metabolitesfile.read_bytes(),
                       "Isotopes.dat": self.method_controls.isotope_path.read_bytes()}
            if derivativesfile:
                sources["Derivatives.dat"] = derivativesfile.read_bytes()
            save_sources(out_file, sources)
            path = save_qc_report(report_path(out_file), qc_records, settings=dict(
                measurements=Path(input_file).name, method=Path(metabolitesfile).name,
                tracer=tracer, tracer_purity=tracer_purity, correct_natural_abundance=correct_NA_tracer,
                resolution="from measurements" if not useformula else resolution if self.chVarHR.get() else "nominal",
                resolution_model=resolution_formula_code if self.chVarHR.get() and useformula else None,
                reference_mz=mz_of_resolution if self.chVarHR.get() and useformula else None))
            if path:
                self.logger.info("Quality control report: %s", path)
            else:
                self.logger.warning("Quality control report could not be saved.")

        # summary results for logs
        self.logger.info('------------------------------------------------')
        self.logger.info("Correction process summary")
        self.logger.info('------------------------------------------------')
        self.logger.info("   number of samples: {}".format(len(self.baseenv.getSamplesList())))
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
                         len(self.baseenv.getSamplesList()),len({label[0] for label in labels}))
        (self.logger.warning if nb_errors else self.logger.info)(
            "%d distributions %s   ·   %d failed",completed,"checked" if check else "corrected",len(errors['measurements']))
        self.logger.info("No files written." if check else "Results saved in "+str(out_file))
        # remove filehandler from the logger, and close the file
        self.logger.removeHandler(file_handler)
        file_handler.close()
        self.stop_process()

    def cleanLog(self):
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
                messagebox.showerror("Cannot load measurements", str(exc))

    def design_method(self):
        """Compare candidate acquisitions independently of routine correction."""
        from .designer import Designer
        return Designer(self)

    def edit_method(self):
        """Open a method editor with a copy of the active correction settings."""
        from .method_editor import MethodEditor
        try:
            return MethodEditor(self, self.method_controls.snapshot())
        except Exception as exc:
            messagebox.showerror("Method editor", str(exc))

    def resolve_method(self, path):
        """Honor the selected method or locate one relative to the measurements."""
        from .input_files import locate_method
        return self.db_files.get("Method.dat") or locate_method(path, self.baseenv.default_db)

    def show_method(self, path):
        """Show the active method path, including the filename when the path is long."""
        self.method_path.set(str(path.resolve()))
        self.after_idle(lambda: self.databaseEntry.xview_moveto(1))

    def open_measurements(self, name):
        self.datasets.load([name])

    def _display_measurements(self, name):
        """Validate the new measurements before replacing the preview and enabling correction."""
        from .input_files import validate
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
        path = filedialog.askdirectory()
        if path:
            self.varOutputPath.set(path)

    def select_database(self, kind=None):
        """Update one reference file or reset selections, checking compatibility with current measurements."""
        from .input_files import method_ions, validate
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
            messagebox.showerror("Cannot select database", str(exc))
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
        self.chVerboseLog = ttk.Checkbutton(
            content, text="Verbose logs", variable=self.chVarVerboseLog, command=self.updateLogLevel)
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
        self.chVerboseLog.grid(column=0, row=3, sticky='NW')
        ttk.Label(content,text="Hover over a setting for help",foreground="#515960").grid(column=1,row=3,sticky="e")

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
        from .datasets import DatasetPanel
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
    filemenu.add_command(label="Exit", command=root.quit)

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
            enabled = app._thread is None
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
