"""Interactive Method.dat editor. The main correction window retains its settings."""
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from functools import wraps
from copy import copy
from pathlib import Path
from isocor.file_io import staged_outputs
from isocor.ui.method_controls import MethodControls
from isocor.ui.widgets import IsotopeControlsMixin, Tooltip
from isocor.ui.fraction_ranges import FractionRanges
from isocor.ui.progress import lock_inputs, unlock_inputs
from isocor.diagnostics import user_error

from isocor.base import require, composition
from isocor.workflows.method_editor import MethodFile, name
from isocor.ui import _editor_worker

def channel_key(rows, options):
    """Tracer identity determines the targets. Purity and natural abundance affect only the fit."""
    return rows, dict(options, tracers=tuple(options["tracers"]))


MODES = ("MS", "MS/MS · all precursors", "MS/MS · selected precursors")
FIELDS = ("formula", "charge", "fragment", "fragment_formula", "fragment_charge", "atoms")


def checked(action):
    """Convert validation or worker exceptions into an error dialog owned by the editor."""
    @wraps(action)
    def call(self, *args):
        """Keep a failing GUI action from escaping into the Tk event loop."""
        try:
            return action(self, *args)
        except Exception as exc:
            messagebox.showerror("Method editor", user_error(exc), parent=self)
    return call


def tree(parent, columns):
    """Create a scrollable table with fixed minimum column widths."""
    box = ttk.Frame(parent)
    box.pack(fill="both", expand=True)
    view = ttk.Treeview(box, columns=list(columns), show="headings", height=7, selectmode="browse")
    for col, width in columns.items():
        view.heading(col, text=col)
        view.column(col, width=width, minwidth=width)
    for axis, side in (("x", "bottom"), ("y", "right")):
        bar = ttk.Scrollbar(box, orient="horizontal" if axis == "x" else "vertical",
                            command=getattr(view, axis+"view"))
        view.configure(**{axis+"scrollcommand": bar.set})
        bar.pack(side=side, fill=axis)
    view.pack(fill="both", expand=True)
    return view


def peak(row, prefix=""):
    """Represent the physical channel in the preview without altering its specification."""
    def get(key):
        """Look up the product or precursor version of a channel field."""
        return row.get(prefix + key, "")
    if get("mz"):
        return get("mz")
    if get("mz_min"):
        return get("mz_min") + " – " + get("mz_max")
    if get("isotopologue"):
        return "M+" + get("isotopologue")
    return "all"


class MethodEditor(IsotopeControlsMixin, tk.Toplevel):
    """Edit and test a single metabolite definition independently of the batch correction window."""
    def __init__(self, app, config=None):
        """Create a separate window with its own method draft, correction controls and test data."""
        super().__init__(app.master)
        self.title("IsoCor · Correction method editor")
        self.app = app
        self.busy = False
        self._job = _editor_worker.CalculationProcess()
        self._poll_id = None
        self.cell = None
        self.switching = False
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.geometry(f"{min(1240,self.winfo_screenwidth()-40)}x{min(850,self.winfo_screenheight()-70)}")
        self.columnconfigure(0, weight=1)
        self.rowconfigure(3, weight=1)

        def section(title, index):
            """Create a labeled panel occupying a full row of the editor."""
            frame = ttk.LabelFrame(self, text=title, padding=7)
            frame.grid(row=index, column=0, sticky="nsew", padx=10, pady=3)
            return frame

        top = section("Method.dat", 0)
        top.columnconfigure(1, weight=1)
        self.file_path = tk.StringVar(self)
        self.file_label = ttk.Entry(top, width=30, state="readonly", textvariable=self.file_path)
        Tooltip(self.file_label, text=self.file_path.get)
        self.file_label.grid(row=0, column=1, sticky="ew", padx=5)
        ttk.Button(top, text="Load method…", command=self.load).grid(row=0, column=0)
        ttk.Button(top, text="New method", command=lambda:self.open_file(None)).grid(row=0,column=2)
        self.pick = ttk.Combobox(top, state="readonly")
        self.pick.grid(row=1,column=0,columnspan=2,sticky="ew",pady=4)
        self.pick.bind("<<ComboboxSelected>>", self.choose)
        ttk.Button(top,text="Add metabolite",command=lambda:self.choose(None)).grid(row=1,column=2)
        self.remove = ttk.Button(top,text="Remove metabolite…",command=self.delete)
        self.remove.grid(row=1,column=3,padx=4)

        ion = section("Measured ion", 1)
        self.vars = {key:tk.StringVar(self) for key in ("name", *FIELDS, "mode", "molecule_id")}
        # Both ions use the same grid so corresponding inputs have identical
        # positions and widths, regardless of caption or platform font.
        for i, weight in enumerate((1, 1, 0, 1, 1)):
            ion.columnconfigure(i, weight=weight)
        self.fragment_fields = []
        self.fields = {}

        def field(key, title, row, column, tip, width=18, span=1):
            label = ttk.Label(ion, text=title)
            label.grid(row=row, column=column, columnspan=span, sticky="w")
            if key == "mode":
                widget = ttk.Combobox(ion, textvariable=self.vars[key],
                                      state="readonly", values=MODES, width=width)
            else:
                widget = ttk.Entry(ion, textvariable=self.vars[key], width=width)
            widget.grid(row=row+1, column=column, columnspan=span, sticky="ew",
                        padx=(0,6) if column < 4 and span == 1 else 0)
            self.fields[key] = widget
            for w in (label, widget):
                Tooltip(w, text=tip)
                if row == 3:
                    self.fragment_fields.append(w)

        field("name", "Metabolite", 0, 0,
              "Name used to identify the metabolite in the measurements file.")
        field("formula", "Ion formula", 0, 1,
              "Elemental formula of the measured ion, for example C3H8NO2. Use the ion definition consistent with the method and any separately defined derivative.")
        field("charge", "Charge", 0, 2,
              "Signed integer charge of the ion, e.g. 1, -1 or 2.", width=9)
        field("mode", "Acquisition", 0, 3,
              "MS measures the intact ion. MS/MS can measure products from all transmitted precursors or from selected precursors.", width=28)
        field("molecule_id", "Shared molecule ID", 0, 4,
              "Optional for a single ion. Use the same ID and tracer atom numbering for different ion forms of the same metabolite.", width=15)
        self.frag = ttk.Frame(ion)
        self.frag.grid(row=2,column=0,columnspan=5,sticky="ew",pady=4)
        self.parts = ttk.Combobox(self.frag,state="readonly",width=18)
        self.parts.grid(row=0,column=0,sticky="ew")
        self.parts.bind("<<ComboboxSelected>>", lambda e:self.select_part(self.parts.current()))
        ttk.Button(self.frag,text="Add fragment",command=self.add_part).grid(row=0,column=1)
        ttk.Button(self.frag,text="Remove fragment",command=self.remove_part).grid(row=0,column=2)
        field("fragment", "Fragment", 3, 0,
              "Unique name of the product ion within this metabolite.")
        field("fragment_formula", "Product formula", 3, 1,
              "Elemental formula of the product ion formed by fragmentation.")
        field("fragment_charge", "Charge", 3, 2,
              "Signed integer charge of the product ion.", width=9)
        field("atoms", "Retained atoms (e.g. C2-5,N1)", 3, 3,
              "List the retained tracer atom positions using precursor numbering. Ranges such as C2-5 are allowed. Use consistent numbering for all fragments.", span=2)

        # Share the controls and validation, with independent variables for test runs.
        opts = section("Correction settings · values in the method take precedence", 2)
        self.baseenv = copy(app.baseenv)
        self.cleanDfIsotopes = app.cleanDfIsotopes
        self.logger = app.logger
        self.db_files = dict(app.db_files)
        self.varDatabasePath = tk.StringVar(self, value=app.varDatabasePath.get())
        self.controls = MethodControls(self, opts, editor=True)
        self.controls.isotope_path = app.method_controls.isotope_path
        self.controls.isotope_version = app.method_controls.isotope_version
        self.controls.restore(config or app.method_controls.snapshot())
        self.initial_method = app.method_controls.method

        panes=ttk.Panedwindow(self,orient="horizontal")
        panes.grid(row=3,column=0,sticky="nsew",padx=10,pady=4)
        left=ttk.LabelFrame(panes,text="Measurements · click an area or paste a column",padding=5)
        right=ttk.LabelFrame(panes,text="Corrected fractions",padding=5)
        panes.add(left,weight=1)
        panes.add(right,weight=1)
        self.table=tree(left,{"Row":38,"Fragment":100,"Precursor":105,"MS / product":138,"Area":73,"m/z":170})
        tabs=ttk.Notebook(right)
        tabs.pack(fill="both",expand=True)
        output=ttk.Frame(tabs)
        preview=ttk.Frame(tabs)
        tabs.add(output,text="Results")
        self.ranges = FractionRanges(tabs)
        tabs.add(self.ranges, text="Fraction ranges")
        tabs.add(preview,text="Method.dat preview")
        self.tabs=tabs
        self.preview=tree(preview,{"Column":175,"Value":225})
        self.results=tree(output,{"Quantity":210,"Fraction":90,"Interpretation":135})
        self.table.heading("Row", text="#")
        self.table.column("Row", width=42, minwidth=32, stretch=False, anchor="center")
        self.table.bind("<ButtonRelease-1>",self.edit)
        self.table.bind("<Configure>",lambda e:self.finish_cell())
        self.table.bind("<<Paste>>",self.paste)
        self.table.bind("<Return>",lambda e:self.edit())
        for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.table.bind(event,lambda e:self.finish_cell())
        self.status=ttk.Label(self,wraplength=900)
        self.status.grid(row=4,column=0,sticky="w",padx=12)
        buttons=ttk.Frame(self)
        buttons.grid(row=5,column=0,sticky="ew",padx=10,pady=8)
        self.build=ttk.Button(buttons,text="Generate m/z list",command=lambda: self.stop() if self.busy else self.run(False))
        self.test=ttk.Button(buttons,text="Test correction",command=lambda: self.stop() if self.busy else self.run(True))
        self.commit=ttk.Button(buttons,text="Save metabolite…",command=self.write)
        self.export_menu = ttk.Menubutton(buttons,text="Export m/z list…")
        menu = tk.Menu(self.export_menu,tearoff=False)
        menu.add_command(label="Current metabolite",command=lambda:self.export(False))
        menu.add_command(label="All metabolites in saved method",command=lambda:self.export(True))
        self.export_menu.configure(menu=menu)
        # A regular button replaces the menu only during export, allowing
        # cancellation with one click rather than opening a menu.
        self.export_stop = ttk.Button(buttons,text="Stop",command=self.stop)
        for b in (self.build,self.export_menu,self.test,self.commit):
            b.pack(side="left",padx=3)
        ttk.Button(buttons,text="Close",command=self.close).pack(side="right")
        Tooltip(self.build, text=lambda: "Stop the current calculation." if self.busy else "Generate the theoretical peaks or transitions to integrate for the current method and tracer settings.")
        Tooltip(self.test, text=lambda: "Stop the current calculation." if self.busy else "Correct the entered areas and determine which isotopic quantities can be recovered uniquely. Calculate ranges for the other quantities.")
        Tooltip(self.export_menu, text="Save a measurements template containing the theoretical m/z values to integrate.")
        Tooltip(self.commit, text="Save the ion definition and its fragments to the method after a successful correction test.")
        self._input_panels = (top, ion, opts, buttons)
        self.activity = ttk.Progressbar(buttons, mode="indeterminate", length=90)
        for var in self.vars.values():
            var.trace_add("write",self.changed)
        self.old=None
        self.clean=None
        self.open_file(None)
        self.vars["fragment"].trace_add("write",self.rename_fragment)
        self.controls.on_change = self.changed

    def rename_fragment(self,*args):
        """Reflect the current fragment name in the selection list without changing other fragments."""
        if not self.switching and self.index is not None:
            self.fragments[self.index]["fragment"]=self.get("fragment")
            self.labels()

    def get(self,k):
        """Read a text field without leading or trailing whitespace."""
        return self.vars[k].get().strip()

    def discard(self):
        """Protect unsaved definitions and test areas and avoid discarding a running calculation."""
        self.finish_cell()
        return not self.busy and (self.clean is None or
            (self.clean==self.snapshot() and not any(self.areas())) or
            messagebox.askyesno("Method editor","Discard unsaved changes and test areas?",parent=self))

    def close(self):
        """Close only after the user has accepted any loss of unsaved changes."""
        if self.busy:
            if not messagebox.askyesno("Method editor",
                    "Stop the calculation and discard this draft and its test areas?", parent=self):
                return
        elif not self.discard():
            return
        self.destroy()

    def destroy(self):
        """Also stop the child when the main window closes with an editor open."""
        if self._poll_id is not None:
            self.after_cancel(self._poll_id)
            self._poll_id = None
        self._job.close()
        super().destroy()

    @property
    def _worker(self):
        return self._job.process

    def _end_worker(self):
        self._job.stop()

    def _lock(self, button, status):
        """Disable every editable control, preserving readonly and disabled states."""
        self.busy = True
        self._locked = lock_inputs(self._input_panels, [button])
        self._action = button
        self._action_label = button.cget("text")
        if button is self.export_stop:
            self.export_menu.pack_forget()
            button.pack(before=self.test,side="left",padx=3)
        button.configure(text="Stop")
        self.activity.pack(side="left", padx=5)
        self.activity.start(40)
        self.status.configure(text=status)

    def _unlock(self):
        self.activity.stop()
        self.activity.pack_forget()
        unlock_inputs(self._locked)
        self._locked.clear()
        self._action.configure(text=self._action_label)
        if self._action is self.export_stop:
            self.export_stop.pack_forget()
            self.export_menu.pack(before=self.test,side="left",padx=3)
        self.busy = False

    def stop(self):
        """Abandon the pending result before terminating its process."""
        if not self.busy:
            return
        if self._poll_id is not None:
            self.after_cancel(self._poll_id)
            self._poll_id = None
        self._end_worker()
        self._unlock()
        self.status.configure(text="Stopped. Your method and entered areas are unchanged.")

    def load(self):
        """Prompt for an existing method file to edit."""
        method = self.db.path or self.initial_method
        path=filedialog.askopenfilename(parent=self,title="Load Method.dat",
                                        initialdir=Path(method).parent if method else None,
                                        initialfile=Path(method).name if method else None,
                                        filetypes=[("Method files","*.dat"),("All files","*")])
        if path:
            self.open_file(path)

    @checked
    def open_file(self,path,preferred=None):
        """Validate the file before replacing the draft and refresh the isotope controls from its database."""
        if preferred is None and not self.discard():
            return
        db=MethodFile(path)
        self.controls.sync_isotopes(db.path or self.initial_method)
        self.db=db
        self.file_path.set(str(db.path or "New method · no file saved"))
        self.after_idle(lambda: self.file_label.xview_moveto(1))
        self.names=list(dict.fromkeys(name(r) for r in db.rows))
        self.pick.configure(values=self.names)
        self.reset(preferred or next(iter(self.names),None))

    def choose(self,event):
        """Switch to a different metabolite or a new one, after checking for unsaved changes."""
        target=self.pick.get() if event else None
        if target==self.old and event:
            return
        if self.discard():
            self.reset(target)
        else:
            self.pick.set(self.old or "New metabolite")

    def reset(self,target):
        """Extract shared precursor fields and per-fragment rows from one metabolite definition."""
        self.finish_cell()
        self.table.delete(*self.table.get_children())
        self.template=None
        self.generated=None
        self.old=target
        self.pick.set(target or "New metabolite")
        self.remove.configure(state="normal" if target else "disabled")
        self.commit.configure(text="Save changes…" if target else "Append metabolite…" if self.db.path else "Create method…")
        rows=[r.copy() for r in self.db.rows if name(r)==target]
        # Store common ion properties independently of product-specific fields.
        # Unexposed columns remain in the row dictionaries for round-trip editing.
        self.common={}
        for row in rows:
            for field,value in row.items():
                if value and field not in ("fragment","atoms","name","metabolite") and not field.startswith("fragment_"):
                    self.common[field]=value
        self.ms=[r for r in rows if r.get("fragment") in (None,"","MS")]
        self.fragments=[r for r in rows if r not in self.ms] or [{}]
        self.index=None
        self.vars["molecule_id"].set(self.common.get("molecule_id",""))
        self.vars["name"].set(target or "")
        for k in FIELDS[:2]:
            self.vars[k].set(next((r[k] for r in rows if r.get(k)),"1" if k=="charge" else ""))
        self.vars["mode"].set(MODES[1] if self.fragments[0] else MODES[0])
        self.select_part(0)
        self.clean=self.snapshot()
        self.changed()
        self.show_definition()

    def sync(self):
        """Copy edits for the selected fragment into its in-memory row before changing selection."""
        if self.index is not None:
            self.fragments[self.index].update({k:self.get(k) for k in FIELDS[2:]})

    def select_part(self,i):
        """Show a different fragment without triggering the callbacks for actual user edits."""
        self.sync()
        self.switching=True
        self.index=i
        for k in FIELDS[2:]:
            self.vars[k].set(self.fragments[i].get(k,""))
        self.switching=False
        self.labels()
        self.show_definition()

    def labels(self):
        """Keep the fragment names and selection indices synchronized."""
        self.parts.configure(values=[f"{i+1} · {r.get('fragment') or 'New fragment'}" for i,r in enumerate(self.fragments)])
        self.parts.current(self.index)

    def add_part(self):
        """Append a new fragment draft using the existing precursor definition."""
        self.fragments.append({})
        self.select_part(len(self.fragments)-1)
        self.changed()

    def remove_part(self):
        """Remove a draft fragment; intact MS is a separate acquisition mode."""
        if len(self.fragments)==1:
            messagebox.showinfo("Fragment","For an intact ion alone, select MS.",parent=self)
        elif messagebox.askyesno("Remove fragment","Remove this fragment from the draft?",parent=self):
            self.fragments.pop(self.index)
            self.index=None
            self.select_part(0)
            self.changed()

    def snapshot(self):
        """Represent the draft with comparable values for unsaved-change detection."""
        self.sync()
        return (self.get("name"),self.get("molecule_id"),self.get("formula"),self.get("charge"),self.get("mode"),
                tuple(tuple(sorted((k,v) for k,v in r.items() if v)) for r in self.fragments))

    def draft(self):
        """Reconstruct method rows, retaining additional original columns and checking name uniqueness."""
        self.sync()
        rows=self.ms.copy()
        # A previous MS/MS definition may be converted into an intact MS row;
        # preserve the precursor metadata but discard fragment-only fields.
        if self.get("mode")==MODES[0] and not rows and self.old:
            rows=[{k:v for k,v in self.fragments[0].items() if not k.startswith("fragment") and k!="atoms"}]
        if self.get("mode")==MODES[0]:
            rows=rows or [{}]
        else:
            require(all(r.get("fragment") and r["fragment"].casefold()!="ms" for r in self.fragments),
                    "Give each product ion a fragment name other than MS.")
            rows+=self.fragments
        data=[]
        for row in rows:
            r={**self.common,**{k:v for k,v in row.items() if v}}
            for k in ("name","metabolite"):
                if k in self.db.columns:
                    r[k]=self.get("name")
            r.update(formula=self.get("formula"),charge=self.get("charge"))
            r.pop("molecule_id",None)
            if self.get("molecule_id"):
                r["molecule_id"]=self.get("molecule_id")
            data.append(r)
        self.db.merged(self.old,data)
        return data

    def options(self):
        """Collect the same correction parameters as batch correction, with the appropriate reference tables."""
        options = self.controls.settings()
        elements = composition(self.get("formula"))
        require(all(t.lstrip("0123456789") in elements for t in options["tracers"]),
                "Choose tracers present in the ion formula for this test.")
        options["selected"] = self.controls.selected
        if any(row.get("derivative") for row in self.ms + self.fragments):
            options["database_files"]["Derivatives.dat"] = self.reference_file("Derivatives.dat", self.db.path or self.initial_method)
        return options

    def show_definition(self):
        """Preview the actual rows to be saved, not the measurement channels or tracer settings."""
        self.preview.delete(*self.preview.get_children())
        try:
            rows=self.draft()
        except ValueError:
            return
        for row in rows:
            for field,value in row.items():
                if value:
                    self.preview.insert("","end",values=(field,value))
            if len(rows)>1:
                self.preview.insert("","end",values=("",""))

    def changed(self,*args):
        """Update acquisition-dependent controls and invalidate results after a definition or settings change."""
        if self.switching:
            return
        self.finish_cell()
        self.preview.delete(*self.preview.get_children())
        for widget in (self.frag, *self.fragment_fields):
            if self.get("mode") == MODES[0]:
                widget.grid_remove()
            else:
                widget.grid()
        controls = self.controls
        controls.selected = self.get("mode") == MODES[2]
        tandem = self.get("mode") != MODES[0]
        controls.ion.title.configure(text=("MS / product" if self.ms else "Product") if tandem else "MS ion")
        # Hide stage parameters only if the method already supplies them for
        # every ion in the current draft. Otherwise collect global defaults.
        fixed = bool(self.common.get("resolution") or self.common.get("precursor_resolution"))
        controls.q_auto = controls.selected and fixed
        controls.product_auto = (fixed if not tandem else
                                 all(row.get("fragment_resolution") for row in self.fragments)
                                 and (not self.ms or fixed))
        controls.ion.auto = "From method" if controls.product_auto else ""
        controls.q.auto = "From method" if controls.q_auto else ""
        if controls.selected:
            controls.q.grid(row=1,column=0,sticky="ew")
        else:
            controls.q.grid_remove()
        controls.refresh()
        self.invalidate()
        if getattr(self,"generated",None) and self.template:
            try:
                unchanged = self.generated == channel_key(self.draft(), self.options())
            except (ValueError, IndexError):
                self.status.configure(text="Check the correction settings. Entered peak areas are retained.")
                self.test.configure(state="disabled")
                return
            if unchanged:
                self.test.configure(state="normal")
                self.show_definition()
                self.status.configure(text="Peak areas retained. Test the correction with the new settings.")
                return
        self.test.configure(state="disabled")
        self.status.configure(text="Settings changed. Generate a new template before testing." if self.table.get_children() else "Enter the formula of the measured ion, including any proton gained or lost. Then generate a template.")

    def invalidate(self):
        """Clear the successful-test state after any change that can affect the correction."""
        self.passed=None
        self.ranges.display([])
        self.commit.configure(state="disabled")
        self.results.delete(*self.results.get_children())
        self.status.configure(text="Run the correction to check this draft before saving.")

    def areas(self):
        """Read areas in the same order as the generated measurement channels."""
        return [self.table.set(i,"Area") for i in self.table.get_children()]

    def finish_cell(self):
        """Commit an edited peak area before moving focus or starting a calculation."""
        if self.cell:
            entry,i=self.cell
            self.cell=None
            value=entry.get().strip()
            entry.destroy()
            if self.table.set(i,"Area")!=value:
                self.table.set(i,"Area",value)
                self.invalidate()

    def edit(self,event=None):
        """Overlay an editable field on the selected area cell; channels themselves are calculated."""
        self.finish_cell()
        i=self.table.identify_row(event.y) if event else self.table.focus()
        if not i or self.busy:
            return
        self.table.selection_set(i)
        self.table.focus(i)
        self.table.see(i)
        self.table.update_idletasks()
        box=self.table.bbox(i,"Area")
        if not box:
            return
        entry=ttk.Entry(self.table)
        self.cell=(entry,i)
        entry.place(x=box[0],y=box[1],width=box[2],height=box[3])
        entry.insert(0,self.table.set(i,"Area"))
        entry.select_range(0,"end")
        entry.focus_set()
        entry.bind("<FocusOut>",lambda e:self.finish_cell())
        entry.bind("<<Paste>>",self.paste)
        entry.bind("<KeyRelease>",lambda e:self.invalidate() if self.cell and entry.get()!=self.table.set(i,"Area") else None)
        def advance(event):
            """Commit the current area and move to the next measurement row."""
            self.finish_cell()
            if self.table.next(i):
                self.table.focus(self.table.next(i))
                self.edit()
            return "break"
        entry.bind("<Return>",advance)
        entry.bind("<Tab>",advance)

    @checked
    def paste(self,event):
        """Accept a single spreadsheet column in channel order without changing the generated channels."""
        if self.busy:
            return "break"
        values=self.clipboard_get().strip("\r\n").splitlines()
        self.finish_cell()
        ids=self.table.get_children()
        offset=self.table.index(self.table.focus()) if self.table.focus() else 0
        if len(values)>len(ids)-offset or any("\t" in v for v in values):
            messagebox.showerror("Peak areas","Paste one column within the available rows.",parent=self)
            return "break"
        for i,value in zip(ids[offset:],values):
            self.table.set(i,"Area",value.strip())
        self.invalidate()
        return "break"

    def _submit(self, operation, arguments, button, status, receive):
        """Keep Tk responsive and publish only a completed, uncancelled calculation."""
        future = self._job.submit(operation, *arguments)
        self._lock(button, status)

        @checked
        def finish(editor):
            self._poll_id = None
            if not future.done():
                self._poll_id = self.after(50, finish, self)
                return
            self._unlock()
            self.status.configure(text="Check the method and test settings.")
            try:
                result, warning = future.result()
            except Exception:
                self._end_worker()
                raise
            receive(result, warning)
        self._poll_id = self.after(40, finish, self)

    @checked
    def run(self,correct):
        """Generate channels or fit test areas off the Tk thread, rejecting obsolete results."""
        if self.busy:
            return
        self.finish_cell()
        self.invalidate()
        rows,options=self.draft(),self.options()
        # A successful fit is tied to a specific draft, isotope table,
        # acquisition and tracer specification. Do not reuse stale channels.
        key=(rows,options)
        areas=self.areas() if correct else None
        if correct:
            require(channel_key(rows,options)==self.generated,"The method or acquisition has changed. Click Generate m/z list again before testing correction.")
        self.show_definition()
        def receive(result, warning):
            """Accept only a completed calculation for this draft."""
            # The GUI may have changed while the worker was running. Discard its
            # result if either the definitions/settings or test areas have changed.
            if key!=(self.draft(),self.options()) or (correct and areas!=self.areas()):
                return
            if not correct:
                result, defaults = result
                # Retain areas by physical channel when regenerating the same
                # template. Never overwrite manual entries with simulated values.
                keep=self.areas() if getattr(self,"template",None)==result else []
                self.template=result
                self.generated=channel_key(rows,options)
                self.table.delete(*self.table.get_children())
                from tkinter.font import nametofont
                font = nametofont("TkDefaultFont")
                for col, values in (("Precursor",[peak(r,"precursor_") for r in result]),
                                    ("MS / product",[peak(r) for r in result]),
                                    ("m/z",[r.get("theoretical_mz","") for r in result])):
                    width = max(font.measure(v) for v in [col]+values)+22
                    self.table.column(col,width=width,minwidth=width)
                for i,row in enumerate(result):
                    self.table.insert("","end",values=(i+1, row.get("fragment") or "MS",peak(row,"precursor_"),peak(row),keep[i] if keep else defaults[i], row.get("theoretical_mz") or row.get("mz","")))
                self.test.configure(state="normal")
                self.status.configure(text=("Existing test areas retained. Replace them if needed." if keep else
                    "Simulated test areas (50% independent labeling per tracer atom). Test correction or replace with your own measured areas."))
            else:
                self.ranges.display(result)
                if self.tabs.index("current") != 1:
                    self.tabs.select(0)
                count=0
                for r in result:
                    value=r["fraction"]
                    count+=value is None
                    self.results.insert("","end",values=(r["quantity"],"—" if value is None else f"{value:.7g}",
                                        "Cannot separate" if value is None else "If present" if r["status"]=="if precursor present" else "Within spectrum" if r["status"]=="within spectrum only" else "Determined"))
                self.status.configure(text=f"{count} of {len(result)} quantities cannot be determined separately. Review the results before saving." if count else "Correction complete. All reported fractions can be determined separately. Review the Method.dat preview before saving.")
                self.test_warning = warning
                if warning:
                    self.status.configure(text=warning)
                self.passed=(key,areas)
                self.commit.configure(state="normal")
        self._submit(_editor_worker.calculate,
                     (rows, options, areas, self.template if correct else None),
                     self.test if correct else self.build,
                     "Testing correction…" if correct else "Generating m/z list…",
                     receive)

    @checked
    def export(self, whole):
        """Export blank measurements for the current draft or the saved database."""
        if self.busy:
            return
        self.finish_cell()
        method = None
        original = None
        if whole:
            require(self.db.path, "Load or save a method first.")
            method, original = self.db.path, self.db.original
            require(method.read_bytes() == original,
                    "The saved method changed on disk. Reload it before exporting.")
            options = self.controls.settings(template=True)
            if any(r.get("derivative") for r in self.db.rows):
                options["database_files"]["Derivatives.dat"] = self.reference_file("Derivatives.dat",method)
            options["tracers"] = list(options["tracers"])
            options["selected"] = self.controls.selected
            rows = None
        else:
            rows, options = self.draft(), self.options()
        # Choose the destination before starting a potentially long operation.
        # Cancelling the file dialog therefore never starts a calculation.
        source = method or self.db.path
        dest = filedialog.asksaveasfilename(parent=self,title="Export blank measurements",
                                            initialdir=source.parent if source else None,
                                            initialfile="Measurements.tsv",defaultextension=".tsv")
        if not dest:
            return
        path = Path(dest).resolve()
        require(path.suffix.lower()==".tsv" and path!=self.db.path and
                all(path!=Path(d["path"]).resolve() for d in self.app.datasets.items),
                "Choose a new TSV file different from the loaded measurements and method.")

        def receive(result, warning):
            if whole:
                require(method.read_bytes() == original,
                        "The saved method changed during export. Reload it and try again.")
            else:
                require((rows, options) == (self.draft(), self.options()),
                        "The method or settings changed during export. Generate the list again.")
            # No output is opened until the complete TSV is available.
            # Publishing the single file safely preserves an existing target
            # if the calculation was stopped or serialization failed.
            self.status.configure(text="Saving measurement template…")
            with staged_outputs(path) as output:
                output.write_bytes(result["text"].encode("utf-8"))
            self.status.configure(text=f"Exported {result['channels']} channels to {path.name}. Test areas were excluded.")

        self._submit(_editor_worker.export_template, (rows, options, method),
                     self.export_stop, "Preparing measurement template…", receive)

    @checked
    def write(self):
        """Commit the exact successfully tested draft to a new or previously loaded method."""
        self.finish_cell()
        rows=self.draft()
        require(self.passed==((rows,self.options()),self.areas()),"Test the current correction before saving.")
        path=self.db.path or filedialog.asksaveasfilename(parent=self,initialfile="Method.dat",defaultextension=".dat")
        if not path:
            return
        old=[r.get("fragment") or "MS" for r in self.db.rows if name(r)==self.old]
        new=[r.get("fragment") or "MS" for r in rows]
        prompt=f"Save {self.get('name')} ({', '.join(new)}) in {path}?"
        if old:
            prompt+=f"\nThis replaces {self.old} ({', '.join(old)})."
        if getattr(self, "test_warning", ""):
            prompt += "\n\nThe trial correction has warnings. Review them before saving:\n" + self.test_warning
        if messagebox.askyesno("Save method",prompt,parent=self):
            self.db.write(self.db.merged(self.old,rows),path)
            self.open_file(path,self.get("name"))
            self.status.configure(text=f"Saved {self.old}. Test areas and correction settings were not written to the method.")

    @checked
    def delete(self):
        """Remove all rows for the selected metabolite from its loaded method after confirmation."""
        if self.old and not self.busy and messagebox.askyesno("Remove metabolite",
            f"Delete {self.old} and all its fragments from {self.db.path}? This also discards the current draft.",parent=self):
            self.db.write(self.db.merged(self.old,[]),self.db.path)
            self.clean=None
            self.open_file(self.db.path)
