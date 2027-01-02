"""Independent acquisition planning window. Only explicit exports write files."""
import json
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from copy import copy, deepcopy
from functools import wraps
from isocor.ui import _editor_worker
from isocor.ui.progress import lock_inputs, unlock_inputs
from isocor.diagnostics import user_error, numeric_input
from pathlib import Path

from isocor.ui.method_controls import MethodControls
from isocor.ui.method_editor import MODES, tree, peak, MethodEditor
from isocor.workflows.method_editor import MethodFile, name
from isocor.ui.widgets import IsotopeControlsMixin, Tooltip
from isocor.workflows.ms_method_design import GOALS
from isocor.acquisition.correction_method import method_rows
from isocor.base import require, composition
from isocor.file_io import read_ion, export_design


def action(fn):
    """Report input errors without losing the candidate list."""
    @wraps(fn)
    def run(self, *args):
        try:
            if self.busy and fn.__name__ != "finish":
                return
            return fn(self,*args)
        except Exception as exc:
            messagebox.showerror("MS method designer",user_error(exc),parent=self)
    return run


def line(parent):
    box = ttk.Frame(parent)
    box.pack(fill="x",pady=4)
    return box


def button(parent, label, command):
    w = ttk.Button(parent,text=label,command=command)
    w.pack(side="left",padx=3)
    return w


def entry(parent,label,width=12,value="",tip=None):
    caption = ttk.Label(parent,text=label)
    caption.pack(side="left",padx=(6,3))
    v = tk.StringVar(parent,value)
    widget = ttk.Entry(parent,width=width,textvariable=v)
    widget.pack(side="left")
    if tip:
        for w in (caption, widget):
            Tooltip(w, text=tip)
    return v


def choice(parent,values,width=18):
    w = ttk.Combobox(parent,state="readonly",values=values,width=width)
    w.pack(side="left",padx=4)
    if values:
        w.current(0)
    return w


def stage(spec):
    """Convert analyser settings to the format used by the shared correction controls."""
    return dict(high=bool(spec),model=spec.get("model","constant"),
                resolution=str(spec.get("resolution",60000)),reference=str(spec.get("reference",200)))


class Designer(IsotopeControlsMixin,tk.Toplevel):
    def __init__(self,app):
        super().__init__(app.master)
        self.app = app
        self.title("IsoCor · MS method designer")
        self.geometry(f"{min(1180,self.winfo_screenwidth()-40)}x{min(760,self.winfo_screenheight()-80)}")
        self.parts, self.candidates, self.metadata = [], [], {}
        self.report = None
        self.busy = False
        self._job = _editor_worker.CalculationProcess()
        self._poll_id = None
        self.revision = 0
        self.baseenv = copy(app.baseenv)
        self.cleanDfIsotopes = app.cleanDfIsotopes
        self.db_files = dict(app.db_files)
        self.logger = app.logger
        self.varDatabasePath = tk.StringVar(self, value=app.varDatabasePath.get())
        self.tabs = ttk.Notebook(self)
        self.tabs.pack(fill="both",expand=True,padx=10,pady=8)
        def page(title):
            w = ttk.Frame(self.tabs,padding=10)
            self.tabs.add(w,text=title)
            return w
        molecule = page("Molecule and fragments")
        plans = page("Acquisitions")
        options = page("Objectives and simulations")
        self.results = page("Results")
        bar = line(molecule)
        button(bar,"Load Method.dat…",self.load)
        self.metabolite = choice(bar,[],26)
        self.metabolite.bind("<<ComboboxSelected>>",self.select_ion)
        ttk.Label(bar,text="Only ion definitions are imported. Set resolution in Acquisitions.").pack(side="left")
        bar = line(molecule)
        self.ion = {k:entry(bar,title,w,default,tip) for k,title,w,default,tip in (
            ("name","Metabolite",18,"","Name identifying the metabolite. You may define an ion without loading Method.dat."),
            ("formula","Ion formula",17,"","Elemental formula of the ion, excluding any separately specified derivative."),
            ("charge","Charge",5,"1","Signed integer ion charge, e.g. +1 or -2."),
            ("derivative_formula","Derivative formula",16,"","Optional formula of the non-labelable derivative. Leave blank if absent."))}
        ttk.Label(molecule,text="Candidate products · use the same precursor numbering for every fragment").pack(anchor="w",pady=(15,4))
        bar = line(molecule)
        self.fragment = {k:entry(bar,title,w,default,tip) for k,title,w,default,tip in (
            ("fragment","Name",10,"","Unique name of the product ion."),
            ("fragment_formula","Formula",12,"","Elemental formula of the product ion, excluding any separate derivative."),
            ("fragment_charge","Charge",4,"1","Signed integer charge of the product."),
            ("atoms","Retained atoms",18,"","Retained tracer atom positions, e.g. C2-5,N1. Use the same precursor numbering for every fragment."),
            ("fragment_derivative","Derivative",10,"","Optional formula of the non-labelable derivative retained in the product."))}
        bar = line(molecule)
        for label,op in (("Add fragment","add"),("Update selected","update"),("Remove selected","remove")):
            button(bar,label,lambda op=op:self.modify(op,True))
        button(bar,"Next · acquisitions",lambda:self.tabs.select(plans))
        self.ft = tree(molecule,{"Fragment":120,"Formula":140,"Charge":65,"Retained atoms":220,"Derivative":120})
        self.ft.bind("<<TreeviewSelect>>",self.edit_fragment)
        shared = ttk.Frame(plans)
        shared.pack(fill="x")
        self.controls = MethodControls(self,shared,editor=True)
        self.controls.isotope_path = app.method_controls.isotope_path
        self.controls.isotope_version = app.method_controls.isotope_version
        cfg = app.method_controls.snapshot()
        if cfg["product"]["model"]=="datafile":
            cfg["product"] = stage({})
        self.controls.restore(cfg)
        bar = line(plans)
        self.mode = choice(bar,MODES,29)
        self.mode.bind("<<ComboboxSelected>>",self.refresh)
        Tooltip(self.mode, text="Choose MS, MS/MS with all precursors transmitted, or MS/MS with precursor selection.")
        self.part = choice(bar,[],14)
        Tooltip(self.part, text="Select a previously defined product for the MS/MS acquisition.")
        self.label = entry(bar,"Candidate name",22,tip="Optional descriptive name to distinguish candidate acquisitions.")
        self.qbar = line(plans)
        self.windows = entry(self.qbar,"Q1 limits (low:high, …) or leave blank",30,
                             tip="Optional precursor isolation intervals in m/z, e.g. 37.9:38.1,38.9:39.1. The upper limit is excluded. Leave blank for automatic precursor selection.")
        self.separate = tk.BooleanVar(self)
        separate = ttk.Checkbutton(self.qbar,text="Independent scale per Q1 spectrum",variable=self.separate)
        separate.pack(side="left",padx=8)
        Tooltip(separate, text="Select if each precursor spectrum has its own normalization or response scale. Relative precursor abundances may then not be recoverable.")
        bar = line(plans)
        self.scan = entry(bar,"Optional resolution scan (comma-separated)",28,
                          tip="Compare the isotopic information recovered at several resolving powers, e.g. 10000,30000,60000.")
        self.stage = choice(bar,["MS / product","Precursor"],15)
        Tooltip(self.stage, text="Choose which analyser's resolving power is varied in the scan.")
        self.omit = entry(bar,"Omit rows",10,tip="Optional comma-separated row numbers of theoretical measurements to exclude, e.g. 2,5.")
        bar = line(plans)
        for label,op in (("Add candidate","add"),("Duplicate","duplicate"),("Update selected","update"),("Remove selected","remove")):
            button(bar,label,lambda op=op:self.modify(op,False))
        button(bar,"Next · objectives",lambda:self.tabs.select(options))
        self.ct = tree(plans,{"ID":45,"Name":190,"Acquisition":245,"Fragment":80,"Q1":100,"MS / product":100,"Scale":95})
        self.ct.bind("<<TreeviewSelect>>",self.edit_candidate)
        ttk.Label(plans,text="Tracer settings apply to all candidates. Use Add or Update to store acquisition changes.").pack(anchor="w")
        self.goals = {}
        # Explain the isotopic quantities in the same terms as the results
        # and documentation, with examples for multiple-isotope labeling.
        goal_tips = {
            "joint": "Fractions of precursor molecules with each combination of tracer counts, e.g. two 13C and one 15N atom.",
            "nominal": "Precursor fractions grouped by nominal mass shift. For 13C and 15N, M+1 combines one 13C or one 15N substitution.",
            "enrichment": "Mean fraction of atoms of each tracer element occupied by the tracer isotope, e.g. mean 13C enrichment.",
            "marginal": "Distribution of the number of labels from one tracer, summed over all counts of the other tracers. For example, the 13C distribution regardless of 15N labeling.",
            "fragment": "Fractions of each defined product ion with each combination of tracer counts, regardless of precursor labeling.",
            "conditional": "Product isotopologue fractions among molecules with a specified precursor isotope composition. The corresponding precursor must be present."
        }
        for k,title in GOALS.items():
            v = self.goals[k] = tk.BooleanVar(self,k=="joint")
            check = ttk.Checkbutton(options,text=title,variable=v)
            check.pack(anchor="w")
            Tooltip(check, text=goal_tips[k])
        self.custom = entry(line(options),"Additional exact quantity names (separate with |)",42,
                            tip="Specify individual quantities using their exact names from the Identifiability table. Separate names with |.")
        self.combine = entry(line(options),"Combine candidates by ID, e.g. 1+2, 1+3",26,
                             tip="Evaluate complementary acquisitions jointly, allowing each acquisition its own signal scale.")
        self.flags = {}
        for k,title,tip in (
            ("suggest","Suggest complementary acquisitions by testing all pairs",
             "Test pairs of stored acquisitions to find combinations that recover additional selected quantities."),
            ("reduce","Find a reduced set of channels for each design",
             "Find fewer measurements while preserving the selected quantities determined in all three simulated patterns."),
            ("bounds","Calculate ranges compatible with noiseless simulated areas",
             "For quantities not uniquely determined, calculate their compatible lower and upper limits. This can take time for large designs.")):
            v = self.flags[k] = tk.BooleanVar(self)
            check = ttk.Checkbutton(options,text=title,variable=v,command=self.invalidate)
            check.pack(anchor="w",pady=3)
            Tooltip(check, text=tip)
        bar = line(options)
        self.budget = entry(bar,"Channel budget (optional)",7,tip="Maximum number of measurements desired for a design.")
        self.repeats = entry(bar,"Noise simulations per pattern",6,"0",tip="Number of independent noisy simulations for each labeling pattern. Zero skips the noise test.")
        self.cv = entry(bar,"Area CV (%)",6,"5",tip="Relative standard deviation of simulated peak areas, expressed as a percentage.")
        self.seed = entry(bar,"Seed",8,"42",tip="Random seed for reproducible labeling patterns and noise simulations.")
        ttk.Label(options,wraplength=790,text="Each design is tested on three simulated labeling patterns. "
                  "Use zero simulations to skip the noise test. Reduction preserves the selected quantities "
                  "determined in all three patterns. Verify precision experimentally.").pack(anchor="w",pady=12)
        top = line(self.results)
        self.selected = choice(top,[],28)
        self.selected.bind("<<ComboboxSelected>>",self.show)
        button(top,"Open in correction method editor",self.transfer)
        button(top,"Export report and m/z lists…",self.export)
        ttk.Label(self.results,text="Determined across three simulated patterns. Ranges and noise estimates refer to the full design.").pack(anchor="w")
        notebook = ttk.Notebook(self.results)
        notebook.pack(fill="both",expand=True,pady=6)
        self.views = []
        for title,columns in (
            ("Comparison",{"Design":210,"Determined":110,"Channels":90,"Retained":85,"Within budget":120,"Failed / partial":110}),
            ("Identifiability",{"Pattern":70,"Quantity":350,"Determined":100,"True":90,"Lower":90,"Upper":90}),
            ("Resolution",{"ID":60,"Stage":100,"Resolution":105,"Channels":95,"Determined":100,"Quantities":390}),
            ("Robustness",{"Pattern":70,"Quantity":300,"Estimates":85,"True":80,"Mean":80,"SD":80,"RMSE":80}),
            ("Measurements",{"ID":50,"Row":55,"Q1":175,"MS / product":175,"Target m/z":200,"Retained":90,"Isotope IDs":230,"Natural Q1":110,"Natural MS / product":170}),
            ("Suggestions",{"Start":90,"Combination":160,"Additional quantities":520})):
            frame = ttk.Frame(notebook)
            notebook.add(frame,text=title)
            self.views.append(tree(frame,columns))
        bottom = line(self)
        self.run = button(bottom,"Evaluate acquisitions",self.evaluate)
        self.activity = ttk.Progressbar(bottom, mode="indeterminate", length=90)
        Tooltip(self.run, text=lambda: "Stop the current evaluation." if self.busy else
                self._missing_input() or "Compare the isotopic information provided by the stored acquisitions.")
        self.status = ttk.Label(bottom,text="Define an ion, then add acquisitions.",wraplength=760)
        self.status.pack(side="left",padx=6)
        self.controls.on_change = self.invalidate
        self.views[0].bind("<Double-1>",self.inspect_design)
        for v in [*self.ion.values(), *self.goals.values(),
                  self.custom,self.combine,self.budget,self.repeats,self.cv,self.seed]:
            v.trace_add("write",self.invalidate)
        self.refresh()
        self.invalidate()

    def inspect_design(self,event):
        """Open the quantity view for the selected acquisition on double-click."""
        view = self.views[0]
        row = view.identify_row(event.y)
        if row:
            self.selected.current(view.index(row))
            self.show()
            view.master.master.select(1)

    def _missing_input(self):
        """Check inexpensive prerequisites without constructing a correction model."""
        if not self.ion["name"].get().strip():
            return "Enter a metabolite name in Molecule and fragments."
        try:
            if not composition(self.ion["formula"].get().strip()):
                raise ValueError
        except ValueError:
            return "Enter a valid ion formula in Molecule and fragments."
        try:
            if not int(self.ion["charge"].get()):
                raise ValueError
        except ValueError:
            return "Enter a nonzero signed integer charge in Molecule and fragments."
        if not self.candidates:
            return "Add at least one candidate in Acquisitions."
        if not any(v.get() for v in self.goals.values()) and not any(
                s.strip() for s in self.custom.get().split("|")):
            return "Select at least one quantity in Objectives and simulations."
        return ""

    def _refresh_run(self):
        """Enable evaluation only when a design is ready. Never disable Stop."""
        if not self.busy:
            missing = self._missing_input()
            self.run.state(["disabled"] if missing else ["!disabled"])
            return missing

    def invalidate(self,*args):
        """Mark a report obsolete when the design changes."""
        self.revision += 1
        self.report = None
        self.tabs.tab(self.results,state="disabled")
        if not self.busy:
            self.status.configure(text=self._refresh_run() or
                                  "Evaluate the stored acquisitions to see results.")

    def refresh(self,*args):
        """Expose only analyser and fragment controls relevant to the acquisition mode."""
        mode = self.mode.current()
        self.controls.selected = mode==2
        if mode==2:
            self.controls.q.grid(row=1,column=0,sticky="ew")
            self.qbar.pack(after=self.mode.master,fill="x")
        else:
            self.controls.q.grid_remove()
            self.qbar.pack_forget()
            self.stage.current(0)
        self.part.configure(state="readonly" if mode else "disabled")
        self.controls.ion.title.configure(text="Product" if mode else "MS ion")
        self.controls.refresh()

    @action
    def load(self):
        """Open a method file and populate the list of available ions."""
        path = filedialog.askopenfilename(parent=self,title="Select Method.dat")
        if path:
            self.db = MethodFile(path)
            names = list(dict.fromkeys(name(r) for r in self.db.rows))
            require(names,"Empty method.")
            self.metabolite.configure(values=names)
            self.metabolite.current(0)
            self.select_ion()

    @action
    def select_ion(self,*args):
        """Load an ion and its atom mappings, clearing unrelated acquisition candidates."""
        p = self.db.path
        data = read_ion(p,self.metabolite.get(),self.reference_file("Isotopes.dat",p),
                        self.reference_file("Derivatives.dat",p))
        self.controls.sync_isotopes(p)
        self.metadata = data["ion"]
        for k,v in self.ion.items():
            v.set(self.metadata[k])
        self.parts = data["fragments"]
        self.candidates.clear()
        self.combine.set("")
        for k,v in self.fragment.items():
            v.set("1" if k=="fragment_charge" else "")
        self.redraw()

    def redraw(self):
        """Update the fragment and acquisition tables from their stored definitions."""
        self.invalidate()
        self.ft.delete(*self.ft.get_children())
        self.ct.delete(*self.ct.get_children())
        for f in self.parts:
            self.ft.insert("","end",values=[f.get(k,"") for k in self.fragment])
        self.part.configure(values=[f["fragment"] for f in self.parts])
        self.part.set(self.parts[0]["fragment"] if self.parts else "")
        for i,c in enumerate(self.candidates,1):
            self.ct.insert("","end",values=(f"A{i}",c["name"] or "—",MODES[("MS","all","selected").index(c["mode"])],
                c.get("fragment",""),"Windows" if c.get("windows") else c["precursor"].get("resolution","Low") if c["mode"]=="selected" else "—",
                c["product"].get("resolution","Low"),"Per Q1" if c["separate"] else "Shared"))

    def edit_fragment(self,*args):
        """Copy a selected fragment definition into the editable fields."""
        if not self.busy and self.ft.selection():
            r = self.parts[self.ft.index(self.ft.selection()[0])]
            for k,v in self.fragment.items():
                v.set(r.get(k,""))

    @action
    def edit_candidate(self,*args):
        """Load a stored row into the form. It remains unchanged until Update."""
        if not self.ct.selection():
            return
        c = self.candidates[self.ct.index(self.ct.selection()[0])]
        self.mode.current(("MS","all","selected").index(c["mode"]))
        self.part.set(c["fragment"] or (self.parts[0]["fragment"] if self.parts else ""))
        self.label.set(c["name"])
        self.separate.set(c["separate"])
        self.omit.set(",".join(map(str,c["omit"])))
        self.windows.set(", ".join(f"{a}:{b}" for a,b in c["windows"]))
        self.scan.set(", ".join(map(str,c["scan"])))
        self.stage.current(int(c["stage"]=="precursor"))
        for key,row in (("product",self.controls.ion),("precursor",self.controls.q)):
            spec = stage(c[key])
            row.model.set(spec["model"])
            row.high.set(int(spec["high"]))
            row.power.set(spec["resolution"])
            row.ref.set(spec["reference"])
        self.refresh()

    @action
    def modify(self,op,fragment):
        """Apply add, update, duplicate or removal to the selected definition."""
        table,items = (self.ft,self.parts) if fragment else (self.ct,self.candidates)
        index = table.index(table.selection()[0]) if table.selection() else None
        require(op=="add" or index is not None,"Select a row first.")
        if op=="remove":
            if fragment:
                require(not any(c["fragment"]==items[index]["fragment"] for c in self.candidates),
                        "Remove the acquisitions using this fragment first.")
            else:
                self.combine.set("")
            items.pop(index)
        elif op=="duplicate":
            items.append(deepcopy(items[index]))
        else:
            if fragment:
                item = {k:v.get().strip() for k,v in self.fragment.items()}
                require(item["fragment"] and item["fragment_formula"],"Provide a fragment and formula.")
                require(all(f["fragment"]!=item["fragment"] or (op=="update" and j==index)
                            for j,f in enumerate(items)), "Duplicate fragment.")
                if op=="update":
                    old = items[index]
                    for c in self.candidates:
                        if c["fragment"]==old["fragment"]:
                            c["fragment"]=item["fragment"]
                    item = dict(old,**item)
                    if any(item.get(k)!=old.get(k) for k in ("fragment_formula","fragment_charge","fragment_derivative","atoms")):
                        item.pop("fragment_mz",None)
                        item.pop("fragment_inchi",None)
            else:
                opt = self.controls.settings()
                mode = self.mode.current()
                require(not mode or self.part.get(),"Add a fragment on the first tab.")
                windows = [list(map(float,w.split(":"))) for w in self.windows.get().split(",") if w.strip()] if mode==2 else []
                require(all(len(w)==2 for w in windows),"Use low:high for each window.")
                item = dict(mode=("MS","all","selected")[mode],name=self.label.get().strip(),
                    fragment=self.part.get() if mode else "",product=opt["product"],precursor=opt["precursor"],
                    omit=[int(s) for s in self.omit.get().split(",") if s.strip()],
                    windows=windows,separate=mode==2 and self.separate.get(),
                    scan=[float(s) for s in self.scan.get().split(",") if s.strip()],
                    stage="precursor" if self.stage.current() else "product")
            if op=="add":
                items.append(item)
            else:
                items[index]=item
        self.redraw()

    @action
    def evaluate(self):
        """Freeze all Tk inputs and discard obsolete worker results after edits."""
        if self.busy:
            return
        missing = self._refresh_run()
        if missing:
            self.status.configure(text=missing)
            return
        self.invalidate()
        ion = dict(self.metadata,**{k:v.get().strip() for k,v in self.ion.items()})
        if any(ion[k]!=self.metadata.get(k,ion[k]) for k in ("formula","charge","derivative_formula")):
            for k in ("mz","inchi","molecule_id"):
                ion.pop(k,None)
        data = self.controls.settings()
        from isocor.file_io import read, isotope_table
        db = isotope_table(read(self.controls.isotope_path,","))
        plan = dict(ion=ion,isotopes=db,tracers=data["tracers"],fragments=deepcopy(self.parts),
            candidates=deepcopy(self.candidates), goals=[k for k,v in self.goals.items() if v.get()]+
            [s.strip() for s in self.custom.get().split("|") if s.strip()],
            combinations=[[int(i.strip().lstrip("A")) for i in s.split("+")] for s in self.combine.get().split(",") if s.strip()],
            repeats=int(self.repeats.get()),cv=numeric_input(self.cv.get(), "Simulation CV (%)")/100,seed=int(self.seed.get()),
            budget=int(self.budget.get()) if self.budget.get().strip() else None,
            **{k:v.get() for k,v in self.flags.items()})
        revision = self.revision
        future = self._job.submit(_editor_worker.evaluate, plan)
        self.busy=True
        self._locked = lock_inputs([self.tabs, self.run.master], [self.run])
        self.run.configure(text="Stop", command=self.stop)
        self.activity.pack(side="left", padx=5, after=self.run)
        self.activity.start(40)
        self.status.configure(text="Comparing acquisitions…")
        @action
        def finish(window):
            self._poll_id = None
            if not future.done():
                self._poll_id = self.after(60,finish,self)
                return
            self._unlock()
            if self.revision != revision:
                return
            self.status.configure(text="Check the inputs and evaluate again.")
            try:
                self.report=future.result()
            except Exception:
                self._job.stop()
                raise
            results=self.report["results"]
            self.selected.configure(values=[r["name"] for r in results])
            self.selected.current(0)
            self.tabs.tab(self.results,state="normal")
            self.tabs.select(self.results)
            self.show()
            self.status.configure(text="Select a design above to inspect its quantities and channels.")
        self._poll_id = self.after(60,finish,self)

    def _unlock(self):
        self.activity.stop()
        self.activity.pack_forget()
        unlock_inputs(self._locked)
        self.run.configure(text="Evaluate acquisitions", command=self.evaluate)
        self.busy = False
        self._refresh_run()

    def stop(self):
        """Immediately terminate read-only evaluation; preserve the design."""
        if self.busy:
            if self._poll_id is not None:
                self.after_cancel(self._poll_id)
                self._poll_id = None
            self._job.stop()
            self._unlock()
            self.status.configure(text="Evaluation stopped. Your acquisitions are unchanged.")

    def destroy(self):
        if self._poll_id is not None:
            self.after_cancel(self._poll_id)
            self._poll_id = None
        self._job.close()
        super().destroy()

    def show(self,*args):
        """Refresh per-design details alongside the complete comparison."""
        if not self.report:
            return
        for view in self.views:
            view.delete(*view.get_children())
        def add(i,*values):
            self.views[i].insert("","end",values=["—" if v is None else f"{v:.6g}" if isinstance(v,float) else str(v) for v in values])
        for r in self.report["results"]:
            add(0,r["name"],f'{r["identified"]} / {r["total"]}',r["channels"],len(r["retained"]),r["within_budget"],r["failed"])
        result=self.report["results"][self.selected.current()]
        for d in result["details"]:
            add(1,d["pattern"],d["quantity"],d["determined"],d["theoretical"],d["lower"],d["upper"])
            add(3,d["pattern"],d["quantity"],d["estimates"],d["theoretical"],d["mean"],d["sd"],d["rmse"])
        for s in self.report["scans"]:
            add(2,s["candidate"],s["stage"],s["resolution"],s["channels"],s["identified"],", ".join(s["quantities"]))
        for j,(key,n) in enumerate(result["references"],1):
            row=self.report["measurements"][int(key[1:])-1][n-1]
            add(4,key,n,peak(row,"precursor_"),peak(row),row.get("theoretical_mz") or row.get("mz"),
                j in result["retained"],row["isotopic_inchi"],*self.report["background"][int(key[1:])-1][n-1])
        for s in self.report["additions"]:
            add(5,s["candidate"],f'Restore full row {s["full_row"]}',", ".join(s["gained"]))
        for s in self.report["suggestions"]:
            add(5,s["start"],s["combination"],", ".join(s["gained"]))

    @action
    def transfer(self):
        """Create an independent unsaved draft, subject to normal editor checks."""
        i=self.selected.current()
        require(0<=i<len(self.candidates),"Open each component of a combination separately.")
        p=self.report["plan"]
        c=p["candidates"][i]
        require(not c["windows"] and not c["separate"] and not c["omit"],
                "Use the exported files for omitted channels, isolation windows or independent Q1 scales.")
        config=dict(format="IsoCor settings 1",tracers=p["tracers"],product=stage(c["product"]),precursor=stage(c["precursor"]))
        ed=MethodEditor(self.app,config)
        ed.controls.sync_isotopes(getattr(getattr(self,"db",None),"path",ed.initial_method))
        ed.db.rows=method_rows(p,i+1)
        ed.reset(p["ion"]["name"])
        ed.vars["mode"].set(MODES[("MS","all","selected").index(c["mode"])])
        ed.old=None
        ed.db.rows=[]
        ed.remove.configure(state="disabled")
        ed.commit.configure(text="Create method…")
        ed.changed()

    @action
    def export(self):
        """Write an independent design folder without overwriting earlier reports."""
        path=filedialog.askdirectory(parent=self,title="Choose a parent folder for a new design folder")
        if path:
            root=Path(path)/"IsoCor_design"
            n=1
            while root.exists():
                n+=1
                root=Path(path)/f"IsoCor_design_{n}"
            export_design(self.report,root)
            self.status.configure(text=f"Saved in {root}")
