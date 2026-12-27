"""Dataset selection, per-file analyser controls and joint correction reports."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv
import tkinter as tk
from tkinter import ttk, messagebox

from ..datasets import correct_datasets
from ..qc import fit_warnings
from ..generalized_corrector import require
from .input_files import locate_method, validate


class DatasetPanel:
    def __init__(self, app, parent):
        self.app = app
        self.items = []
        self.active = None
        self.implicit_isotope = False
        self.combine = tk.BooleanVar(app, True)
        self.add = ttk.Button(
            parent, text="Add measurements…", command=lambda: app.loadData(True)
        )
        self.add.grid(row=0, column=2, sticky="ew", padx=(5, 0))
        self.add.grid_remove()
        self.frame = ttk.Frame(parent)
        self.frame.grid(row=1, column=0, columnspan=3, sticky="ew", pady=3)
        self.frame.columnconfigure(0, weight=1)
        self.table = ttk.Treeview(
            self.frame,
            columns=("File", "Acquisition", "Samples"),
            height=3,
            show="headings",
            selectmode="browse",
        )
        for col, width in zip(self.table["columns"], (200, 165, 100)):
            self.table.heading(col, text=col)
            self.table.column(col, width=width, minwidth=60, stretch=col != "Samples")
        self.table.grid(row=0, column=0, columnspan=2, sticky="ew")
        scroll = ttk.Scrollbar(self.frame, command=self.table.yview)
        scroll.grid(row=0, column=2, sticky="ns")
        self.table.configure(yscrollcommand=scroll.set)
        self.table.bind("<<TreeviewSelect>>", self.select)
        ttk.Checkbutton(
            self.frame,
            text="Combine matching samples and metabolites",
            variable=self.combine,
        ).grid(row=1, column=0, sticky="w")
        ttk.Button(self.frame, text="Remove", command=self.remove).grid(
            row=1, column=1, pady=3
        )
        self.frame.grid_remove()

    def capture(self):
        """Keep raw entry text so switching never discards an unfinished edit."""
        if self.active is None:
            return
        a = self.app
        c = a.method_controls
        self.items[self.active].update(
            files=dict(a.db_files),
            method=c.method,
            stages=[
                (r.high.get(), r.model.get(), r.power.get(), r.ref.get(), bool(r.auto))
                for r in (c.ion, c.q)
            ],
            selected=c.selected,
        )

    def load(self, paths, append=False):
        a = self.app
        self.capture()
        items = [dict(d, files=dict(d["files"])) for d in self.items] if append else []
        original = len(items)
        implicit = self.implicit_isotope or "Isotopes.dat" not in a.db_files
        shared = None if implicit and not append else a.db_files.get("Isotopes.dat")
        for path in paths:
            path = Path(path).resolve()
            require(all(d["path"] != path for d in items), f"Already loaded: {path}")
            files = dict(a.db_files) if not items else {}
            if implicit and not append:
                files.pop("Isotopes.dat", None)
            if shared:
                files["Isotopes.dat"] = shared
            # A method beside the added file takes priority over an earlier
            # explicit choice. With no local method, reuse that choice.
            if (
                items
                and a.db_files.get("Method.dat")
                and not any(
                    p.is_file()
                    and p.name.lower()
                    in ("method.dat", "metabolites.dat", "metabolite.dat")
                    for p in path.parent.iterdir()
                )
            ):
                files["Method.dat"] = a.db_files["Method.dat"]
            method = files.get("Method.dat") or locate_method(
                path, a.baseenv.default_db
            )
            try:
                validate(path, method)
            except ValueError as exc:
                if items and "missing from" in str(exc):
                    from tkinter.filedialog import askopenfilename

                    if not messagebox.askyesno(
                        "Select method",
                        f"{path.name}\n{exc}\nChoose a method for this file?",
                    ):
                        return
                    choice = askopenfilename(title="Select method for " + path.name)
                    if not choice:
                        return
                    method = files["Method.dat"] = Path(choice)
                    validate(path, method)
                else:
                    raise
            with path.open(encoding="utf-8-sig") as stream:
                data = list(csv.DictReader(stream, delimiter="\t"))
            kinds = set()
            for row in data:
                if row.get("fragment") in (None, "", "MS"):
                    kinds.add("MS")
                elif any(
                    row.get(k) for k in ("precursor_mz", "precursor_mz_min")
                ) or row.get("precursor_isotopologue") not in (None, "", "all"):
                    kinds.add("MS/MS selected")
                else:
                    kinds.add("MS/MS all")
            items.append(
                dict(
                    path=path,
                    method=method,
                    files=files,
                    mode=" + ".join(sorted(kinds)),
                    count=len({r["sample"] for r in data}),
                )
            )
            if len(items) > 1:
                items[-1].update(
                    selected="MS/MS selected" in kinds,
                    stages=[(0, "constant", "100000", "200", False)] * 2,
                )
        if not items:
            return
        # Apply the same isotope table to all files, even when each folder
        # contains a local copy. Explicit selections remain global.
        if len(items) > 1:
            from .input_files import reference_file

            shared = shared or reference_file(
                "Isotopes.dat",
                items[0]["method"],
                a.baseenv.default_db,
                items[0]["files"],
            )
            for d in items:
                d["files"]["Isotopes.dat"] = shared
        old = self.items, self.active, a.db_files
        self.items = items
        try:
            self.activate(original, reset=not append)
        except Exception:
            self.items, self.active, a.db_files = old
            raise
        self.implicit_isotope = implicit and len(items) > 1
        self.redraw()

    def activate(self, index, reset=False):
        a = self.app
        d = self.items[index]
        output = a.varOutputPath.get()
        a.db_files = dict(d["files"])
        a._display_measurements(d["path"])
        c = a.method_controls
        if not reset:
            a.varOutputPath.set(output)
        if "stages" in d:
            for row, (high, model, power, ref, _) in zip((c.ion, c.q), d["stages"]):
                row.model.set(model)
                row.power.set(power)
                row.ref.set(ref)
                row.high.set(high)
        self.active = index
        self.capture()
        c.res.configure(
            text=f"Resolution · D{index+1}" if len(self.items) > 1 else "Resolution"
        )
        c.refresh()

    def redraw(self):
        self.table.delete(*self.table.get_children())
        if self.items:
            self.add.grid()
        else:
            self.add.grid_remove()
        if len(self.items) < 2:
            self.frame.grid_remove()
            self.app.method_controls.res.configure(text="Resolution")
            return
        self.frame.grid()
        for i, d in enumerate(self.items):
            self.table.insert(
                "",
                "end",
                iid=str(i),
                values=(f"D{i+1}   {d['path'].name}", d["mode"], d["count"]),
            )
        self.table.selection_set(str(self.active))
        self.table.see(str(self.active))

    def select(self, event=None):
        selection = self.table.selection()
        if not selection or self.active is None or int(selection[0]) == self.active:
            return
        if self.app._thread:
            self.table.selection_set(str(self.active))
            return
        self.capture()
        try:
            self.activate(int(selection[0]))
        except Exception as exc:
            self.app.db_files = self.items[self.active]["files"].copy()
            self.table.selection_set(str(self.active))
            messagebox.showerror("Cannot select measurements", str(exc))

    def remove(self):
        if self.app._thread or len(self.items) < 2:
            return
        self.capture()
        index = self.active
        old = self.items.pop(index)
        if len(self.items) == 1 and self.implicit_isotope:
            self.items[0]["files"].pop("Isotopes.dat", None)
            self.implicit_isotope = False
        try:
            self.activate(min(index, len(self.items) - 1))
        except Exception as exc:
            self.items.insert(index, old)
            self.app.db_files = old["files"].copy()
            messagebox.showerror("Cannot select measurements", str(exc))
        self.redraw()

    def jobs(self):
        self.capture()
        a = self.app
        options = a.method_controls.settings()
        jobs = []
        for i, d in enumerate(self.items):
            job = dict(
                measurements=d["path"],
                method=d["method"],
                database=options["database"],
                database_files={
                    **d["files"],
                    "Isotopes.dat": options["database_files"]["Isotopes.dat"],
                },
            )
            for k, (high, model, power, ref, auto) in zip(
                ("product", "precursor"), d["stages"]
            ):
                if (
                    high
                    and model != "datafile"
                    and not auto
                    and (k == "product" or d["selected"])
                ):
                    try:
                        job[k] = dict(
                            model=model,
                            resolution=float(power),
                            reference=float(ref) if model != "constant" else 200,
                        )
                    except ValueError:
                        raise ValueError(
                            f"D{i+1}: check {k} resolution and reference m/z."
                        ) from None
            jobs.append(job)
        return jobs, options["tracers"]

    def start(self, check):
        a = self.app
        try:
            jobs, tracers = self.jobs()
        except Exception as exc:
            return messagebox.showerror("Check settings", str(exc))
        combine = self.combine.get()
        if (
            not check
            and combine
            and not messagebox.askokcancel(
                "Joint correction",
                "Confirm that matching sample and metabolite names refer to the same material "
                "and that atom numbering agrees across methods. Each dataset has its own intensity scale.",
            )
        ):
            return
        out = None
        if not check:
            root = Path(a.varOutputPath.get())
            out = root / "IsoCor_results"
            i = 1
            while out.exists():
                i += 1
                out = root / f"IsoCor_results_{i}"
        a.cleanLog()
        a.processButon.configure(
            state="disabled", text="Checking…" if check else "Processing…"
        )
        pool = ThreadPoolExecutor(max_workers=1)
        future = pool.submit(
            correct_datasets,
            jobs,
            tracers=tracers,
            combine=combine,
            bounds=not check,
            output=out,
        )
        pool.shutdown(wait=False)
        a._thread = future

        def finish():
            if not future.done():
                return a.after(70, finish)
            a._thread = None
            a.processButon.configure(state="normal", text="Process")
            try:
                report = future.result()
            except Exception as exc:
                a.logger.error(str(exc))
                return messagebox.showerror("Measurements", str(exc))
            if out:
                a.logger.info("Saved results in %s", out)
                if (Path(out) / "Quality_control.html").is_file():
                    a.logger.info("Quality control report: %s", Path(out) / "Quality_control.html")
                else:
                    a.logger.warning("Quality control report could not be saved.")
            else:
                a.logger.info("Check complete. No files written.")
            for message in fit_warnings(report["results"]):
                a.logger.warning(message)
            self.report(report, jobs, combine)

        a.after(70, finish)

    def report(self, report, jobs, combine):
        window = tk.Toplevel(self.app)
        window.title("IsoCor · Measurement comparison")
        window.geometry(f"{min(1130,window.winfo_screenwidth()-60)}x440")
        window.columnconfigure(0, weight=1)
        window.rowconfigure(1, weight=1)
        joined = any(r["dataset"] == "Combined" for r in report["comparison"])
        title = (
            "Matching samples and metabolites were combined."
            if joined
            else (
                "No matching samples and metabolites."
                if combine
                else "Datasets processed separately."
            )
        )
        ttk.Label(
            window,
            text=title + "  Identified precursor fractions and tracer enrichments.",
            padding=8,
        ).grid(sticky="w")
        columns = (
            "Sample",
            "Metabolite",
            "Dataset",
            "Identified",
            "Enrichment",
            "Max. residual",
            "Fit",
        )
        view = ttk.Treeview(window, columns=columns, show="headings")
        for col, width in zip(columns, (95, 134, 110, 110, 136, 140, 270)):
            view.heading(col, text="Fractions" if col == "Identified" else col)
            view.column(col, width=width, minwidth=75)
        view.grid(row=1, column=0, sticky="nsew")
        bar = ttk.Scrollbar(window, command=view.yview)
        bar.grid(row=1, column=1, sticky="ns")
        horizontal = ttk.Scrollbar(window, orient="horizontal", command=view.xview)
        horizontal.grid(row=2, column=0, sticky="ew")
        view.configure(yscrollcommand=bar.set, xscrollcommand=horizontal.set)
        view.tag_configure("combined", background="#dcefe9", foreground="#143f35")
        for r in report["comparison"]:
            view.insert(
                "",
                "end",
                values=(
                    r["sample"],
                    r["metabolite"],
                    r["dataset"],
                    f'{r["identified"]}/{r["total"]}',
                    r["enrichments"] or "—",
                    "—" if r["max_relative_residual"] is None
                    else f'{r["max_relative_residual"]:.3%}',
                    {
                        "nnls": "Single spectrum",
                        "conditional exact": "Exact agreement",
                        "conditional local least squares": "Approximate agreement",
                        "not corrected": "Not corrected",
                    }.get(r["fit"], r["fit"]) if r.get("fit_status") != "partial" else "Partial correction",
                ),
                tags=("combined",) if r["dataset"] == "Combined" else (),
            )
        ttk.Label(
            window,
            text="Maximum absolute residual as a percentage of the corresponding spectrum total.",
            padding=6,
        ).grid(row=3, column=0, sticky="w")
        files = tk.Listbox(window, height=min(4, len(jobs)))
        files.grid(row=4, column=0, sticky="ew", padx=6)
        for i, j in enumerate(jobs, 1):
            files.insert("end", f'D{i}   {j["measurements"]}')
        ttk.Button(window, text="Close", command=window.destroy).grid(
            row=5, column=0, sticky="e", padx=6, pady=5
        )
