"""Tracer and analyser controls shared by MS and MS/MS corrections.

The measurement file determines the acquisition type. The method and
measurement settings determine which global parameters are relevant.
Tk widgets remain in the main window, and computation is performed in a
worker thread so that the interface continues to respond.
"""

import csv, json, os, subprocess, sys, math
import threading
import queue
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from isocor.method import run_method
from isocor.generalized_corrector import require

MODELS = {
    "orbitrap": "Orbitrap",
    "ft-icr": "FT-ICR",
    "constant": "Constant",
    "datafile": "Data file",
}


class ModelBox(ttk.Combobox):
    """Display instrument names while preserving the codes used by the calculation."""
    def get(self):
        """Translate the displayed instrument label into its internal model code."""
        return super().get().lower().replace(" ", "")

    def set(self, value):
        """Display the instrument label for a stored model code."""
        super().set(MODELS.get(value, value))


class ResolutionRow(ttk.Frame):
    """Edit the resolution of one analyser, hiding settings supplied by files."""
    def __init__(self, parent, caption, models, reference):
        """Construct one analyser row and bind changes to its visibility controls."""
        super().__init__(parent)
        self.high = tk.IntVar(self)
        self.power = tk.StringVar(self, value="60000")
        self.ref = tk.StringVar(self, value=reference)
        self.title = ttk.Label(self, text=caption, width=12)
        self.toggle = ttk.Combobox(
            self, values=["Low", "High"], width=5, state="readonly"
        )
        self.toggle.bind(
            "<<ComboboxSelected>>", lambda event: self.high.set(self.toggle.current())
        )
        self.high.trace_add("write", self.refresh)
        self.changed = None
        self.model = ModelBox(
            self, values=[MODELS[k] for k in models], state="readonly", width=9
        )
        self.model.current(0)
        self.model.bind("<<ComboboxSelected>>", self.refresh)
        self.value = ttk.Entry(self, textvariable=self.power, width=8)
        self.reference = ttk.Entry(self, textvariable=self.ref, width=8)
        self.source = ttk.Label(self, foreground="#075d66")
        for i, widget in enumerate(
            [self.title, self.toggle, self.model, self.value, self.reference]
        ):
            widget.grid(row=0, column=i, padx=4, pady=3, sticky="w" if i == 0 else "")
        self.auto = ""
        self.refresh()

    def refresh(self, *args):
        """Update analyser row visibility when the acquisition or model changes."""
        if self.changed:
            self.changed()
        widgets = (self.toggle, self.model, self.value, self.reference)
        if self.auto:
            for w in widgets:
                w.grid_remove()
            self.source.configure(text=self.auto)
            self.source.grid(row=0, column=1, columnspan=4, sticky="w", padx=4)
            return
        self.source.grid_remove()
        for w in widgets:
            w.grid()
        active = bool(self.high.get())
        self.toggle.current(int(active))
        self.model.configure(state="readonly" if active else "disabled")
        for entry, needed in [
            (self.value, self.model.get() != "datafile"),
            (self.reference, self.model.get() in ("orbitrap", "ft-icr")),
        ]:
            if active and needed:
                entry.grid()
            else:
                entry.grid_remove()
        if not active:
            self.model.grid_remove()


class MethodControls:
    """Manage the common file preview, tracer settings and correction operations."""
    def __init__(self, app, options, *, editor=False):
        """Create shared tracer and resolution controls with state independent of the current data."""
        self.editor = editor
        self.on_change = None
        self.app = app
        self.isotope_path = Path(app.baseenv.default_db) / "Isotopes.dat"
        self.isotope_version = self.isotope_path.stat().st_mtime_ns
        self.method = None
        self.selected = self.legacy_ms = self.uses_derivatives = False
        self.extra = []
        self.q_auto = self.product_auto = False
        self.res = ttk.LabelFrame(options, text="Resolution", padding=(6, 5))
        self.res.grid(row=1, column=0, sticky="ew", pady=(9, 0))
        self.q = ResolutionRow(
            self.res, "Precursor (Q1)", ["constant", "orbitrap", "ft-icr"], "200"
        )
        self.ion = ResolutionRow(self.res, "MS ion", app.baseenv.formulas_code, "400")
        self.ion.grid(row=2, column=0, sticky="ew")
        self.high, self.model, self.power, self.ref = (
            self.q.high,
            self.q.model,
            self.q.power,
            self.q.ref,
        )
        app.chVarHR, app.formulaEntered, app.varMass, app.varMZ = (
            self.ion.high,
            self.ion.model,
            self.ion.power,
            self.ion.ref,
        )
        from tkinter.font import nametofont
        from .isocorgui import Tooltip

        self.headings = []
        self.q.changed = self.ion.changed = self.show_headers
        head = ttk.Frame(self.res)
        head.grid(row=0, column=0, sticky="ew")
        for i, (text, w) in enumerate(
            zip(
                ["Ion", "Mode", "Model", "Resolution", "Ref. m/z"],
                [
                    self.ion.title,
                    self.ion.toggle,
                    self.ion.model,
                    self.ion.value,
                    self.ion.reference,
                ],
            )
        ):
            label = ttk.Label(head, text=text)
            self.headings.append(label)
            label.grid(row=0, column=i, padx=4, sticky="w" if not i else "")
            width = (
                max(w.winfo_reqwidth(), nametofont("TkDefaultFont").measure(text)) + 9
            )
            for panel in [head, self.q, self.ion]:
                panel.columnconfigure(i, minsize=width)
            if i == 1:
                Tooltip(
                    label,
                    text="Low groups signals by nominal mass. High uses the resolving power of this stage.",
                )
            if i == 4:
                Tooltip(
                    label,
                    text="Reference m/z at which resolving power was specified by the instrument manufacturer.",
                )
        self.show_headers()
        for row in [self.q, self.ion]:
            for widget, tip in zip(
                [row.toggle, row.model, row.value, row.reference],
                [
                    "Low uses nominal mass classes. High accounts for resolving power.",
                    "Choose how resolution varies with m/z.",
                    "Enter the resolving power at the specified reference m/z.",
                    "Use the reference m/z from the instrument settings.",
                ],
            ):
                Tooltip(widget, text=tip)
        self.tracers = ttk.LabelFrame(
            options, text="Isotopic tracer(s)", padding=(7, 5)
        )
        self.tracers.grid(row=0, column=0, sticky="ew")
        self.tracers.columnconfigure(0, weight=1)
        self.canvas = tk.Canvas(self.tracers, highlightthickness=0, height=1, width=1)
        self.canvas.grid(row=0, column=0, sticky="ew")
        self.bar = ttk.Scrollbar(
            self.tracers, orient="vertical", command=self.canvas.yview
        )
        self.canvas.configure(yscrollcommand=self.bar.set, yscrollincrement=25)
        self.rows = ttk.Frame(self.canvas)
        self.window = self.canvas.create_window(0, 0, anchor="nw", window=self.rows)
        self.canvas.bind(
            "<Configure>",
            lambda e: self.canvas.itemconfigure(self.window, width=e.width),
        )
        self.rows.bind("<Configure>", self.resize)
        self.canvas.bind("<MouseWheel>", self.wheel)
        self.add = ttk.Button(
            self.tracers, text="+ Add tracer", command=self.add_tracer
        )
        self.add.grid(row=1, column=0, sticky="w", pady=(5, 0))
        self.primary = None
        self.res.update_idletasks()
        self.add_tracer()
        if editor:
            self.res.grid(row=0, column=1, sticky="new", padx=(8,0), pady=0)
            self.tracers.grid(sticky="new")
            options.columnconfigure(0, weight=1)
            self.ion.model.configure(values=list(MODELS.values())[:3])
            for stage in (self.ion, self.q):
                for variable in (stage.high, stage.power, stage.ref):
                    variable.trace_add("write", self.notify)
                stage.model.bind("<<ComboboxSelected>>", self.notify, add="+")
            return
        self.ion.model.configure(values=list(MODELS.values())[:3])
        self.preview = ttk.Frame(app.loadbutton.master, width=560, height=213)
        self.preview.grid_propagate(False)
        self.preview.columnconfigure(0, weight=1)
        self.preview.rowconfigure(0, weight=1)
        self.table = ttk.Treeview(self.preview, show="headings", height=10)
        vertical = ttk.Scrollbar(
            self.preview, orient="vertical", command=self.table.yview
        )
        horizontal = ttk.Scrollbar(
            self.preview, orient="horizontal", command=self.table.xview
        )
        self.table.configure(yscrollcommand=vertical.set, xscrollcommand=horizontal.set)
        self.table.grid(row=0, column=0, sticky="nsew")
        vertical.grid(row=0, column=1, sticky="ns")
        horizontal.grid(row=1, column=0, sticky="ew")
        app.loadbutton.master.rowconfigure(2, weight=1)
        self.summary = ttk.Label(self.preview, foreground="#075d66", padding=(2, 6))
        Tooltip(self.summary, text=self.database_paths)
        self.summary.grid(row=2, column=0, columnspan=2, sticky="w")
        self.q_auto = False
        self.product_auto = False

    def notify(self, *args):
        """Notify the parent window when a correction setting changes."""
        if self.on_change:
            self.on_change()

    def show_headers(self):
        """Display only the column headers relevant to at least one active analyser."""
        active = [self.ion] + ([self.q] if self.selected else [])
        high = [
            stage.model.get() for stage in active if not stage.auto and stage.high.get()
        ]
        for label, visible in zip(
            self.headings,
            [
                True,
                any(not stage.auto for stage in active),
                bool(high),
                any(m != "datafile" for m in high),
                any(m in ("orbitrap", "ft-icr") for m in high),
            ],
        ):
            if visible:
                label.grid()
            else:
                label.grid_remove()

    def database_paths(self):
        """Describe the files used for the current correction in the summary tooltip."""
        a = self.app
        method = self.method or a.resolve_method(Path(a.varDatabasePath.get()) / "unused")
        return "\n\n".join([
            "Method — " + ("selected" if "Method.dat" in a.db_files else "automatic") + "\n" + str(method.resolve()),
            "Isotope masses and abundances\n" + str(self.isotope_path.resolve()),
            ("Derivatives — optional\n" + str(a.reference_file("Derivatives.dat", method).resolve())
             if self.uses_derivatives or "Derivatives.dat" in a.db_files
             else "Derivatives — no named derivative in use"),
        ])

    def wheel(self, event):
        """Scroll the tracer controls using the platform-specific wheel event."""
        if self.bar.winfo_ismapped():
            self.canvas.yview_scroll(
                -1 if event.delta > 0 or event.num == 4 else 1, "units"
            )
            return "break"

    def reveal(self, widget):
        """Ensure a purity field receiving keyboard focus is inside the viewport."""
        height = self.rows.winfo_height()
        if height <= self.canvas.winfo_height():
            return
        top = widget.winfo_rooty() - self.rows.winfo_rooty()
        bottom = top + widget.winfo_height() + 3
        start = self.canvas.canvasy(0)
        if top < start:
            self.canvas.yview_moveto(max(0, top - 4) / height)
        elif bottom > start + self.canvas.winfo_height():
            self.canvas.yview_moveto((bottom - self.canvas.winfo_height()) / height)

    def resize(self, event):
        """Limit the height of the tracer pane when many purity fields are needed."""
        height = self.rows.winfo_reqheight()
        limit = max(165, min(310, self.app.winfo_screenheight() - 490))
        if self.editor:
            limit = max(70, min(160, self.app.winfo_screenheight() - 665))
        self.canvas.configure(
            height=min(height, limit), scrollregion=(0, 0, event.width, height)
        )
        if height > limit:
            self.bar.grid(row=0, column=1, sticky="ns")
        else:
            self.bar.grid_remove()
            self.canvas.yview_moveto(0)

    def refresh(self, *args):
        """Refresh the displayed correction options for the current acquisition."""
        self.q.refresh()
        self.ion.refresh()

    def update_choices(self):
        """Offer one tracer per element while keeping each active selection available."""
        rows = [self.primary] + self.extra
        db = self.app.cleanDfIsotopes
        elements = dict(zip(db.subscriptName, db.element))
        used = {elements[item[1].get()] for item in rows}
        for _, combo, _, _ in rows:
            own = elements[combo.get()]
            combo.configure(
                values=[t for t, e in elements.items() if e == own or e not in used]
            )
        self.add.configure(
            state="disabled" if used == set(elements.values()) else "normal"
        )
        return [t for t, e in elements.items() if e not in used]

    def add_tracer(self):
        """Create one tracer row with fractions for every isotope in its database."""
        from .isocorgui import Tooltip

        a = self.app
        db = a.cleanDfIsotopes
        first = self.primary is None
        free = list(db.subscriptName) if first else self.update_choices()
        if not free:
            return
        box = ttk.Frame(self.rows, padding=(0, 3))
        box.pack(fill="x")
        box.columnconfigure(1, weight=1)
        if not first:
            ttk.Separator(box).grid(
                row=0, column=0, columnspan=3, sticky="ew", pady=(0, 7)
            )
        combo = ttk.Combobox(box, width=8, state="readonly")
        combo.set(next((t for t in ("¹³C", "¹⁵N") if t in free), free[0]))
        combo.grid(row=1, column=0, sticky="w", padx=(0, 10))
        natural = tk.IntVar(box)
        check = ttk.Checkbutton(box, text="Correct natural abundance", variable=natural)
        check.grid(row=1, column=1, sticky="w")
        Tooltip(
            check,
            text="Correct for natural isotopes of this tracer element at unlabelled sites.",
        )
        label = ttk.Label(box, text="Purity")
        label.grid(row=2, column=0, sticky="w", pady=(4, 0))
        Tooltip(
            label,
            text="Enter isotope fractions in increasing mass order. For 99% carbon-13, enter 0.01 and 0.99.",
        )
        line = ttk.Frame(box)
        line.grid(row=2, column=1, columnspan=2, sticky="w", pady=(4, 0))
        values = []
        item = (box, combo, natural, values)

        def remove():
            """Remove an additional tracer and update the remaining controls."""
            self.extra.remove(item)
            box.rebuild = None
            box.destroy()
            self.update_choices()
            self.notify()

        natural.trace_add("write", self.notify)

        def rebuild(*args):
            """Rebuild all isotope purity fields for the selected element in isotope mass order."""
            for w in line.winfo_children():
                w.destroy()
            values.clear()
            element = db[db.subscriptName == combo.get()].iloc[0].element
            from tkinter.font import nametofont

            labels = a.baseenv.dfIsotopes[
                a.baseenv.dfIsotopes.element == element
            ].subscriptName
            available = max(
                340, self.res.winfo_reqwidth() - combo.winfo_reqwidth() - 64
            )
            cell = (
                max(nametofont("TkDefaultFont").measure(t) for t in labels)
                + nametofont("TkDefaultFont").measure("0000000")
                + 23
            )
            per_line = max(1, min(3, available // cell))
            for j, r in enumerate(
                a.baseenv.dfIsotopes[
                    a.baseenv.dfIsotopes.element == element
                ].itertuples()
            ):
                v = tk.StringVar(box, value=str(int(r.subscriptName == combo.get())))
                v.trace_add("write", self.notify)
                values.append(v)
                ttk.Label(line, text=r.subscriptName).grid(
                    row=j // per_line, column=2 * (j % per_line), padx=(0, 4)
                )
                entry = ttk.Entry(line, textvariable=v, width=7)
                entry.bind("<FocusIn>", lambda ev: self.reveal(ev.widget))
                Tooltip(
                    entry,
                    text=f"Fraction of {r.subscriptName} in this tracer. All isotope fractions must sum to 1.",
                )
                entry.grid(
                    row=j // per_line, column=2 * (j % per_line) + 1, padx=(0, 12)
                )
            for widget in line.winfo_children():
                for action in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                    widget.bind(action, self.wheel)
            self.update_choices()
            self.notify()

        box.rebuild = rebuild
        if first:
            self.primary = item
            a.isotopictracerCBB = combo
            a.chVarNatAbTracer = natural
            a.purityManager = box
            box.tracer_purity = values
            a.updatePurity = rebuild
        else:
            self.extra.append(item)
            ttk.Button(box, text="Remove", width=8, command=remove).grid(
                row=1, column=2, sticky="e"
            )
        combo.bind("<<ComboboxSelected>>", rebuild)
        rebuild()
        self.rows.update_idletasks()
        self.canvas.yview_moveto(1)

    def sync_isotopes(self, method):
        """Reload isotope data and preserve purities only when isotope lists agree."""
        from .isocordb import EnvComputing

        a = self.app
        path = a.reference_file("Isotopes.dat", method)
        if (
            path.resolve() == self.isotope_path.resolve()
            and getattr(self, "isotope_version", None) == path.stat().st_mtime_ns
        ):
            return
        tmp = EnvComputing()
        tmp.registerIsopotes(path)
        tmp.dfIsotopes = tmp.dfIsotopes.sort_values(["element", "mass"])
        old = []
        for _, combo, natural, values in [self.primary] + self.extra:
            group = a.baseenv.dfIsotopes
            el = group[group.subscriptName == combo.get()].iloc[0].element
            old.append(
                (
                    combo.get(),
                    natural.get(),
                    list(group[group.element == el].name),
                    [v.get() for v in values],
                )
            )
        previous = a.baseenv.dfIsotopes, a.baseenv.dictIsotopes
        a.baseenv.dfIsotopes, a.baseenv.dictIsotopes = tmp.dfIsotopes, tmp.dictIsotopes
        a.addSubcriptingName()
        a.cleanListTracer()
        if a.cleanDfIsotopes.empty:
            a.baseenv.dfIsotopes, a.baseenv.dictIsotopes = previous
            a.cleanListTracer()
            raise ValueError("No selectable tracer in " + str(path))
        self.isotope_path = path
        self.isotope_version = path.stat().st_mtime_ns
        for box, _, _, _ in [self.primary] + self.extra:
            box.rebuild = None
            box.destroy()
        self.primary = None
        self.extra.clear()
        for tracer, natural, labels, values in old:
            if tracer not in set(a.cleanDfIsotopes.subscriptName):
                a.logger.warning(
                    "Tracer %s unavailable in %s. Verify the selected tracers.",
                    tracer,
                    path,
                )
                continue
            self.add_tracer()
            box, combo, flag, inputs = ([self.primary] + self.extra)[-1]
            combo.set(tracer)
            box.rebuild()
            flag.set(natural)
            group = a.baseenv.dfIsotopes
            el = group[group.subscriptName == tracer].iloc[0].element
            if list(group[group.element == el].name) == labels:
                for v, raw in zip(inputs, values):
                    v.set(raw)
            else:
                a.logger.warning(
                    "The isotope list for %s has changed. Check its purity.", tracer
                )
        if self.primary is None:
            self.add_tracer()

    def configure(self, path):
        """Infer the acquisition and resolution controls from the loaded files."""
        a = self.app
        method = a.resolve_method(path)
        self.sync_isotopes(method)
        self.method = method
        a.show_method(method)
        self.selected = False
        tandem = False
        self.q_auto = self.product_auto = False
        if path:
            with open(path, encoding="utf-8-sig") as fp:
                data = list(csv.DictReader(fp, delimiter="\t"))
            tandem = any(r.get("fragment") not in (None, "", "MS") for r in data)
            q = [
                r
                for r in data
                if r.get("precursor_mz")
                or r.get("precursor_mz_min")
                or r.get("precursor_isotopologue") not in (None, "", "all")
            ]
            self.selected = bool(q)
            self.uses_derivatives = any((r.get("derivative") or "").strip() for r in data)
            self.blank_areas = sum(not (r.get("area") or "").strip() for r in data)
            a.datatext.grid_remove()
            self.preview.grid(row=2, column=0, columnspan=3, sticky="nsew")
            self.table.delete(*self.table.get_children())
            headers = {
                "sample": "Sample",
                "metabolite": "Metabolite",
                "fragment": "Fragment",
                "precursor_isotopologue": "Q1",
                "precursor_mz": "Q1 m/z",
                "mz": "m/z",
                "isotopologue": "M+",
                "area": "Area",
                "resolution": "Resolution",
            }
            cols = [k for k in data[0] if any(r.get(k) for r in data)] if data else []
            self.table.configure(columns=cols)
            from tkinter.font import nametofont

            heading = nametofont("TkHeadingFont")
            width = 0
            for k in cols:
                self.table.heading(k, text=headers.get(k, k))
                w = max(
                    heading.measure(headers.get(k, k)) + 18,
                    {
                        "sample": max(
                            78,
                            min(
                                148,
                                max(
                                    (
                                        nametofont("TkDefaultFont").measure(
                                            r.get("sample", "")
                                        )
                                        for r in data[:500]
                                    ),
                                    default=0,
                                )
                                + 14,
                            ),
                        ),
                        "mz": 110,
                        "precursor_mz": 110,
                        "area": 102,
                        "isotopologue": 54,
                    }.get(k, 48),
                )
                width += w
                self.table.column(k, anchor="center", width=w, minwidth=w)
            # The preview has its own horizontal scrollbar. Keep its usual
            # preferred width, but let it shrink to the available screen space.
            available = max(
                240,
                self.app.winfo_screenwidth() - self.res.winfo_reqwidth() - 100
            )
            self.preview.configure(
                width=min(available, max(470, min(630, width + 20)))
            )                                       
            for r in data[:500]:

                def display(k):
                    """Format numbers only for the preview; the actual correction reads the original file."""
                    value = r.get(k, "")
                    try:
                        if k in ("mz", "precursor_mz") and value:
                            return "%.6f" % float(value)
                        if k == "area" and value:
                            return "%.7g" % float(value)
                    except ValueError:
                        pass
                    return value

                self.table.insert("", tk.END, values=[display(k) for k in cols])
            label = "MS"
            if tandem:
                frags = [r for r in data if r.get("fragment") not in (None, "", "MS")]
                label = (
                    ("MS + " if len(frags) != len(data) else "")
                    + "MS/MS · "
                    + (
                        "All precursor masses"
                        if not q
                        else (
                            "Selected precursors"
                            if len(q) == len(frags)
                            else "Mixed selection"
                        )
                    )
                )
            self.summary.configure(
                text=self.method.name
                + "   ·   "
                + label
                + (" · First 500 rows" if len(data) > 500 else "")
            )
            self.q_auto = bool(q) and all(r.get("precursor_resolution") for r in q)
            self.product_auto = (
                bool(self.method)
                and bool(data)
                and all(r.get("resolution") for r in data)
            )
            self.method_power = False
            self.q_method = False
            if self.method:
                with self.method.open(encoding="utf-8-sig") as fp:
                    definitions = list(csv.DictReader(fp, delimiter="\t"))
                self.uses_derivatives |= any(r.get("derivative") for r in definitions)
                # Preserve the original output columns for complete, single-tracer
                # MS tables regardless of the filename used for the method.
                fields = set(data[0])
                classic = {"sample", "metabolite", "derivative", "isotopologue", "area"}
                self.legacy_ms = (
                    fields in (classic, classic | {"resolution"})
                    and not self.blank_areas
                    and ("resolution" not in fields or self.product_auto)
                    and "name" in definitions[0]
                    and set(definitions[0]) <= {"name", "formula", "charge", "inchi"}
                )
                by_ion = {
                    (r.get("name") or r.get("metabolite"), r.get("fragment") or "MS"): r
                    for r in definitions
                }

                def q_fixed(r):
                    """Look up precursor resolving power for the measurement in the method."""
                    d = by_ion.get((r.get("metabolite"), r.get("fragment") or "MS"), {})
                    return d.get("precursor_resolution") or d.get("resolution")

                # If every selected Q1 channel specifies its resolving power,
                # no global Q1 setting is necessary. A mixed file still needs
                # defaults for rows that do not supply a resolution.
                self.q_method = (
                    bool(q)
                    and not self.q_auto
                    and all(q_fixed(r) or r.get("precursor_resolution") for r in q)
                )
                self.q_auto = self.q_auto or self.q_method

                def fixed(r):
                    """Look up product or intact-ion resolving power in the method."""
                    d = by_ion.get((r.get("metabolite"), r.get("fragment") or "MS"), {})
                    return d.get(
                        "fragment_resolution"
                        if r.get("fragment") not in ("", None, "MS")
                        else "resolution"
                    )

                self.method_power = (
                    bool(data)
                    and not self.product_auto
                    and all(fixed(r) or r.get("resolution") for r in data)
                )
                self.product_auto = self.product_auto or self.method_power
        else:
            self.preview.grid_remove()
            a.datatext.grid()
        if self.selected:
            self.q.grid(row=1, column=0, sticky="ew")
        else:
            self.q.grid_remove()
        self.q.auto = (
            ("From method or measurements" if self.q_method else "From measurements")
            if self.q_auto
            else ""
        )
        self.ion.auto = (
            (
                "From method or measurements"
                if self.method_power
                else "From measurements"
            )
            if self.product_auto
            else ""
        )
        self.ion.title.configure(
            text=(
                "MS / product"
                if tandem and len(frags) != len(data)
                else "Product" if tandem else "MS ion"
            )
        )
        self.ion.model.configure(
            values=(list(MODELS.values())[:3] if self.method else list(MODELS.values()))
        )
        if self.method and self.ion.model.get() == "datafile":
            self.ion.model.current(0)
        self.refresh()

    def settings(self, template=False):
        """Validate the current correction settings and convert them to API options."""
        a = self.app
        require(self.isotope_path.stat().st_mtime_ns == self.isotope_version,
                "The isotope table changed. Reload the method or the measurements.")
        tracers = {}
        for _, combo, natural, entries in [
            (
                None,
                a.isotopictracerCBB,
                a.chVarNatAbTracer,
                a.purityManager.tracer_purity,
            )
        ] + self.extra:
            db = a.baseenv.dfIsotopes
            t = db[db.subscriptName == combo.get()].iloc[0]["name"]
            require(t not in tracers, "Choose each tracer only once.")
            tracers[t] = dict(
                natural=bool(natural.get()), purity=[float(v.get()) for v in entries]
            )

            values = tracers[t]["purity"]
            require(
                all(0 <= v <= 1 for v in values) and abs(sum(values) - 1) < 1e-8,
                f"Check {t} purity. Fractions must be between 0 and 1 and sum to 1.",
            )

        def spec(enabled, model, power, ref):
            """Convert an enabled global analyser selection to the numerical correction options."""
            if not enabled or model.get() == "datafile":
                return {}
            return dict(
                resolution=float(power.get()),
                model=model.get(),
                reference=float(ref.get()) if model.get() != "constant" else 200,
            )

        return dict(
            tracers=tracers,
            product=spec(
                a.chVarHR.get() and (template or not self.product_auto),
                a.formulaEntered,
                a.varMass,
                a.varMZ,
            ),
            precursor=spec(
                self.high.get() and (template or (not self.q_auto and self.selected)),
                self.model,
                self.power,
                self.ref,
            ),
            database=a.varDatabasePath.get(),
            database_files={**a.db_files, "Isotopes.dat": self.isotope_path},
        )

    def generate(self, selected=False):
        """Choose a method and destination for the theoretical measurement table."""
        a = self.app
        method = self.method or a.resolve_method(Path(a.varDatabasePath.get()) / "unused")
        if not method:
            name = filedialog.askopenfilename(
                title="Select Method.dat", filetypes=[("Method", "*.dat")]
            )
            if not name:
                return
            method = Path(name)
        dest = filedialog.asksaveasfilename(
            title="Save theoretical measurements",
            initialdir=method.parent,
            initialfile="Measurements.tsv",
            defaultextension=".tsv",
        )
        if (
            dest
            and a.varInputPath.get()
            and Path(dest).resolve() == Path(a.varInputPath.get()).resolve()
        ):
            messagebox.showerror(
                "IsoCor",
                "Choose a template filename different from the loaded measurements.",
            )
            return
        if dest:
            self.start(None, method, Path(dest), selected)

    def start(self, path, method, out, selected=False, check=False):
        """Run correction, checking or template generation without blocking Tk."""
        a = self.app
        if a._thread is not None:
            return
        try:
            require(
                method,
                "Select a method under Databases or place Method.dat beside the measurements.",
            )
            if path is not None:
                require(
                    self.isotope_path.stat().st_mtime_ns == self.isotope_version,
                    "The isotope database has changed. Reload the measurement file.",
                )
            options = self.settings(path is None)
        except Exception as exc:
            messagebox.showerror("IsoCor", str(exc))
            return
        a.cleanLog()
        a.logger.info("Method: %s", method)
        a.logger.info(
            "Generating theoretical measurements…"
            if path is None
            else "Checking measurements…" if check else "Correcting measurements…"
        )
        # The worker must not update Tk widgets. Transfer its result to
        # the GUI thread which polls the queue via after().
        messages = queue.Queue()

        def worker():
            """Execute the correction or template generation without calling Tk."""
            try:
                result = run_method(
                    path, method, None if check else out, selected=selected, **options
                )
                messages.put((None, result))
            except Exception as exc:
                messages.put((str(exc), None))

        def finish():
            """Transfer completed results and exceptions back to the GUI thread."""
            if messages.empty():
                a.after(60, finish)
                return
            err, result = messages.get()
            a._thread = None
            a.processButon.configure(
                text="Process", state="normal" if a.varInputPath.get() else "disabled"
            )
            if err:
                a.logger.error(err)
                messagebox.showerror("IsoCor", err)
            else:
                if path is None:
                    a.logger.info(
                        "Saved %d theoretical channels in %s", len(result), out
                    )
                else:
                    self.report(result, check)
                    if check:
                        a.logger.info("No files written.")
                    else:
                        a.logger.info(
                            "Saved %s and copies of the method and databases.", out
                        )
                        from ..qc import report_path
                        if report_path(out).is_file():
                            a.logger.info("Quality control report: %s", report_path(out))
                        else:
                            a.logger.warning("Quality control report could not be saved.")

        a.processButon.configure(
            text="Checking…" if check else "Processing…", state="disabled"
        )
        import gc

        gc.collect()
        a._thread = threading.Thread(target=worker)
        a._thread.start()
        a.after(60, finish)

    def report(self, result, check):
        """Summarise the joint distributions that can be determined for each ion."""
        log = self.app.logger
        samples = set()
        fragments = set()
        full = partial = unknown = failed = 0
        warnings = []
        for name, items in result.items():
            for sample, fit in items.items():
                samples.add(sample)
                if fit["fit"] == "not corrected":
                    failed += 1
                    for row in fit["channels"]:
                        if row["fragment"] != "MS":
                            fragments.add((name, row["fragment"]))
                    continue
                ions = {"precursor"}
                for row in fit["channels"]:
                    if row["fragment"] != "MS":
                        ions.add("fragment/" + row["fragment"])
                        fragments.add((name, row["fragment"]))
                for ion in sorted(ions):
                    keys = [
                        q
                        for q in fit["quantities"]
                        if q["quantity"].startswith(
                            ion + "/" + fit["tracer_order"][0] + "="
                        )
                        and not q["quantity"].endswith(" marginal")
                    ]
                    if not keys:
                        continue
                    # Assess the complete joint distribution, rather than
                    # marginal enrichments that may be separately identifiable.
                    found = sum(q["fraction"] is not None for q in keys)
                    if found == len(keys):
                        full += 1
                    else:
                        if found:
                            partial += 1
                        else:
                            unknown += 1
                        warnings.append(
                            f"{name}, {sample}, {ion} — {found} of {len(keys)} joint fractions determined. Check channel coverage, resolution and group scales."
                        )
                if fit["matrix"]["warning"] == "ill-conditioned":
                    warnings.append(
                        f"{name}, {sample} — small measurement errors may strongly affect the correction."
                    )
        if getattr(self, "blank_areas", 0):
            warnings.append(
                f"Blank peak areas excluded from the fit — {self.blank_areas}. Measured zeroes were retained."
            )
        from ..qc import fit_warnings
        warnings.extend(fit_warnings(result))
        for warning in warnings:
            log.warning(warning)
        log.info(
            "%s   ·   Samples %d   ·   Analytes %d   ·   Fragments %d",
            "Check complete" if check else "Correction complete",
            len(samples),
            len(result),
            len(fragments),
        )
        (log.warning if warnings else log.info)(
            "Distributions   ·   %d complete   ·   %d partial   ·   %d unresolved",
            full,
            partial,
            unknown,
        )
        if failed:
            log.warning("%d sample analyses not corrected.", failed)

    def open_folder(self, kind):
        """Open the selected directory with the native file manager."""
        a = self.app
        folder = {
            "results": Path(a.varOutputPath.get()),
            "database": self.isotope_path.parent,
            "method": (
                self.method.parent if self.method else Path(a.varDatabasePath.get())
            ),
        }[kind].resolve()
        try:
            require(folder.is_dir(), f"Folder unavailable — {folder}")
            if sys.platform == "win32":
                os.startfile(str(folder))
            else:
                subprocess.Popen(
                    ["open" if sys.platform == "darwin" else "xdg-open", str(folder)]
                )
        except Exception as exc:
            messagebox.showerror("IsoCor", str(exc))

    def snapshot(self):
        """Capture reusable correction settings independently of sample or file paths."""
        def stage(row):
            """Capture the displayed settings, including those hidden by the current acquisition."""
            return dict(
                high=bool(row.high.get()),
                model=row.model.get(),
                resolution=row.power.get(),
                reference=row.ref.get(),
            )

        return dict(
            format="IsoCor settings 1",
            tracers=self.settings()["tracers"],
            product=stage(self.ion),
            precursor=stage(self.q),
        )

    def restore(self, config):
        """Validate saved settings before replacing the current tracer controls."""
        a = self.app
        require(
            config.get("format") == "IsoCor settings 1",
            "Choose an IsoCor correction settings file.",
        )
        db = a.baseenv.dfIsotopes
        names = dict(zip(a.cleanDfIsotopes.name, a.cleanDfIsotopes.subscriptName))
        elements = set()
        tracers = config["tracers"]
        require(isinstance(tracers, dict) and tracers, "Choose at least one tracer.")
        for t, opts in tracers.items():
            require(
                t in names and type(opts["natural"]) is bool,
                "Invalid tracer settings for " + t,
            )
            element = db[db.name == t].iloc[0].element
            require(element not in elements, "Choose one tracer per element.")
            elements.add(element)
            values = opts["purity"]
            require(
                len(values) == len(db[db.element == element])
                and all(0 <= v <= 1 for v in values)
                and abs(sum(values) - 1) < 1e-8,
                "Invalid purity for " + t,
            )
        if config["product"]["model"] == "datafile" and "Data file" not in self.ion.model.cget("values"):
            require(self.product_auto, "This setting requires a resolution column in the measurements.")
            config = dict(config, product=dict(config["product"], model="constant"))
        for key, row in [("product", self.ion), ("precursor", self.q)]:
            d = config[key]
            require(
                type(d["high"]) is bool
                and d["model"] in MODELS
                and MODELS[d["model"]] in row.model.cget("values"),
                "Unsupported resolution model for " + key,
            )
            for field in ("resolution", "reference"):
                value = float(d[field])
                require(math.isfinite(value) and value > 0, "Invalid " + field)
        for box, _, _, _ in self.extra:
            box.rebuild = None
            box.destroy()
        self.extra.clear()
        for i, (name, opts) in enumerate(tracers.items()):
            if i:
                self.add_tracer()
            box, choice, natural, values = self.extra[-1] if i else self.primary
            choice.set(names[name])
            box.rebuild()
            natural.set(opts["natural"])
            for v, value in zip(values, opts["purity"]):
                v.set(str(value))
        for key, row in [("product", self.ion), ("precursor", self.q)]:
            d = config[key]
            row.model.set(d["model"])
            row.power.set(d["resolution"])
            row.ref.set(d["reference"])
            row.high.set(int(d["high"]))
        self.refresh()
        self.canvas.yview_moveto(0)

    def settings_file(self, saving):
        """Save or restore correction settings through the native file chooser."""
        try:
            if saving:
                data = self.snapshot()
                filename = filedialog.asksaveasfilename(
                    title="Save correction settings",
                    initialfile="IsoCor_settings.json",
                    defaultextension=".json",
                    filetypes=[("IsoCor settings", "*.json")],
                )
                if filename:
                    require(
                        Path(filename).suffix.lower() == ".json",
                        "Save settings as JSON.",
                    )
                    Path(filename).write_text(
                        json.dumps(data, indent=2, allow_nan=False), encoding="utf-8"
                    )
                    self.app.logger.info("Saved settings in %s", filename)
            else:
                filename = filedialog.askopenfilename(
                    title="Load correction settings",
                    filetypes=[("IsoCor settings", "*.json")],
                )
                if filename:
                    self.restore(
                        json.loads(Path(filename).read_text(encoding="utf-8-sig"))
                    )
                    self.app.logger.info(
                        "Loaded %s. File-specific resolution values take precedence.",
                        filename,
                    )
        except Exception as exc:
            messagebox.showerror("Correction settings", str(exc))
