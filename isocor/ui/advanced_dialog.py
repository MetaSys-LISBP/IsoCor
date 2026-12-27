"""Optional advanced workflow launched from the existing File menu."""

import json
from pathlib import Path
from .input_files import design_message
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from isocor.advanced import run, save, export, load


def show(root):
    """Open the optional JSON workflow for templates and custom instrument responses."""
    # This optional dialog handles JSON configurations, including
    # custom transmission profiles. Loading a batch in the main window
    # does not require the user to visit it.
    win = tk.Toplevel(root)
    win.title("IsoCor · Multiple tracers and MS/MS")
    cfg = tk.StringVar(win)
    data = tk.StringVar(win)
    selected = tk.BooleanVar(win)
    bounds = tk.BooleanVar(win)

    def browse(v):
        path = filedialog.askopenfilename(parent=win)
        if path:
            v.set(path)

    for i, (label, v) in enumerate(
        [("GeneralizedMetaboliteCorrector JSON", cfg), ("Measurements TSV", data)]
    ):
        ttk.Label(win, text=label).grid(row=i, column=0, padx=10, pady=8)
        ttk.Entry(win, textvariable=v, width=48).grid(row=i, column=1)
        ttk.Button(win, text="Browse…", command=lambda v=v: browse(v)).grid(
            row=i, column=2, padx=8
        )
    ttk.Checkbutton(
        win, text="Generate selected precursor transitions", variable=selected
    ).grid(row=2, column=1, sticky="w")
    ttk.Checkbutton(
        win, text="Calculate bounds for ambiguous fractions", variable=bounds
    ).grid(row=3, column=1, sticky="w")

    def execute(action):
        """Use the same acquisition model as the CLI for every action."""
        try:
            # The three actions follow the button order below. Only correction
            # requires peak areas. Assessment needs channel labels, while template
            # generation needs only the chemistry and instrument description.
            result = run(
                cfg.get(),
                data.get(),
                action == 0,
                selected.get(),
                bounds.get(),
                action == 1,
            )
            path = filedialog.asksaveasfilename(
                parent=win, defaultextension=".json" if action else ".tsv"
            )
            if not path:
                return
            if action == 0:
                save(path, result)
            elif action == 2:
                export(path, result)
            else:
                Path(path).write_text(
                    json.dumps(result, indent=2, allow_nan=False), encoding="utf-8"
                )
            msg = ["Saved " + path]
            if action == 2:
                for sample, out in result.items():
                    # A quantity can be ambiguous even when the fit is excellent.
                    # Report missing fractions separately from numerical warnings.
                    n = sum(q["fraction"] is None for q in out["quantities"])
                    msg.append(
                        "%s · %d quantities withheld %s"
                        % (sample, n, "")
                    )
            if action == 1:
                msg.append(
                    str(
                        design_message(result["diagnostics"])
                    )
                )
            messagebox.showinfo("IsoCor", "\n".join(msg), parent=win)
        except Exception as exc:
            messagebox.showerror("IsoCor", str(exc), parent=win)

    for i, label in enumerate(["Template…", "Assess design…", "Correct…"]):
        ttk.Button(win, text=label, command=lambda i=i: execute(i)).grid(
            row=4, column=i, pady=12, padx=8
        )
    ttk.Button(win, text="New experiment…", command=lambda: editor(win, cfg)).grid(
        row=5, column=0, pady=8
    )
    ttk.Label(
        win, text="Save corrections as JSON for diagnostics or TSV for fractions."
    ).grid(row=5, column=1, columnspan=2)


def editor(parent, target):
    """Collect optional ion properties and tracer settings for one precursor."""
    win = tk.Toplevel(parent)
    win.title("New experiment")
    fields = {}
    for i, (name, default) in enumerate(
        [
            ("Ion formula", ""),
            ("Derivative", ""),
            ("Override m/z (optional)", ""),
            ("Charge", "1"),
            ("Resolution", ""),
            ("Model", "constant"),
            ("Reference m/z", "200"),
            ("Fragments.dat", ""),
        ]
    ):
        ttk.Label(win, text=name).grid(row=i, column=0, padx=10, pady=4, sticky="w")
        v = fields[name] = tk.StringVar(win, value=default)
        ttk.Entry(win, textvariable=v, width=32).grid(row=i, column=1, columnspan=2)

    def browse():
        p = filedialog.askopenfilename(parent=win)
        if p:
            fields["Fragments.dat"].set(p)

    ttk.Button(win, text="MS/MS…", command=browse).grid(row=7, column=3)
    for i, label in enumerate(
        ["Tracer", "Purity vector (optional)", "Natural abundance"]
    ):
        ttk.Label(win, text=label).grid(row=8, column=i, pady=6)
    tracers = []

    # Keep a separate abundance setting for each tracer element. For
    # instance, the carbon and nitrogen sources can differ in purity.
    def add(name=""):
        i = len(tracers) + 9
        t = tk.StringVar(win, value=name)
        p = tk.StringVar(win)
        na = tk.BooleanVar(win, value=True)
        ttk.Entry(win, textvariable=t, width=10).grid(row=i, column=0)
        ttk.Entry(win, textvariable=p, width=22).grid(row=i, column=1)
        ttk.Checkbutton(win, variable=na).grid(row=i, column=2)
        tracers.append((t, p, na))

    add("13C")

    def write():
        """Validate the chemical model before saving any configuration."""
        try:
            values = {k: v.get().strip() for k, v in fields.items()}
            cfg = dict(
                formula=values["Ion formula"],
                derivative=values["Derivative"],
                tracers={},
            )
            for t, p, na in tracers:
                if not t.get():
                    continue
                if t.get() in cfg["tracers"]:
                    raise ValueError("Duplicate tracer")
                d = cfg["tracers"][t.get()] = {"natural": na.get()}
                if p.get():
                    d["purity"] = list(map(float, p.get().split(",")))
            if values["Fragments.dat"]:
                cfg["fragments"] = values["Fragments.dat"]
            q = cfg["precursor"] = {"charge": int(values["Charge"])}
            if values["Override m/z (optional)"]:
                q["mz"] = float(values["Override m/z (optional)"])
            if values["Resolution"]:
                q.update(
                    resolution=float(values["Resolution"]),
                    reference=float(values["Reference m/z"]),
                    model=values["Model"],
                )
            path = filedialog.asksaveasfilename(parent=win, defaultextension=".json")
            if path:
                import tempfile

                # Check the complete configuration through the same reader as the
                # command line before replacing the selected destination file.
                with tempfile.TemporaryDirectory() as tmp:
                    test = Path(tmp) / "test.json"
                    test.write_text(json.dumps(cfg), encoding="utf-8")
                    load(test)
                Path(path).write_text(json.dumps(cfg, indent=2), encoding="utf-8")
                target.set(path)
                win.destroy()
        except Exception as exc:
            messagebox.showerror("GeneralizedMetaboliteCorrector", str(exc), parent=win)

    ttk.Button(win, text="Add tracer", command=add).grid(row=100, column=0, pady=10)
    ttk.Button(win, text="Save…", command=write).grid(row=100, column=2)
