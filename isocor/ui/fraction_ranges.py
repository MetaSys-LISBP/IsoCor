"""Show the individual isotopologue fractions supported by the test areas."""
import tkinter as tk
from tkinter import ttk
from tkinter.font import nametofont
import re


def distributions(rows):
    """Select joint isotope-count distributions, excluding nominal sums, marginal counts and enrichments."""
    groups = {}
    # Joint isotope counts have labels such as precursor/13C=1,15N=0.
    # Plot each ion separately so the displayed fractions describe one population.
    for row in rows:
        ion, _, counts = row["quantity"].rpartition("/")
        if (ion == "precursor" or ion.startswith("fragment/")) and re.fullmatch(
                r"\d+[A-Z][a-z]?=\d+(?:,\d+[A-Z][a-z]?=\d+)*", counts):
            groups.setdefault(ion, []).append((counts.replace(",", ", "), row))
    return groups


class FractionRanges(ttk.Frame):
    """Display determined values and feasible bounds for one selected ion on a fraction axis."""
    def __init__(self, parent):
        """Set up a scrollable plot that adapts to both the number of states and the window width."""
        super().__init__(parent)
        self.groups = {}
        self.pick = ttk.Combobox(self, state="readonly")
        self.pick.pack(fill="x", padx=5, pady=3)
        self.pick.bind("<<ComboboxSelected>>", self.select_ion)
        ttk.Label(self, text="●  Determined      ├──┤  Compatible range    (fraction, 0 to 1)").pack()
        box = ttk.Frame(self)
        box.pack(expand=True, fill="both")
        c = self.canvas = tk.Canvas(box, background="white", highlightthickness=0, width=1, height=1)
        for axis, side in (("x", "bottom"), ("y", "right")):
            bar = ttk.Scrollbar(box, orient="horizontal" if axis=="x" else "vertical",
                                command=getattr(c, axis+"view"))
            c.configure(**{axis+"scrollcommand": bar.set})
            bar.pack(side=side, fill=axis)
        c.pack(expand=True, fill="both")
        c.bind("<Configure>", self.draw)
        c.bind("<MouseWheel>", lambda e: c.yview_scroll(-1 if e.delta>0 else 1, "units"))
        for key, step in (("<Button-4>", -1), ("<Button-5>", 1)):
            c.bind(key, lambda e, n=step: c.yview_scroll(n, "units"))

    def select_ion(self, event):
        """Restart the view at the first state of the selected ion."""
        self.canvas.yview_moveto(0)
        self.canvas.xview_moveto(0)
        self.draw()

    def display(self, rows):
        """Replace all plotted distributions with those from the current correction."""
        self.groups = distributions(rows)
        self.pick.configure(values=list(self.groups))
        self.pick.set(next(iter(self.groups), ""))
        self.canvas.yview_moveto(0)
        self.canvas.xview_moveto(0)
        self.draw()

    def draw(self, event=None):
        """Draw numerical fractions and actual feasible bounds, not experimental error bars."""
        c = self.canvas
        c.delete("all")
        rows = self.groups.get(self.pick.get(), [])
        if not rows:
            c.create_text(10, 12, anchor="nw", text="Test the correction to view fraction ranges.")
            return
        font = nametofont("TkDefaultFont")
        line = font.metrics("linespace") + 12
        left = max(font.measure(label) for label, _ in rows) + 24
        right = max(left+155, c.winfo_width()-font.measure("0.0000 – 0.0000")-27)
        bottom = (len(rows)+1)*line
        c.configure(scrollregion=(0, 0, right+font.measure("0.0000 – 0.0000")+24, bottom))
        def x(v):
            """Map a physical fraction to horizontal canvas position."""
            return left + (right-left)*max(0,min(1,v))
        for tick in (0, .25, .5, .75, 1):
            c.create_text(x(tick), line/2, text=str(tick), font=font)
            c.create_line(x(tick), line, x(tick), bottom, fill="#d9e1e5")
        for i, (label, row) in enumerate(rows):
            y = (i+1.5)*line
            c.create_text(6, y, text=label, anchor="w", font=font)
            v = row["fraction"]
            if v is not None:
                c.create_oval(x(v)-4, y-4, x(v)+4, y+4, fill="#076b82", outline="")
                text = f"{v:.4f}"
            # A coincident interval from non-negativity remains an interval,
            # rather than being presented as structurally identified.
            else:
                lo, hi = row["lower"], row["upper"]
                c.create_line(x(lo), y, x(hi), y, width=4, fill="#a14c20")
                for end in (lo, hi):
                    c.create_line(x(end), y-6, x(end), y+6, width=2, fill="#a14c20")
                text = f"{lo:.4f} – {hi:.4f}"
                if f"{lo:.4f}" == f"{hi:.4f}":
                    text = f"≈ {lo:.5g}"
            c.create_text(right+12, y, anchor="w", text=text, font=font)
