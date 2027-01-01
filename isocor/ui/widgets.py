"""Shared Tk widgets and isotope controls."""
import tkinter as tk
from tkinter import ttk
import logging
from queue import SimpleQueue, Empty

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
        self.text = text
        self.pending = SimpleQueue()
        self.timer = text.after(50, self.flush_pending)
        text.bind("<Destroy>", self.close_display, add="+")

    def close_display(self, event):
        self.text.after_cancel(self.timer)
        logging.getLogger().removeHandler(self)

    def emit(self, record):
        # Logging may originate in a calculation thread. Only Tk drains it.
        self.pending.put((self.format(record) + "\n", record.levelname))

    def flush_pending(self):
        # Bound work per tick even when verbose logging is enabled.
        lines = []
        for _ in range(250):
            try:
                lines.extend(self.pending.get_nowait())
            except Empty:
                break
        if lines:
            self.text.configure(state="normal")
            self.text.insert(tk.END, *lines)
            self.text.configure(state="disabled")
            self.text.yview(tk.END)
        self.timer = self.text.after(50, self.flush_pending)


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
        from isocor.ui.input_files import reference_file
        return reference_file(kind, method, self.baseenv.default_db, self.db_files)


