"""One Tk controller for checks, template generation and batch corrections."""
import gc
from concurrent.futures import ThreadPoolExecutor
from tkinter import ttk, messagebox

from isocor._progress import Progress, Stopped


class RunPanel(ttk.Frame):
    """Display the latest worker status without posting an event per sample."""

    def __init__(self, parent, app):
        super().__init__(parent)
        self.app = app
        self.closing = False
        self.label = ttk.Label(self, width=26)
        self.label.pack(side="left", padx=6)
        self.bar = ttk.Progressbar(self, mode="indeterminate", length=80)
        self.bar.pack(side="left", fill="x", expand=True, padx=6)

    def start(self, action, work, finished=None):
        app = self.app
        if self.closing or app._thread is not None:
            return
        self.action = action
        self.finished = finished
        self.job = Progress()
        self.label.configure(text=action + "…")
        self.grid()
        self.bar.configure(mode="indeterminate", value=0)
        self.bar.start(35)
        app.processButon.configure(text="Stop", state="normal", command=self.stop)
        # Finalize discarded Tk variables on their owning thread.
        gc.collect()
        pool = ThreadPoolExecutor(max_workers=1)
        app._thread = pool.submit(self.job.run, work)
        pool.shutdown(wait=False)
        self.after(60, self.poll)

    def stop(self):
        if self.app._thread is None or self.app._thread.done():
            return
        if self.job.stop():
            self.app.processButon.configure(text="Stopping…", state="disabled")
            self.label.configure(text="Stopping…")
        else:
            self.app.processButon.configure(text="Saving…", state="disabled")

    def request_close(self):
        """Close only after the worker stops or completes its current save."""
        if self.closing:
            return
        app = self.app
        if app._thread is None:
            app.master.destroy()
            return
        prompt = ("Results are being saved. Close IsoCor when saving finishes?"
                  if self.job.saving else
                  "A calculation is in progress. Stop it and close IsoCor?")
        if not messagebox.askyesno("IsoCor", prompt, parent=app.master):
            return
        # The confirmation dialog runs an event loop: the job may have
        # finished, or entered the non-interruptible saving stage, meanwhile.
        self.closing = True
        if app._thread is None:
            app.master.destroy()
        else:
            self.stop()

    def poll(self):
        app = self.app
        future = app._thread
        if not future.done():
            stage, done, total = self.job.status
            if self.job.saving:
                app.processButon.configure(text="Saving…", state="disabled")
            # An individual matrix or fit may take minutes. Keep moving for
            # that case, and show completed units alongside the activity bar.
            if not self.job.stopped:
                text = stage or self.action
                self.label.configure(text=f"{text}  {done}/{total}" if total else text)
            self.after(60, self.poll)
            return
        self.bar.stop()
        self.grid_remove()
        app._thread = None
        app.processButon.configure(text="Process", command=app.start_process,
                                   state="normal" if app.varInputPath.get() else "disabled")
        finished, self.finished = self.finished, None
        try:
            result = future.result()
            if finished and not self.closing:
                finished(result)
        except Stopped:
            app.logger.info("Stopped. No new results were saved.")
        except Exception as exc:
            app.logger.error("%s", exc)
            messagebox.showerror("IsoCor", str(exc))
        finally:
            if self.closing:
                app.master.destroy()
