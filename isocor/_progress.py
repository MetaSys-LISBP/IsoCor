"""Optional per-worker feedback for long operations. No GUI dependencies."""
from threading import Lock, local

_current = local()


class Stopped(BaseException):
    """Leave the whole batch, bypassing handlers for individual sample errors."""


class Progress:
    """Only the calling worker can publish progress or start writing files."""

    def __init__(self):
        self._lock = Lock()
        self.stopped = False
        self.saving = False
        self.status = ("", 0, 0)

    def stop(self):
        # A click racing the first file write must either stop the whole
        # operation before that write or leave the entire save uninterrupted.
        with self._lock:
            if self.saving:
                return False
            self.stopped = True
            return True

    def run(self, function):
        _current.job = self
        try:
            checkpoint()
            result = function()
            checkpoint()
            return result
        finally:
            del _current.job


def checkpoint(stage=None, done=0, total=0):
    """Cooperative interruption between samples or expensive matrix blocks."""
    job = getattr(_current, "job", None)
    if job is not None:
        if job.stopped:
            raise Stopped()
        if stage is not None:
            job.status = (stage, done, total)


def begin_save():
    """Commit to completing output once cancellation is no longer safe."""
    job = getattr(_current, "job", None)
    if job is not None:
        with job._lock:
            checkpoint("Saving…")
            job.saving = True
