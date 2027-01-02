"""Run read-only method calculations outside Tk, including blocking solver calls."""
import io
import json
from decimal import Decimal
from concurrent.futures import ThreadPoolExecutor
from isocor.diagnostics import user_error
import os
from pathlib import Path
import subprocess
import sys


def start():
    """Use the same Python environment and IsoCor source as the editor."""
    env = os.environ.copy()
    root = str(Path(__file__).resolve().parents[2])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (root, env.get("PYTHONPATH"))))
    return subprocess.Popen(
        [sys.executable, "-m", "isocor.ui._editor_worker"],
        stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env,
        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))


def calculate(process, rows, settings, areas, template):
    """Exchange one draft and result over private pipes, without accessing Tk."""
    return exchange(process, dict(operation="editor", arguments=[rows, settings, areas, template]))


def export_template(process, rows, settings, method=None):
    """Calculate and serialize a blank template, without modifying a file."""
    return exchange(process, dict(operation="template", arguments=[rows, settings, method]))


def evaluate(process, plan):
    """Evaluate an acquisition plan in the read-only subprocess."""
    return exchange(process, dict(operation="design", arguments=plan))[0]


def exchange(process, request):
    """Serialize Decimal isotope masses without losing their precision."""
    request = json.dumps(request, default=lambda v: str(v) if isinstance(v, Decimal) else os.fspath(v))
    process.stdin.write(request.encode("ascii") + b"\n")
    process.stdin.flush()
    reply = process.stdout.readline()
    if not reply:
        raise RuntimeError("The calculation stopped unexpectedly. The method was not saved. Check the inputs and available memory, then retry.")
    response = json.loads(reply)
    if "error" in response:
        raise ValueError(response["error"])
    return response["result"], response["warning"]


def main():
    """Keep imports warm between trials. Only the editor can save a method."""
    # Reserve the pipe for JSON. Native solvers can also print to stdout.
    with os.fdopen(os.dup(1), "wb") as output, open(os.devnull, "wb") as null:
        os.dup2(null.fileno(), 1)
        from isocor.workflows.method_editor import generate_draft, simulate
        from isocor.workflows.ms_method_design import design_method
        from isocor.workflows.file_correction import run_method
        from isocor.file_io import write_rows
        from isocor.base import require
        for line in sys.stdin.buffer:
            try:
                request = json.loads(line)
                if request["operation"] == "design":
                    result = design_method(**request["arguments"])
                elif request["operation"] == "template":
                    rows, settings, method = request["arguments"]
                    rows = run_method(None, method, **settings) if method else simulate(rows, settings)
                    require(rows, "No measurable channels. Check the method, acquisition and tracers.")
                    # Serialize in the worker too, so very large lists remain
                    # cancellable. Only Tk publishes a successfully completed file.
                    stream = io.StringIO(newline="")
                    write_rows(stream, rows)
                    result = dict(text=stream.getvalue(), channels=len(rows))
                else:
                    rows, settings, areas, template = request["arguments"]
                    result = (generate_draft(rows, settings) if areas is None else
                              simulate(rows, settings, areas, template))
                reply = json.dumps(dict(result=result, warning=getattr(result, "warning", "")))
            except Exception as exc:
                reply = json.dumps(dict(error=user_error(exc)))
            output.write(reply.encode("ascii") + b"\n")
            output.flush()


class CalculationProcess:
    """Own a read-only subprocess and serialize pipe access and cleanup."""

    def __init__(self):
        self.process = None
        self.io = ThreadPoolExecutor(max_workers=1)

    def submit(self, operation, *args):
        if self.process is None or self.process.poll() is not None:
            self.stop()
            self.process = start()
        return self.io.submit(operation, self.process, *args)

    def stop(self):
        process, self.process = self.process, None
        if process is not None:
            if process.poll() is None:
                try:
                    process.kill()
                except ProcessLookupError:
                    pass

            def cleanup():
                process.wait()
                process.stdin.close()
                process.stdout.close()
            self.io.submit(cleanup)

    def close(self):
        self.stop()
        self.io.shutdown(wait=False)


if __name__ == "__main__":
    main()
