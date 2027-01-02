"""Run read-only editor calculations outside Tk, including blocking solver calls."""
import json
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
    request = json.dumps([rows, settings, areas, template], default=os.fspath)
    process.stdin.write(request.encode("ascii") + b"\n")
    process.stdin.flush()
    reply = process.stdout.readline()
    if not reply:
        raise RuntimeError("The calculation stopped unexpectedly. Check the method and retry.")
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
        for line in sys.stdin.buffer:
            try:
                rows, settings, areas, template = json.loads(line)
                result = (generate_draft(rows, settings) if areas is None else
                          simulate(rows, settings, areas, template))
                reply = json.dumps(dict(result=result, warning=getattr(result, "warning", "")))
            except Exception as exc:
                reply = json.dumps(dict(error=str(exc)))
            output.write(reply.encode("ascii") + b"\n")
            output.flush()


if __name__ == "__main__":
    main()
