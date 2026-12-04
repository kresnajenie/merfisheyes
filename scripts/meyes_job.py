#!/usr/bin/env python3
"""Run one long step apart from the MERFISHEYES server that started it — a conversion, a raw
check, an analysis — so it outlives the server, the app and the session (MCP-PROTOCOL §3.6):
its output goes to JOBDIR/log.txt and its state to JOBDIR/status.json, which any later
session reads to follow it, finish it, or resume it.

    meyes_job.py JOBDIR [--nice N] -- COMMAND [ARGS…]

status.json: {"state": "running" | "done" | "failed" | "stopped", "pid": this runner,
"child": the step, "started", "ended", "code", "command"}. A runner whose pid is gone while
its state says running was killed with the machine (a restart): the step can be run again,
and a conversion resumes where it stopped. SIGTERM or SIGINT stops the step ("stopped");
SIGHUP (a closed terminal) is ignored.
"""
from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


def write(folder: Path, state: dict) -> None:
    tmp = folder / "status.json.tmp"
    tmp.write_text(json.dumps(state))
    tmp.replace(folder / "status.json")


def main(argv: list[str]) -> int:
    if "--" not in argv or argv.index("--") < 1 or argv.index("--") == len(argv) - 1:
        print(__doc__, file=sys.stderr)
        return 2
    cut = argv.index("--")
    opts, cmd = argv[:cut], argv[cut + 1:]
    folder = Path(opts[0])
    nice = int(opts[opts.index("--nice") + 1]) if "--nice" in opts else 0
    folder.mkdir(parents=True, exist_ok=True)
    if nice and hasattr(os, "nice"):
        os.nice(nice)          # a shared computer: a long step yields to people's work
    if hasattr(signal, "SIGHUP"):
        signal.signal(signal.SIGHUP, signal.SIG_IGN)
    state = {"state": "running", "pid": os.getpid(), "started": time.time(), "command": cmd}
    stopped: list[int] = []
    with open(folder / "log.txt", "ab", buffering=0) as log:
        try:
            child = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                     env={**os.environ, "PYTHONUNBUFFERED": "1"})
        except OSError as e:
            log.write(f"ERROR: could not start {cmd[0]}: {e}\n".encode())
            write(folder, {**state, "state": "failed", "code": 127, "ended": time.time()})
            return 1
        state["child"] = child.pid
        write(folder, state)

        def stop(sig, _frame):
            stopped.append(sig)
            child.terminate()
        for sig in (signal.SIGTERM, signal.SIGINT):
            signal.signal(sig, stop)
        while True:
            try:
                code = child.wait()
                break
            except InterruptedError:
                continue
    write(folder, {**state, "state": "stopped" if stopped else "done" if code == 0 else "failed",
                   "code": code, "ended": time.time()})
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
