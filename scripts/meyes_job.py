#!/usr/bin/env python3
"""Run one long step apart from the MERFISHEYES server that started it — a conversion, a raw
check, an analysis — so it outlives the server, the app and the session (MCP-PROTOCOL §3.6):
its output goes to JOBDIR/log.txt and its state to JOBDIR/status.json, which any later
session reads to follow it, finish it, or resume it.

    meyes_job.py JOBDIR [--nice N] [--what TEXT] -- COMMAND [ARGS…]

status.json: {"state": "running" | "done" | "failed" | "stopped", "pid": this runner,
"child": the step, "started", "ended", "code", "command"}. A runner whose pid is gone while
its state says running was killed with the machine (a restart): the step can be run again,
and a conversion resumes where it stopped.

Stopping: a file JOBDIR/stop (every platform — Windows has no SIGTERM to catch), or SIGTERM /
SIGINT; the step and the processes it started are stopped ("stopped"). SIGHUP (a closed
terminal) is ignored. --nice lowers the step's priority (Windows: below normal).

When a step that ran over two minutes ends, the person is told: a desktop notification where
there is a desktop (notify-send, macOS's osascript, a Windows balloon), and a POST to
MERFISHEYES_NOTIFY when it is set (a web address: Slack and Discord webhooks take the JSON,
ntfy.sh the plain text) — a remote server has no desktop to show one on.
"""
from __future__ import annotations

import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

WINDOWS = os.name == "nt"
NOTIFY_AFTER = 120          # seconds: a quick analysis needs no notification


def write(folder: Path, state: dict) -> None:
    tmp = folder / "status.json.tmp"
    tmp.write_text(json.dumps(state))
    tmp.replace(folder / "status.json")


def stop_tree(child: subprocess.Popen) -> None:
    """The step and what it started (a conversion's worker processes)."""
    if child.poll() is not None:
        return
    try:
        if WINDOWS:
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(child.pid)], capture_output=True, check=False)
        else:
            os.killpg(child.pid, signal.SIGTERM)
    except (OSError, ProcessLookupError):
        child.terminate()


def _last_line(log: Path) -> str:
    try:
        with open(log, "rb") as f:
            f.seek(max(0, f.seek(0, 2) - 4000))
            lines = [l for l in f.read().decode("utf8", "replace").splitlines() if l.strip()]
        return lines[-1][:200] if lines else ""
    except OSError:
        return ""


def notify(what: str, state: str, seconds: float, last: str) -> None:
    """Tell the person a long step ended — best effort: nothing here may fail the job."""
    mins = f"{seconds / 3600:.1f} h" if seconds >= 3600 else f"{seconds / 60:.0f} min"
    title = f"MERFISHEYES: {what} {'finished' if state == 'done' else state}"
    body = f"after {mins}." + (f" {last}" if last and state != "done" else "")
    try:
        if sys.platform == "darwin" and shutil.which("osascript"):
            esc = lambda t: t.replace("\\", "\\\\").replace('"', '\\"')
            subprocess.run(["osascript", "-e", f'display notification "{esc(body)}" with title "{esc(title)}"'],
                           capture_output=True, timeout=10, check=False)
        elif WINDOWS:
            ps = ("Add-Type -AssemblyName System.Windows.Forms; $n = New-Object System.Windows.Forms.NotifyIcon;"
                  " $n.Icon = [System.Drawing.SystemIcons]::Information; $n.Visible = $true;"
                  f" $n.ShowBalloonTip(10000, '{title.replace(chr(39), '')}', '{body.replace(chr(39), '')}', 'Info');"
                  " Start-Sleep -Seconds 10; $n.Dispose()")
            subprocess.Popen(["powershell", "-NoProfile", "-WindowStyle", "Hidden", "-Command", ps],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                             creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        elif shutil.which("notify-send") and (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
            subprocess.run(["notify-send", title, body], capture_output=True, timeout=10, check=False)
    except (OSError, subprocess.SubprocessError):
        pass
    url = os.environ.get("MERFISHEYES_NOTIFY", "").strip()
    if url.startswith(("https://", "http://")):
        import urllib.request
        try:
            if "ntfy" in url:
                req = urllib.request.Request(url, data=body.encode(), headers={"Title": title})
            else:
                req = urllib.request.Request(url, data=json.dumps({"text": f"{title} {body}", "content": f"{title} {body}"}).encode(),
                                             headers={"Content-Type": "application/json"})
            urllib.request.urlopen(req, timeout=15).close()
        except Exception:        # a webhook down or refused: the job's own state is what matters
            pass


def main(argv: list[str]) -> int:
    if "--" not in argv or argv.index("--") < 1 or argv.index("--") == len(argv) - 1:
        print(__doc__, file=sys.stderr)
        return 2
    cut = argv.index("--")
    opts, cmd = argv[:cut], argv[cut + 1:]
    folder = Path(opts[0])
    nice = int(opts[opts.index("--nice") + 1]) if "--nice" in opts else 0
    what = opts[opts.index("--what") + 1] if "--what" in opts else Path(cmd[1] if len(cmd) > 1 else cmd[0]).stem
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "stop").unlink(missing_ok=True)
    if nice and hasattr(os, "nice"):
        os.nice(nice)          # a shared computer: a long step yields to people's work
    if hasattr(signal, "SIGHUP"):
        signal.signal(signal.SIGHUP, signal.SIG_IGN)
    state = {"state": "running", "pid": os.getpid(), "started": time.time(), "command": cmd}
    stopped: list[int] = []
    flags = 0
    if WINDOWS:
        flags = subprocess.CREATE_NEW_PROCESS_GROUP | (subprocess.BELOW_NORMAL_PRIORITY_CLASS if nice else 0)
    with open(folder / "log.txt", "ab", buffering=0) as log:
        try:
            child = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                     env={**os.environ, "PYTHONUNBUFFERED": "1"},
                                     start_new_session=not WINDOWS, creationflags=flags)
        except OSError as e:
            log.write(f"ERROR: could not start {cmd[0]}: {e}\n".encode())
            write(folder, {**state, "state": "failed", "code": 127, "ended": time.time()})
            return 1
        state["child"] = child.pid
        write(folder, state)

        def stop(sig, _frame):
            stopped.append(sig)
            stop_tree(child)
        for sig in (signal.SIGTERM, signal.SIGINT):
            signal.signal(sig, stop)
        while True:
            try:
                code = child.wait(timeout=1)
                break
            except subprocess.TimeoutExpired:
                if (folder / "stop").exists() and not stopped:
                    stopped.append(0)
                    stop_tree(child)
            except InterruptedError:
                continue
    ended = time.time()
    final = "stopped" if stopped else "done" if code == 0 else "failed"
    write(folder, {**state, "state": final, "code": code, "ended": ended})
    if ended - state["started"] >= NOTIFY_AFTER and final != "stopped":
        notify(what, final, ended - state["started"], _last_line(folder / "log.txt"))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
