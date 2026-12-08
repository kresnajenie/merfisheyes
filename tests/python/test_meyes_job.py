"""scripts/meyes_job.py: a long step run apart from the server that started it — its output and
state in a folder any later session reads (MCP-PROTOCOL §3.6)."""
from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

RUNNER = Path(__file__).resolve().parents[2] / "scripts" / "meyes_job.py"


def status(d: Path) -> dict:
    return json.loads((d / "status.json").read_text())


def wait(d: Path, state: str, s: float = 20) -> dict:
    t = time.time()
    while time.time() - t < s:
        if (d / "status.json").exists() and status(d)["state"] == state:
            return status(d)
        time.sleep(0.1)
    raise AssertionError(f"not {state}: {(d / 'status.json').read_text() if (d / 'status.json').exists() else 'no status'}")


def test_done_and_failed_steps_leave_their_state_and_output(tmp_path):
    ok, bad = tmp_path / "ok", tmp_path / "bad"
    subprocess.run([sys.executable, RUNNER, ok, "--", sys.executable, "-c", "print('hello'); print('set 1: 2/2 fields')"],
                   check=True)
    st = status(ok)
    assert st["state"] == "done" and st["code"] == 0 and st["ended"] >= st["started"]
    assert (ok / "log.txt").read_text().splitlines() == ["hello", "set 1: 2/2 fields"]
    subprocess.run([sys.executable, RUNNER, bad, "--", sys.executable, "-c", "import sys; print('error: no'); sys.exit(3)"])
    assert status(bad)["state"] == "failed" and status(bad)["code"] == 3


def alive(pid: int) -> bool:
    """Is the process there (and not a zombie)? Portable: on Windows os.kill(pid, 0) sends Ctrl-C."""
    if os.name == "nt":
        out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True).stdout
        return str(pid) in out
    if os.path.exists(f"/proc/{pid}"):
        return open(f"/proc/{pid}/stat").read().split()[2] != "Z"
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    st = subprocess.run(["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
    return bool(st) and not st.startswith("Z")


@pytest.mark.skipif(os.name == "nt", reason="SIGHUP and SIGTERM to the runner are POSIX; Windows stops by the stop file")
def test_a_step_outlives_who_started_it_and_stops_when_asked(tmp_path):
    d = tmp_path / "job"
    # started in its own session, as the server starts it; the starter is gone at once
    p = subprocess.Popen([sys.executable, RUNNER, d, "--nice", "5", "--", sys.executable, "-c",
                          "import time\nfor i in range(600):\n print(i, flush=True); time.sleep(0.05)"],
                         start_new_session=True)
    st = wait(d, "running")
    assert st["pid"] == p.pid and st["child"]
    time.sleep(0.5)
    assert len((d / "log.txt").read_text().splitlines()) > 2      # written as it goes
    os.kill(st["pid"], signal.SIGHUP)                              # a closed terminal: ignored
    time.sleep(0.3)
    assert status(d)["state"] == "running"
    os.kill(st["pid"], signal.SIGTERM)                             # meyes_job stop
    st = wait(d, "stopped")
    assert st["code"] != 0
    p.wait(5)


def test_a_stop_file_stops_the_step_and_what_it_started(tmp_path):
    """Windows has no SIGTERM for the runner to catch: a stop file works everywhere, and the
    step's own processes (a conversion's workers) stop with it."""
    d = tmp_path / "job"
    pids = tmp_path / "pids"
    code = ("import subprocess, sys, time\n"
            f"c = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'])\n"
            f"open({str(pids)!r}, 'w').write(str(c.pid))\n"
            "time.sleep(60)")
    p = subprocess.Popen([sys.executable, RUNNER, d, "--", sys.executable, "-c", code],
                         **({} if os.name == "nt" else {"start_new_session": True}))
    wait(d, "running")
    t = time.time()
    while not (pids.exists() and pids.read_text().strip()) and time.time() - t < 10:
        time.sleep(0.1)                                            # created before it is written
    grandchild = int(pids.read_text())
    (d / "stop").write_text("")
    wait(d, "stopped", 10)
    p.wait(5)
    t = time.time()
    while alive(grandchild) and time.time() - t < 5:
        time.sleep(0.1)
    assert not alive(grandchild)


def test_a_long_step_tells_the_person_it_ended(tmp_path, monkeypatch):
    """MERFISHEYES_NOTIFY: a POST when a step that ran over the threshold ends."""
    import http.server
    import importlib.util
    import threading

    got = []

    class H(http.server.BaseHTTPRequestHandler):
        def do_POST(self):
            got.append(json.loads(self.rfile.read(int(self.headers["Content-Length"]))))
            self.send_response(200)
            self.end_headers()

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    spec = importlib.util.spec_from_file_location("meyes_job", RUNNER)
    mj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mj)
    monkeypatch.setattr(mj, "NOTIFY_AFTER", 0)
    monkeypatch.setenv("MERFISHEYES_NOTIFY", f"http://127.0.0.1:{srv.server_address[1]}/hook")
    monkeypatch.delenv("DISPLAY", raising=False)
    monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
    assert mj.main([str(tmp_path / "j"), "--what", "conversion of run", "--", sys.executable, "-c", "print('ok')"]) == 0
    srv.shutdown()
    assert got and "conversion of run finished" in got[0]["text"]
