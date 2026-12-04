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
