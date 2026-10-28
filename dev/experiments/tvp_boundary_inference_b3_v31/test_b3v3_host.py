"""Fixtures for the B3 v3.1 host layer (Host-Isolation Amendment HI-1; v3.1 token, Operational Hotfix HF-1). Prints PASS/FAIL per check and "ALL N CHECKS PASSED".

No GAUSS process, study job, fit or analysis runs. Real child processes are
only owned, throwaway, non-GAUSS ones: the launch wrapper in -SelfTest or
-Canary mode (PowerShell + short python sleeps) and a python console probe,
all created by this file through the supervisor's own launch path
(CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP). The only process this file
ever terminates is such a child, by its recorded PID and creation time.
Every supervisor session runs in test mode (records can never license a
driver launch) against temporary directories outside the repository, with
synthetic host facts (FakeProbe) so the outcome does not depend on this
host's RAM, power or event log. The real v3 directory is only used for the
refusal checks, which must write nothing.

Covered: the pure gate (RAM floor, AC, sleep, reboot/update, Resource-
Exhaustion, heartbeat, canary), isolation (console, agent ancestry, agent-
owned job, real-host consistency), exit classification table, console-less
creation, normal exit and driver-own exit codes, classified external
termination with preserved evidence, single restart, second interruption,
restart ceiling, no-rerun / evidence-tamper protection, unknown exit, hard
console-control exit, missing telemetry, stale heartbeat, RAM refusal,
agent-ancestry and console-exposure locks, verify-launch refusals, the
driver's host-layer refusal (scratch copy) and locked-stage authorization.
"""

import copy
import datetime
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b3v3_host as host  # noqa: E402
import b3v3_supervisor as sup  # noqa: E402

N = [0, 0]
ROOT = tempfile.mkdtemp(prefix="b3v3host_")
OWNED = []                      # (pid, create_time) of every child this file created


def check(name, ok, info=""):
    N[0] += 1
    if ok:
        print("PASS %s" % name)
    else:
        N[1] += 1
        print("FAIL %s :: %s" % (name, str(info)[:600]))


CLEAN_SELF = {"pid": 1, "ancestry": [{"pid": 1, "name": "pythonw.exe", "ppid": 2}, {"pid": 2, "name": "svchost.exe", "ppid": 3}],
              "session_id": 1, "image": "pythonw.exe", "console_hwnd": 0, "console_visible": False, "in_job": True,
              "limit_flags": "0x1800", "job_pids": [1, 5, 6], "job_names": ["WINWORD.EXE", "claude.exe", "pythonw.exe"],
              "job_agent_owned": False, "job_foreign_non_agent": 1}
CLEAN_STATIC = {"power": {"ac_line_status": 1, "battery_flag": 1, "battery_percent": 100}, "sleep": {"standby_ac": 0, "hibernate_ac": 0},
                "rex_events_1h": 0, "pending_reboot": [], "update_install_procs": []}
CANARY_OK = {"class": "canary_ok", "rc": 0, "marker": True, "duration_s": 600.4}


class FakeProbe:
    """Synthetic host facts with a virtual clock; the children launched are still real."""
    name = "fake"

    def __init__(self, ram=8.0, self_facts=None, static=None, power_events=0):
        self.t = host.utcnow()
        self.ram, self.pe = ram, power_events
        self.me = copy.deepcopy(self_facts or CLEAN_SELF)
        self.me["pid"] = os.getpid()
        self.st = copy.deepcopy(static or CLEAN_STATIC)

    def now(self):
        return self.t

    def sleep(self, s):
        self.t += datetime.timedelta(seconds=s)

    def avail_ram_gb(self):
        return self.ram

    def self_facts(self):
        return copy.deepcopy(self.me)

    def static_host_facts(self):
        return copy.deepcopy(self.st)

    def power_events_since(self, t):
        return self.pe


def gate(**kw):
    a = {"stage": "S0", "samples": [(10.0 * i, 6.0) for i in range(31)], "static": CLEAN_STATIC,
         "self_items": host.evaluate_self(CLEAN_SELF)[0], "heartbeat_age_s": 12.0, "canary": CANARY_OK, "canary_required_s": 600}
    a.update(kw)
    items = host.evaluate_gate(a["stage"], a["samples"], a["static"], a["self_items"], a["heartbeat_age_s"], a["canary"], a["canary_required_s"])
    return {n: ok for n, ok, _ in items}


def failed(g):
    return sorted(n for n, ok in g.items() if not ok)


def static_with(**kw):
    s = copy.deepcopy(CLEAN_STATIC)
    s.update(kw)
    return s


# ---------------------------------------------------------------- 1. pure host gate
g = gate()
check("gate: all eleven frozen items pass on clean facts", failed(g) == [] and len(g) == 11, g)
check("gate: RAM 3.99 GiB in one sample of the 5-min window is refused (floor 4.0)",
      failed(gate(samples=[(10.0 * i, 6.0 if i != 17 else 3.99) for i in range(31)])) == ["ram_floor"])
check("gate: RAM held only 290 s is refused; exactly 4.0 GiB for 300 s passes",
      failed(gate(samples=[(10.0 * i, 6.0) for i in range(30)])) == ["ram_floor"] and failed(gate(samples=[(10.0 * i, 4.0) for i in range(31)])) == [])
check("gate: battery power refused", failed(gate(static=static_with(power={"ac_line_status": 0, "battery_percent": 80}))) == ["ac_power"])
check("gate: sleep or hibernate idle timeout on AC refused; unreadable setting refused (fail closed)",
      failed(gate(static=static_with(sleep={"standby_ac": 1800, "hibernate_ac": 0}))) == ["sleep_disabled"]
      and failed(gate(static=static_with(sleep={"standby_ac": 0, "hibernate_ac": None}))) == ["sleep_disabled"])
check("gate: pending reboot / update installation refused",
      failed(gate(static=static_with(pending_reboot=["CBS RebootPending"]))) == ["no_pending_reboot"]
      and failed(gate(static=static_with(update_install_procs=["TiWorker.exe"]))) == ["no_update_install"])
check("gate: a Resource-Exhaustion event in the prior hour, or a failed event query, is refused",
      failed(gate(static=static_with(rex_events_1h=1))) == ["no_resource_exhaustion"]
      and failed(gate(static=static_with(rex_events_1h=None))) == ["no_resource_exhaustion"])
check("gate: supervisor heartbeat older than 90 s (or absent) is refused",
      failed(gate(heartbeat_age_s=91.0)) == ["supervisor_fresh"] and failed(gate(heartbeat_age_s=None)) == ["supervisor_fresh"])
check("gate: S0 canary shorter than 600 s, without its marker, or not canary_ok is refused; S1 needs 60 s",
      failed(gate(canary=dict(CANARY_OK, duration_s=599.0))) == ["canary"] and failed(gate(canary=dict(CANARY_OK, marker=False))) == ["canary"]
      and failed(gate(canary=dict(CANARY_OK, **{"class": "agent_job"}))) == ["canary"] and failed(gate(canary=None)) == ["canary"]
      and failed(gate(stage="S1", canary=dict(CANARY_OK, duration_s=61.0), canary_required_s=host.CANARY_S["S1"])) == [])
check("frozen constants: 4.0 GiB / 300 s / 30 s heartbeat / 90 s stale / canary 600 s at S0 and 60 s at S1-S4 / 1 restart per stage",
      (host.RAM_FLOOR_GB, host.RAM_WINDOW_S, host.HEARTBEAT_S, host.HEARTBEAT_STALE_S, host.MAX_RESTARTS_PER_STAGE) == (4.0, 300, 30, 90, 1)
      and host.CANARY_S == {"S0": 600, "S1": 60, "S2": 60, "S3": 60, "S4": 60} and host.LAUNCH_FLAGS == 0x08000200)

# ---------------------------------------------------------------- 2. isolation rules
def self_with(**kw):
    s = copy.deepcopy(CLEAN_SELF)
    s.update(kw)
    return s


it, lk = host.evaluate_self(self_with(ancestry=[{"pid": 1, "name": "pythonw.exe"}, {"pid": 2, "name": "powershell.exe"}, {"pid": 3, "name": "claude.exe"}]))
check("isolation: a claude.exe ancestor is refused and locks as agent_ancestry", lk == "agent_ancestry" and not dict((n, o) for n, o, _ in it)["no_agent_ancestry"])
for img in ("codex.exe", "Orca.exe", "node.exe"):
    _, lk = host.evaluate_self(self_with(ancestry=[{"pid": 1, "name": "pythonw.exe"}, {"pid": 2, "name": img}]))
    check("isolation: a %s ancestor locks as agent_ancestry" % img, lk == "agent_ancestry")
_, lk = host.evaluate_self(self_with(console_hwnd=0x1234, console_visible=True))
check("isolation: a console window locks as console_exposure", lk == "console_exposure")
_, lk = host.evaluate_self(self_with(job_agent_owned=True, job_foreign_non_agent=0))
check("isolation: an agent-owned job locks as agent_job; unknown ownership also refused", lk == "agent_job" and host.evaluate_self(self_with(job_agent_owned=None))[1] == "agent_job")
check("isolation: shared session job with agents and foreign members is co-membership, not ownership",
      host.evaluate_self(CLEAN_SELF)[1] is None)
real = host.RealProbe().self_facts()
real_agents = host.agent_names([a["name"] for a in real["ancestry"]][1:])
it, lk = host.evaluate_self(real)
check("isolation (real host facts): this process's ancestry %s -> verdict %s is consistent" % ("<".join(a["name"] for a in real["ancestry"]), lk),
      (lk == "agent_ancestry") == bool(real_agents) or (lk in ("console_exposure",) and real["console_hwnd"] != 0))

# ---------------------------------------------------------------- 3. exit classification
C = host.classify_exit
DS = {"console_hwnd": 0, "job_agent_owned": False}


def de(code, how="returned"):
    return {"code": code, "how": how}


cases = [
    ("stage_done", C("driver", 0, DS, de(0), 5, 0)), ("driver_stop", C("driver", 2, DS, de(2), 5, 0)),
    ("driver_refused", C("driver", 4, DS, de(4), 5, 0)), ("session_cap", C("driver", 5, DS, de(5), 5, 0)),
    ("driver_error", C("driver", 1, DS, de(1, "threw: x"), 5, 0)), ("driver_error", C("driver", 3, DS, de(3), 5, 0)),
    ("unknown", C("driver", 1, DS, de(0), 5, 0)), ("external_terminated", C("driver", 1, DS, None, 5, 0)),
    ("second_interruption", C("driver", 1, DS, None, 5, 0, resume_of="x")), ("console_control", C("driver", -1073741510, DS, None, 5, 0)),
    ("console_control", C("driver", 0xC000013A, DS, de(0xC000013A), 5, 0)), ("process_crash", C("driver", 0xC0000005, DS, None, 5, 0)),
    ("unknown", C("driver", 3, DS, None, 5, 0)), ("telemetry_missing", C("driver", 0, None, de(0), 5, 0)),
    ("telemetry_gap", C("driver", 0, DS, de(0), 91, 0)), ("telemetry_gap", C("driver", 0, DS, de(0), None, 0)),
    ("telemetry_gap", C("driver", 0, DS, de(0), 5, 1)), ("telemetry_gap", C("driver", 0, DS, de(0), 5, None)),
    ("console_exposure", C("driver", 0, {"console_hwnd": 77, "job_agent_owned": False}, de(0), 5, 0)),
    ("agent_job", C("driver", 0, {"console_hwnd": 0, "job_agent_owned": None}, de(0), 5, 0)),
    ("canary_ok", C("canary", 0, DS, dict(de(0), marker=True), 5, 0)), ("canary_failed", C("canary", 0, DS, dict(de(0), marker=False), 5, 0)),
    ("canary_failed", C("canary", 1, DS, dict(de(1), marker=False), 5, 0)),
]
bad = [(w, h) for w, h in cases if w != h]
check("classification: %d deterministic cases (driver codes 0/2/4/5, error, record mismatch, external kill, second interruption, "
      "0xC000013A, crash, unknown, missing record, gap, power event, console, agent job, canary)" % len(cases), not bad, bad)
locking = {"driver_error", "unknown", "second_interruption", "console_control", "process_crash", "telemetry_missing", "telemetry_gap",
           "console_exposure", "agent_job", "canary_failed", "agent_ancestry", "unattributed", "evidence_tampered"}
check("classification: every class except clean driver exits and external_terminated locks; external_terminated alone is restartable",
      locking <= host.LOCKING and host.RESTARTABLE == {"external_terminated"} and not (host.LOCKING & (host.CLEAN | host.RESTARTABLE)))
check("exit codes are recorded in decimal and hex: -1073741510 -> 3221225786 / 0xC000013A",
      host.hex32(-1073741510) == "0xC000013A" and (-1073741510 & 0xFFFFFFFF) == 3221225786 and host.hex32(1) == "0x00000001")
check("heartbeat gap: max interval over start, beats, end", host.max_heartbeat_gap([30.0, 60.0], 0.0, 95.0) == 35.0
      and host.max_heartbeat_gap([], 0.0, 91.0) == 91.0)


# ---------------------------------------------------------------- 4. real throwaway processes through the supervisor's launch path
def scratch_here(auth_stages=("S1",)):
    d = tempfile.mkdtemp(prefix="here_", dir=ROOT)
    for f in ("b3v3_launch_driver.ps1", "b3v3_canary.ps1", "b3v3_host.py"):
        shutil.copy2(os.path.join(HERE, f), d)
    with open(os.path.join(d, "AUTHORIZATION.txt"), "w") as fh:
        fh.write("".join("%s %s\n" % (host.AUTH_TOKEN, s) for s in auth_stages))
    return d


def test_cfg(extra, stage="S1", **kw):
    c = dict(host.production_config(stage))
    c.update({"canary_s": 2, "ram_window_s": 20, "ram_sample_s": 10, "heartbeat_s": 1, "enforce_isolation": True, "probe": "fake",
              "wrapper_extra": ["-SelfTest"] + extra})
    c.update(kw)
    return c


def sessions(res):
    return host.load_sessions(os.path.join(res, "supervisor"))


def run(res, here, extra, probe=None, stage="S1", resume=False, cont=False, **kw):
    lines = []
    code, cls = sup.run_stage(stage, resume=resume, cont=cont, here=here, results=res, probe=probe or FakeProbe(),
                              cfg=test_cfg(extra, stage, **kw), mode="test", log=lines.append)
    for s in sessions(res):
        for k in ("canary", "driver"):
            p = os.path.join(s["dir"], k + "_launch.json")
            if os.path.exists(p):
                r = host.read_json(p)
                if (r["pid"], r["create_time"]) not in OWNED:
                    OWNED.append((r["pid"], r["create_time"]))
    return code, cls, lines


def last(res):
    return sessions(res)[-1]


def locked(res):
    return os.path.exists(os.path.join(res, "supervisor", "LOCKED.json"))


p = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "b3v3_host.py"), "child-facts"], creationflags=host.LAUNCH_FLAGS,
                   capture_output=True, text=True)
cf = json.loads(p.stdout)
check("console-less creation: a CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP child has no console window (GetConsoleWindow = NULL)",
      p.returncode == 0 and cf.get("console_hwnd") == 0 and cf.get("console_visible") is False, p.stdout + p.stderr)
ENV_AGENT_JOB = cf.get("job_agent_owned") is not False
print("# environment: children of this test land in an agent-owned job = %s (members %s, foreign non-agent %s)"
      % (ENV_AGENT_JOB, cf.get("job_members"), cf.get("job_foreign_non_agent")))

here = scratch_here()
res = tempfile.mkdtemp(prefix="res_", dir=ROOT)
code, cls, lines = run(res, here, ["-TestExit", "0", "-TestSleep", "1"])
s = last(res)
if ENV_AGENT_JOB:
    check("agent-owned job (real host): the identical-path canary is classified agent_job, locks, and no driver is launched",
          cls == "agent_job" and code == 6 and locked(res) and not os.path.exists(os.path.join(s["dir"], "driver_launch.json")), lines)
else:
    gt = s["gate"] or {}
    dl = host.read_json(os.path.join(s["dir"], "driver_launch.json"))
    dsr = host.read_json(os.path.join(s["dir"], "driver_start.json"))
    hb = open(os.path.join(s["dir"], "heartbeat.log")).read().splitlines()
    check("normal exit: gate recorded and passed, canary_ok through the identical path, driver stage_done rc 0 / 0x00000000, exit code 0",
          code == 0 and cls == "stage_done" and gt.get("passed") is True and gt["canary"]["class"] == "canary_ok"
          and s["exit"]["child"]["rc"] == 0 and s["exit"]["child"]["rc_hex"] == "0x00000000" and not locked(res), lines)
    check("start record: supervisor PID, creation time, ancestry, session, console, job facts, frozen-config copy, host-file hashes",
          all(k in s["start"] for k in ("pid", "create_time", "self", "config", "host_files", "t")) and "ancestry" in s["start"]["self"]
          and "session_id" in s["start"]["self"] and "console_hwnd" in s["start"]["self"] and "in_job" in s["start"]["self"]
          and sorted(s["start"]["host_files"]) == sorted(sup.HOST_FILES), s["start"].keys())
    check("launch record: child PID + creation time, flags 0x08000200; wrapper start record: no console, job not agent-owned, parent = supervisor",
          dl["creation_flags"] == "0x08000200" and dl["create_time"] and dsr["console_hwnd"] == 0 and dsr["job_agent_owned"] is False
          and dsr["ppid"] == os.getpid(), (dl, dsr))
    check("heartbeats flushed during the session (>= 3 lines; max gap <= 90 s)", len(hb) >= 3 and s["exit"]["child"]["max_heartbeat_gap_s"] <= 90, hb)

    for code_in, want, wcode in (("2", "driver_stop", 2), ("5", "session_cap", 5)):
        r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
        code, cls, lines = run(r2, here, ["-TestExit", code_in])
        check("driver-own exit %s is classified %s (exit %d, no lock)" % (code_in, want, wcode), cls == want and code == wcode and not locked(r2), lines)
    r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    code, cls, lines = run(r2, here, ["-TestExit", "3"])
    check("driver exit 3 (not a frozen driver code) is driver_error and locks", cls == "driver_error" and code == 6 and locked(r2), lines)

    # External termination of the owned driver child, then the single restart.
    def kill_when_launched(r, out):
        t0 = time.time()
        while time.time() - t0 < 60:
            for ss in sessions(r):
                lp = os.path.join(ss["dir"], "driver_launch.json")
                if os.path.exists(lp) and os.path.exists(os.path.join(ss["dir"], "driver_start.json")) and not ss.get("exit"):
                    rec = host.read_json(lp)
                    if host.create_time(rec["pid"]) == rec["create_time"]:
                        time.sleep(1.0)
                        out.append(subprocess.run(["taskkill.exe", "/PID", str(rec["pid"]), "/F"], capture_output=True, text=True).returncode)
                        return
            time.sleep(0.3)

    def killed_session(r, resume=False):
        out = []
        th = threading.Thread(target=kill_when_launched, args=(r, out))
        th.start()
        code, cls, lines = run(r, here, ["-TestExit", "0", "-TestSleep", "60"], resume=resume)
        th.join(70)
        return code, cls, lines, out

    rk = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    with open(os.path.join(rk, "_job_abc.out"), "w") as fh:
        fh.write("B2_FIT 1 2 3\n")
    with open(os.path.join(rk, "jobs.csv"), "w") as fh:
        fh.write("job_id,jtype\nmout-s1-r1,mout\nmwarp-s1-r1,mwarp\n")
    code, cls, lines, out = killed_session(rk)
    s = last(rk)
    ev = s["exit"].get("evidence") or {}
    check("external termination (TerminateProcess of the owned child): no wrapper exit record, rc 1 / 0x00000001 -> external_terminated, exit 7, no lock",
          out == [0] and cls == "external_terminated" and code == 7 and s["exit"]["child"]["rc_hex"] == "0x00000001"
          and s["exit"]["child"]["exit_record"] is None and not locked(rk), (out, lines))
    check("evidence preserved and hashed (job temp output, jobs.csv, driver stdout/start/launch records); jobs.csv fingerprint recorded",
          s["exit"].get("evidence_preserved") is True and {"_job_abc.out", "jobs.csv", "driver_start.json", "driver_launch.json"} <= set(ev)
          and s["exit"]["jobs_at_exit"]["rows"] == 2, ev)
    code, cls, lines = run(rk, here, ["-TestExit", "0"])
    check("after an external_terminated exit a fresh (non-resume) session is refused", code == 4 and cls == "refused" and "only --resume" in " ".join(lines), lines)
    # No-rerun / tamper protection on copies of this ledger.
    rt = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    shutil.rmtree(rt)
    shutil.copytree(rk, rt)
    with open(os.path.join(rt, "jobs.csv"), "w") as fh:
        fh.write("job_id,jtype\nmout-s1-r1,mout\n")
    code, cls, lines = run(rt, here, ["-TestExit", "0"], resume=True)
    check("no-rerun protection: a recorded job removed from jobs.csv after the kill refuses --resume and locks (evidence_tampered)",
          code == 6 and cls == "evidence_tampered" and locked(rt), lines)
    rt2 = rt + "_b"
    shutil.copytree(rk, rt2)
    with open(os.path.join(last(rt2)["dir"], "evidence", "_job_abc.out"), "a") as fh:
        fh.write("x")
    code, cls, lines = run(rt2, here, ["-TestExit", "0"], resume=True)
    check("preserved evidence edited after the kill refuses --resume and locks", code == 6 and cls == "evidence_tampered" and locked(rt2), lines)
    rt3 = rt + "_c"
    shutil.copytree(rk, rt3)
    code, cls, lines, out = killed_session(rt3, resume=True)
    check("second interruption: the resumed session killed again is second_interruption and locks; then every stage is refused",
          out == [0] and cls == "second_interruption" and code == 6 and locked(rt3)
          and run(rt3, here, ["-TestExit", "0"])[:2] == (4, "refused"), (out, lines))
    code, cls, lines = run(rk, here, ["-TestExit", "0"], resume=True)
    s = last(rk)
    check("single restart: --resume of the classified session runs (resume_of recorded, driver gets -Resume) and ends stage_done",
          code == 0 and cls == "stage_done" and s["start"]["resume_of"] == sessions(rk)[-2]["id"]
          and "-Resume" in host.read_json(os.path.join(s["dir"], "driver_launch.json"))["argv"], lines)
    code, cls, lines = run(rk, here, ["-TestExit", "0"], resume=True)
    check("restart ceiling: a second --resume in the stage is refused", code == 4 and cls == "refused" and not locked(rk), lines)
    code, cls, lines, out = killed_session(rk)
    check("restart ceiling: any later external kill in a stage that already restarted is second_interruption and locks",
          cls == "second_interruption" and code == 6 and locked(rk), (out, lines))

    r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    code, cls, lines = run(r2, here, ["-TestExit", "3", "-TestHardExit"])
    check("unknown exit: no wrapper exit record and rc 3 -> unknown, locks", cls == "unknown" and code == 6 and locked(r2), lines)
    r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    code, cls, lines = run(r2, here, ["-TestExit", "-1073741510", "-TestHardExit"])
    check("console-control exit code 0xC000013A -> console_control, locks", cls == "console_control" and code == 6 and locked(r2)
          and last(r2)["exit"]["child"]["rc_hex"] == "0xC000013A" and last(r2)["exit"]["child"]["rc_unsigned"] == 3221225786, lines)
    r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    code, cls, lines = run(r2, here, ["-TestExit", "0", "-TestSleep", "4"], heartbeat_s=60, heartbeat_stale_s=2)
    check("stale heartbeat: a telemetry gap during the run -> telemetry_gap, locks", cls == "telemetry_gap" and code == 6 and locked(r2), lines)
    r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    code, cls, lines = run(r2, here, ["-TestExit", "0"], probe=FakeProbe(power_events=1))
    check("a sleep/resume/shutdown event during the run -> telemetry_gap, locks", cls == "telemetry_gap" and locked(r2), lines)

r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
code, cls, lines = run(r2, here, ["-TestExit", "0"], probe=FakeProbe(ram=3.9))
s = last(r2)
check("RAM floor: 3.9 GiB available -> gate_refused (exit 3), gate.json records ram_floor FAIL, no canary or driver launched, no lock",
      code == 3 and cls == "gate_refused" and not s["gate"]["passed"] and "ram_floor" in s["exit"]["failed"]
      and not os.path.exists(os.path.join(s["dir"], "driver_launch.json")) and not os.path.exists(os.path.join(s["dir"], "canary_launch.json"))
      and not locked(r2), lines)
r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
code, cls, lines = run(r2, here, ["-TestExit", "0"], probe=FakeProbe(static=static_with(power={"ac_line_status": 0})))
check("battery power -> gate_refused and no driver launched (in an agent-owned job the canary locks first)",
      (code == 6 and cls == "agent_job" if ENV_AGENT_JOB else code == 3 and "ac_power" in last(r2)["exit"]["failed"])
      and not os.path.exists(os.path.join(last(r2)["dir"], "driver_launch.json")), lines)
r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
code, cls, lines = run(r2, here, ["-TestExit", "0"], probe=FakeProbe(self_facts=self_with(ancestry=[{"pid": 1, "name": "pythonw.exe"}, {"pid": 2, "name": "claude.exe"}])))
check("agent ancestry: supervisor under claude.exe -> agent_ancestry, LOCKED.json, no gate, canary or driver", code == 6 and cls == "agent_ancestry" and locked(r2)
      and last(r2)["gate"] is None and not os.path.exists(os.path.join(last(r2)["dir"], "canary_launch.json")), lines)
check("a locked track refuses every later session", run(r2, here, ["-TestExit", "0"])[:2] == (4, "refused"))
r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
code, cls, lines = run(r2, here, ["-TestExit", "0"], probe=FakeProbe(self_facts=self_with(console_hwnd=4242, console_visible=True)))
check("console exposure: a supervisor with a console window -> console_exposure, locks", code == 6 and cls == "console_exposure" and locked(r2), lines)
r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
os.makedirs(os.path.join(r2, "supervisor", "20261027T000000Z-S1-deadbeef"))
host.write_json_durable(os.path.join(r2, "supervisor", "20261027T000000Z-S1-deadbeef", "start.json"), {"mode": "test", "stage": "S1"})
code, cls, lines = run(r2, here, ["-TestExit", "0"])
check("missing telemetry: a session with a start record and no exit record (dead supervisor) -> unattributed, locks, nothing launched",
      code == 6 and cls == "unattributed" and locked(r2) and len(sessions(r2)) == 1, lines)
r2 = tempfile.mkdtemp(prefix="res_", dir=ROOT)
code, cls, lines = run(r2, here, ["-TestExit", "0"], stage="S2")
check("supervisor refuses a stage without its AUTHORIZE B3V31 line (scratch authorizes S1 only) and writes nothing",
      code == 4 and "requires the line 'AUTHORIZE B3V31 S2'" in " ".join(lines) and os.listdir(r2) == [], lines)

# ---------------------------------------------------------------- 5. verify-launch refusals (synthetic records)
vr = tempfile.mkdtemp(prefix="vl_", dir=ROOT)
table = host.process_table()
me = {"console_hwnd": 0, "job_agent_owned": False, "in_job": True, "job_members": 3}
items = dict((n, o) for n, o, _ in host.verify_launch("S0", os.getpid(), vr, False, {}, me, table))
check("verify-launch: no supervisor session in the environment -> refused at supervisor_session", items == {"supervisor_session": False}, items)
os.makedirs(os.path.join(vr, "elsewhere"))
items = dict((n, o) for n, o, _ in host.verify_launch("S0", os.getpid(), vr, False,
                                                     {"B3V3_SUPERVISOR_SESSION": "x", "B3V3_SUPERVISOR_DIR": os.path.join(vr, "elsewhere")}, me, table))
check("verify-launch: a session directory outside results/supervisor is refused", items == {"supervisor_session": False}, items)
sd = os.path.join(vr, "supervisor", "sess1")
os.makedirs(sd)
host.write_json_durable(os.path.join(sd, "start.json"), {"mode": "test", "stage": "S0", "pid": os.getpid(), "config": test_cfg([], "S0")})
old = (host.utcnow() - datetime.timedelta(seconds=120)).isoformat()
host.write_json_durable(os.path.join(sd, "heartbeat.json"), {"t": old})
host.write_json_durable(os.path.join(sd, "gate.json"), {"t": host.iso(), "passed": False, "items": [], "canary": {"duration_s": 2}})
env = {"B3V3_SUPERVISOR_SESSION": "sess1", "B3V3_SUPERVISOR_DIR": sd}
items = dict((n, o) for n, o, _ in host.verify_launch("S0", os.getpid(), vr, False, env, me, table))
check("verify-launch: test-mode/non-production session, non-supervisor parent, no wrapper record, stale heartbeat, unpassed gate all refused",
      not items["stage_mode"] and not items["driver_parent_is_supervisor"] and not items["driver_start_record"]
      and not items["supervisor_fresh"] and not items["host_gate_recorded"] and items["ledger"], items)
items = dict((n, o) for n, o, _ in host.verify_launch("S0", os.getpid(), vr, False, env, {"console_hwnd": 9, "job_agent_owned": True}, table))
check("verify-launch: a driver with a console or in an agent-owned job is refused", not items["driver_no_console"] and not items["driver_no_agent_job"], items)
host.write_json_durable(os.path.join(vr, "supervisor", "LOCKED.json"), {"reason": "test lock"})
items = dict((n, o) for n, o, _ in host.verify_launch("S0", os.getpid(), vr, False, env, me, table))
check("verify-launch: a locked track is refused (ledger)", not items["ledger"], items)

# ---------------------------------------------------------------- 6. driver host-layer refusal and locked stages (real v3 tree untouched)
def snapshot(d):
    """Files outside supervisor/ (with sizes) plus the set of supervisor entries; a live session's heartbeat may grow meanwhile."""
    sd = os.path.join(d, "supervisor")
    files = sorted((os.path.relpath(os.path.join(a, f), d), os.path.getsize(os.path.join(a, f))) for a, _, fs in os.walk(d) for f in fs
                   if not os.path.join(a, f).startswith(sd + os.sep))
    return files, sorted(os.listdir(sd)) if os.path.isdir(sd) else None


real_res = os.path.join(HERE, "results")
before = snapshot(real_res)
with open(os.path.join(HERE, "AUTHORIZATION.txt"), encoding="utf-8-sig") as fh:
    real_auth = [x.strip() for x in fh]
for stg in host.STAGES:
    if "%s %s" % (host.AUTH_TOKEN, stg) in real_auth:
        # Never exercise an authorized stage against the real namespace (a preflight runs inside a live session).
        check("real v3 directory: %s is authorized; not exercised here" % stg, True)
        continue
    lines = []
    code, cls = sup.run_stage(stg, log=lines.append)
    check("real v3 directory: supervisor run-stage %s refused (no AUTHORIZE B3V31 line), nothing written" % stg,
          code == 4 and "requires the line 'AUTHORIZE B3V31 %s'" % stg in " ".join(lines) and snapshot(real_res) == before, lines)
p = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "b3v3_supervisor.py"), "run-stage", "--stage", "K"], capture_output=True, text=True)
check("cell K is not a supervisor stage (argument validation)", p.returncode == 2 and "invalid choice" in p.stderr, p.stderr)
lines = []
code, cls = sup.run_stage("S1", here=HERE, results=os.path.join(ROOT, "x"), probe=FakeProbe(), log=lines.append)
check("stage mode refuses synthetic facts / non-production configuration", code == 4 and "frozen production configuration" in " ".join(lines), lines)
lines = []
code, cls = sup.run_stage("S1", here=HERE, results=real_res, cfg=test_cfg([]), mode="test", log=lines.append)
check("test mode refuses the real v3 results namespace", code == 4 and "outside the v3 tree" in " ".join(lines) and snapshot(real_res) == before, lines)
p = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-File", os.path.join(HERE, "b3v3_launch_driver.ps1"), "-SelfTest"],
                   capture_output=True, text=True, env={k: v for k, v in os.environ.items() if not k.startswith("B3V3_")})
check("launch wrapper refuses without a supervisor session (exit 4)", p.returncode == 4 and "B3V3_WRAPPER_REFUSED" in p.stdout, p.stdout)

# Scratch copy of the v3 tree with a temporary authorization: the driver must refuse before creating anything.
repo = os.path.join(ROOT, "repo")
dst = os.path.join(repo, "dev", "experiments", "tvp_boundary_inference_b3_v31")
shutil.copytree(HERE, dst, ignore=shutil.ignore_patterns("results", "__pycache__"))
os.makedirs(os.path.join(repo, "dev", "experiments", "tvp_boundary_inference_b2"))
shutil.copy2(os.path.join(HERE, "..", "tvp_boundary_inference_b2", "seeds.csv"), os.path.join(repo, "dev", "experiments", "tvp_boundary_inference_b2"))
with open(os.path.join(dst, "AUTHORIZATION.txt"), "w") as fh:
    fh.write("AUTHORIZE B3V31 S0\n")
dres = os.path.join(ROOT, "drv_res")
os.makedirs(dres)


def drv(args):
    env = {k: v for k, v in os.environ.items() if not k.startswith("B3V3_")}
    q = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-File", os.path.join(dst, "run_b3.ps1"),
                        "-GaussExe", os.path.join(ROOT, "no_such_tgauss.exe")] + args, capture_output=True, text=True, env=env)
    return q.returncode, q.stdout + q.stderr


code, txt = drv(["-Stage", "S0", "-ResultsDir", dres])
check("driver (authorized scratch copy) refuses an unsupervised launch: B3V3_REFUSED host layer, exit 4, nothing created",
      code == 4 and "B3V3_REFUSED host layer" in txt and "supervisor_session FAIL" in txt and os.listdir(dres) == [], txt)
env_spoof = dict(os.environ, B3V3_SUPERVISOR_SESSION="sess1", B3V3_SUPERVISOR_DIR=os.path.join(dres, "supervisor", "sess1"))
os.makedirs(env_spoof["B3V3_SUPERVISOR_DIR"])
shutil.copy2(os.path.join(sd, "start.json"), env_spoof["B3V3_SUPERVISOR_DIR"])
q = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-File", os.path.join(dst, "run_b3.ps1"),
                    "-Stage", "S0", "-ResultsDir", dres, "-GaussExe", os.path.join(ROOT, "no_such_tgauss.exe")], capture_output=True, text=True, env=env_spoof)
check("driver refuses spoofed supervisor variables (records not from a live parent supervisor)", q.returncode == 4 and "B3V3_REFUSED host layer" in q.stdout
      and sorted(os.listdir(dres)) == ["supervisor"], q.stdout)
dres2 = os.path.join(ROOT, "drv_res2")
os.makedirs(dres2)
ids = ["inve-s1"] + ["geq-%s-s1-r%d" % (t, r) for r in range(1, 6) for t in ("mout", "mwarp", "moracle")]
with open(os.path.join(dres2, "jobs.csv"), "w") as fh:
    fh.write("job_id,jtype\n" + "".join("%s,x\n" % i for i in ids))
with open(os.path.join(dres2, "run_state.json"), "w") as fh:
    json.dump({"sessions": [{"stage": "S0", "restarts": 0, "session_min": 1.0, "end_reason": None}]}, fh)
code, txt = drv(["-Stage", "S0", "-DryRun", "-Resume", "-ResultsDir", dres2])
check("no-rerun under the v3 driver: -Resume plans 0 jobs when all 16 S0 jobs are recorded (dry run, nothing runs)",
      code == 0 and "B3 v3 stage S0: 0 GAUSS jobs to run, 0 optimized fit starts" in txt and "already recorded 16" in txt, txt)
code, txt = drv(["-Stage", "S1", "-DryRun", "-ResultsDir", dres2])
check("authorized-S0 scratch copy still refuses S1 (not authorized)", code == 4 and "B3V3_REFUSED stage S1 requires the line 'AUTHORIZE B3V31 S1'" in txt, txt)

# ---------------------------------------------------------------- cleanup: every owned child has exited
alive = [pid for pid, ct in OWNED if ct is not None and host.create_time(pid) == ct]
check("cleanup: all %d owned throwaway child processes have exited" % len(OWNED), not alive and (ENV_AGENT_JOB or len(OWNED) >= 10), alive)
shutil.rmtree(ROOT, ignore_errors=True)
check("cleanup: temporary directories removed", not os.path.exists(ROOT))

if N[1] == 0:
    print("ALL %d CHECKS PASSED" % N[0])
    sys.exit(0)
print("%d CHECKS FAILED" % N[1])
sys.exit(1)
