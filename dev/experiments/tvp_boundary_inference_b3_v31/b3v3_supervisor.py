"""B3 protocol v3.1 console-less supervisor (Host-Isolation Amendment HI-1, 2026-10-27; Operational Hotfix HF-1, 2026-10-28).

v3.1 is the v3 supervisor with only the substitutions listed in
verify_b3_freeze.py SUPERVISOR_SUBS: this docstring, the token in it, and
driver_args(), which now builds the driver's wrapper arguments (same values
as v3) so that test_b3v31_wrapper_path.py drives the exact production
argument list through launch_child() and the wrapper's driver branch.

Intended to run as `pythonw.exe` (no console) from a one-shot Task Scheduler
task the owner registers (see b3v3_task_template.xml; nothing here creates,
registers, runs or edits a scheduled task). One stage session per run:

 1. Authorization (AUTHORIZE B3V31 <stage> in AUTHORIZATION.txt) and the ledger
    (no lock, no unattributed session, restart rule) -- refused with nothing
    written unless a record proves a lock.
 2. results/supervisor/<session>/start.json: PIDs, creation time, ancestry,
    session, console window, job object and members, the frozen config and the
    SHA-256 of every host-layer file; heartbeat.json/heartbeat.log every 30 s
    (flushed + fsynced) from then until exit.
 3. Isolation self-check (no console, no agent ancestor, no agent in the job);
    a failure locks the track.
 4. Host gate: available RAM >= 4.0 GiB held 5 min, AC power, sleep/hibernate
    idle off, no pending reboot / update installation, no Resource-Exhaustion
    event in the prior hour, supervisor heartbeat fresh, and the non-GAUSS
    lifetime canary (600 s at S0, 60 s otherwise) through the identical launch
    path. gate.json is written durably before any driver launch.
 5. Driver: b3v3_launch_driver.ps1 -> run_b3.ps1 with CREATE_NO_WINDOW |
    CREATE_NEW_PROCESS_GROUP; exit.json holds the exit code in decimal and hex
    and its deterministic class. Locking classes write LOCKED.json; an
    external_terminated exit preserves the evidence a single --resume needs.

    pythonw.exe b3v3_supervisor.py run-stage --stage S0 [--resume | --continue]
"""

import argparse
import os
import secrets
import shutil
import subprocess
import sys
import threading
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b3v3_host as host  # noqa: E402

HOST_FILES = ["b3v3_host.py", "b3v3_supervisor.py", "b3v3_launch_driver.ps1", "b3v3_canary.ps1"]
EXIT_CODE = {"stage_done": 0, "selftest_ok": 0, "driver_stop": 2, "gate_refused": 3, "refused": 4, "driver_refused": 4, "session_cap": 5,
             "external_terminated": 7}


class Heartbeat(threading.Thread):
    """Flushed heartbeat every `period` s: heartbeat.json (atomic replace) plus one line in heartbeat.log."""

    def __init__(self, sdir, period, probe):
        super().__init__(daemon=True)
        self.sdir, self.period, self.probe = sdir, period, probe
        self.stop_ev = threading.Event()
        self.child = None
        self.seq = 0

    def beat(self):
        self.seq += 1
        c = self.child
        rec = {"t": host.iso(), "epoch": time.time(), "seq": self.seq, "pid": os.getpid(),
               "child_pid": c.pid if c else None, "child_alive": (c.poll() is None) if c else None}
        try:
            rec["avail_ram_gb"] = host.avail_ram_gb()
        except OSError:
            rec["avail_ram_gb"] = None
        host.write_json_durable(os.path.join(self.sdir, "heartbeat.json"), rec)
        host.append_line_durable(os.path.join(self.sdir, "heartbeat.log"), "%s %.3f %d %s %s %s" % (
            rec["t"], rec["epoch"], rec["seq"], rec["child_pid"], rec["child_alive"], rec["avail_ram_gb"]))

    def run(self):
        while not self.stop_ev.wait(self.period):
            self.beat()

    def beat_epochs(self):
        p = os.path.join(self.sdir, "heartbeat.log")
        if not os.path.exists(p):
            return []
        with open(p, encoding="utf-8") as fh:
            return [float(line.split()[1]) for line in fh if line.strip()]


def driver_args(stage, resume, cont, cfg):
    """The driver's wrapper arguments (HF-1: one definition, shared by run_stage and test_b3v31_wrapper_path.py)."""
    return ["-Stage", stage] + (["-Resume"] if resume else []) + (["-Continue"] if cont else []) + list(cfg["wrapper_extra"])


def launch_child(sdir, here, kind, wrapper_args, hb, probe, cfg, resume_of):
    """The identical launch path for canary, self-test and driver: wrapper under CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP."""
    wrapper = os.path.join(here, "b3v3_launch_driver.ps1")
    argv = ["powershell.exe", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-File", wrapper] + list(wrapper_args)
    env = dict(os.environ)
    env.update({"B3V3_SUPERVISOR_SESSION": os.path.basename(sdir), "B3V3_SUPERVISOR_DIR": sdir, "B3V3_CHILD_KIND": kind})
    for rec in ("_start.json", "_exit.json"):
        if os.path.exists(os.path.join(sdir, kind + rec)):
            raise RuntimeError("%s record already exists in %s" % (kind + rec, sdir))
    t0, e0 = host.utcnow(), time.time()
    with open(os.path.join(sdir, kind + ".stdout.txt"), "wb") as fo, open(os.path.join(sdir, kind + ".stderr.txt"), "wb") as fe:
        p = subprocess.Popen(argv, cwd=here, env=env, stdin=subprocess.DEVNULL, stdout=fo, stderr=fe, creationflags=host.LAUNCH_FLAGS)
        host.write_json_durable(os.path.join(sdir, kind + "_launch.json"), {
            "t": host.iso(t0), "kind": kind, "pid": p.pid, "create_time": host.create_time(p.pid), "argv": argv,
            "creation_flags": "0x%08X" % host.LAUNCH_FLAGS, "cwd": here})
        hb.child = p
        rc = p.wait()
    t1, e1 = host.utcnow(), time.time()
    hb.child = None
    gap = host.max_heartbeat_gap([e for e in hb.beat_epochs() if e0 <= e <= e1], e0, e1)
    pe = probe.power_events_since(t0)

    def rd(name):
        q = os.path.join(sdir, name)
        return host.read_json(q) if os.path.exists(q) else None

    ds, de = rd(kind + "_start.json"), rd(kind + "_exit.json")
    with open(os.path.join(sdir, kind + ".stdout.txt"), encoding="utf-8", errors="replace") as fh:
        marker = "CANARY_OK" in fh.read()
    if de is not None:
        de["marker"] = marker
    cls = _classify(kind, rc, ds, de, gap, pe, resume_of, cfg)
    return {"kind": kind, "pid": p.pid, "rc": rc, "rc_unsigned": rc & 0xFFFFFFFF, "rc_hex": host.hex32(rc), "class": cls,
            "started": host.iso(t0), "ended": host.iso(t1), "duration_s": round(e1 - e0, 2), "max_heartbeat_gap_s": None if gap is None else round(gap, 2),
            "power_events": pe, "start_record": ds, "exit_record": de, "marker": marker}


def _classify(kind, rc, ds, de, gap, pe, resume_of, cfg):
    # The stale threshold is the frozen 90 s; a test config may only tighten it (never loosen).
    stale = min(cfg["heartbeat_stale_s"], host.HEARTBEAT_STALE_S)
    g = gap if gap is None else (gap if gap <= stale else host.HEARTBEAT_STALE_S + 1)
    return host.classify_exit(kind, rc, ds, de, g, pe, resume_of)


def preserve_evidence(sdir, results):
    """Copy the interrupted session's driver evidence (job temp output, run log/state, jobs.csv) and hash it."""
    ev = os.path.join(sdir, "evidence")
    os.makedirs(ev, exist_ok=True)
    out = {}
    if os.path.isdir(results):
        for name in sorted(os.listdir(results)):
            if name.startswith("_job_") or name in ("run_log.txt", "run_state.json", "jobs.csv"):
                src = os.path.join(results, name)
                if os.path.isfile(src):
                    shutil.copy2(src, os.path.join(ev, name))
                    out[name] = host.file_sha256(os.path.join(ev, name))
    for name in ("driver.stdout.txt", "driver.stderr.txt", "driver_start.json", "driver_launch.json"):
        if os.path.exists(os.path.join(sdir, name)):
            shutil.copy2(os.path.join(sdir, name), os.path.join(ev, name))
            out[name] = host.file_sha256(os.path.join(ev, name))
    return out


def write_lock(sup_root, cls, reason, sid):
    os.makedirs(sup_root, exist_ok=True)
    p = os.path.join(sup_root, "LOCKED.json")
    if not os.path.exists(p):
        host.write_json_durable(p, {"t": host.iso(), "class": cls, "reason": reason, "session": sid})


def run_stage(stage, resume=False, cont=False, here=HERE, results=None, probe=None, cfg=None, mode="stage", log=print):
    """One supervised stage session. Returns (exit code, class). The CLI passes only stage/resume/cont."""
    results = os.path.abspath(results or os.path.join(here, "results"))
    probe = probe or host.RealProbe()
    cfg = cfg or host.production_config(stage)
    if mode == "test":
        inside = os.path.normcase(results).startswith(os.path.normcase(os.path.abspath(HERE)))
        if inside or not cfg["wrapper_extra"] or cfg["wrapper_extra"][0] != "-SelfTest":
            log("B3V3_SUPERVISOR_REFUSED test mode needs a results directory outside the v3 tree and a -SelfTest child")
            return 4, "refused"
    elif cfg != host.production_config(stage) or not isinstance(probe, host.RealProbe):
        log("B3V3_SUPERVISOR_REFUSED stage mode runs only the frozen production configuration with live host facts")
        return 4, "refused"
    auth = os.path.join(here, "AUTHORIZATION.txt")
    lines = []
    if os.path.exists(auth):
        with open(auth, encoding="utf-8-sig") as fh:
            lines = [x.strip() for x in fh]
    if lines.count("%s %s" % (host.AUTH_TOKEN, stage)) != 1:
        log("B3V3_SUPERVISOR_REFUSED stage %s requires the line '%s %s' in a committed AUTHORIZATION.txt" % (stage, host.AUTH_TOKEN, stage))
        return 4, "refused"
    if resume and cont:
        log("B3V3_SUPERVISOR_REFUSED --resume and --continue are exclusive")
        return 4, "refused"
    sup_root = os.path.join(results, "supervisor")
    ok, why, lock = host.check_ledger(sup_root, results, stage, resume, mode=mode)
    if not ok:
        if lock:
            write_lock(sup_root, lock, why, None)
            log("B3V3_SUPERVISOR_LOCKED %s: %s" % (lock, why))
            return 6, lock
        log("B3V3_SUPERVISOR_REFUSED %s" % why)
        return 4, "refused"
    mine = [s for s in host.load_sessions(sup_root) if s["start"] and s["start"].get("mode") == mode
            and s["start"].get("stage") == stage and s["exit"] and s["exit"].get("launched")]
    resume_of = mine[-1]["id"] if resume else None
    # Once a stage has used its restart, any later external kill in that stage is its second interruption.
    restarted = resume_of or next((s["start"]["resume_of"] for s in mine if s["start"].get("resume_of")), None)
    sid = "%s-%s-%s" % (host.utcnow().strftime("%Y%m%dT%H%M%SZ"), stage, secrets.token_hex(4))
    sdir = os.path.join(sup_root, sid)
    os.makedirs(sdir)
    me = probe.self_facts()
    host.write_json_durable(os.path.join(sdir, "start.json"), {
        "t": host.iso(), "mode": mode, "stage": stage, "resume_of": resume_of, "continue": bool(cont), "pid": os.getpid(),
        "create_time": host.create_time(os.getpid()), "image": os.path.basename(sys.executable), "argv": sys.argv, "self": me,
        "config": cfg, "probe": getattr(probe, "name", "?"), "host_files": {f: host.file_sha256(os.path.join(HERE, f)) for f in HOST_FILES},
        "pid_note": "child PIDs and creation times are in <kind>_launch.json"})
    hb = Heartbeat(sdir, cfg["heartbeat_s"], probe)
    hb.beat()                       # the first beat is synchronous: heartbeat.json exists before any check reads it
    hb.start()

    def finish(cls, launched, extra=None):
        rec = {"t": host.iso(), "class": cls, "launched": launched, "locking": cls in host.LOCKING, "jobs_at_exit": host.jobs_fingerprint(results)}
        rec.update(extra or {})
        hb.stop_ev.set()
        hb.join(10)
        hb.beat()
        host.write_json_durable(os.path.join(sdir, "exit.json"), rec)
        if cls in host.LOCKING:
            write_lock(sup_root, cls, "session %s ended %s" % (sid, cls), sid)
        log("B3V3_SUPERVISOR_EXIT session=%s class=%s%s" % (sid, cls, "" if "child" not in rec else " rc=%d (%s)" % (rec["child"]["rc"], rec["child"]["rc_hex"])))
        return (6 if cls in host.LOCKING else EXIT_CODE.get(cls, 1)), cls

    try:
        items, lockc = host.evaluate_self(me)
        if lockc and cfg["enforce_isolation"]:
            return finish(lockc, False, {"isolation": [{"item": n, "ok": o, "evidence": e} for n, o, e in items]})
        samples = []
        w0 = probe.now()
        while True:
            el = (probe.now() - w0).total_seconds()
            samples.append((round(el, 1), probe.avail_ram_gb()))
            if samples[-1][1] < cfg["ram_floor_gb"] or el >= cfg["ram_window_s"]:
                break
            probe.sleep(cfg["ram_sample_s"])
        static = probe.static_host_facts()
        canary = None
        if samples[-1][1] >= cfg["ram_floor_gb"]:
            canary = launch_child(sdir, here, "canary", ["-Stage", stage, "-Canary", "-Seconds", str(cfg["canary_s"])], hb, probe, cfg, None)
            if canary["class"] in host.LOCKING:
                return finish(canary["class"], False, {"canary": canary})
        hb_age = round((host.utcnow() - host.parse_iso(host.read_json(os.path.join(sdir, "heartbeat.json"))["t"])).total_seconds(), 1)
        gate = host.evaluate_gate(stage, samples, static, items, hb_age, canary, cfg["canary_s"], cfg["ram_floor_gb"], cfg["ram_window_s"])
        passed = all(ok for _, ok, _ in gate)
        host.write_json_durable(os.path.join(sdir, "gate.json"), {
            "t": host.iso(), "session": sid, "stage": stage, "passed": passed, "items": [{"item": n, "ok": o, "evidence": e} for n, o, e in gate],
            "ram_samples": samples, "static": static, "canary": canary})
        for n, o, e in gate:
            log("HOSTGATE %s %s %s" % (n, "PASS" if o else "FAIL", e))
        if not passed:
            return finish("gate_refused", False, {"failed": [n for n, o, _ in gate if not o]})
        args = driver_args(stage, resume, cont, cfg)
        child = launch_child(sdir, here, "driver", args, hb, probe, cfg, restarted)
        extra = {"child": child}
        if child["class"] in host.RESTARTABLE:
            extra["evidence"] = preserve_evidence(sdir, results)
            extra["evidence_preserved"] = bool(extra["evidence"])
        return finish(child["class"], True, extra)
    except Exception as e:  # noqa: BLE001 -- any supervisor fault is an unattributed exit and locks
        return finish("unattributed", False, {"error": "%s: %s" % (type(e).__name__, e)})


def main(argv):
    ap = argparse.ArgumentParser(prog="b3v3_supervisor.py")
    sub = ap.add_subparsers(dest="cmd", required=True)
    rs = sub.add_parser("run-stage")
    rs.add_argument("--stage", required=True, choices=host.STAGES)
    g = rs.add_mutually_exclusive_group()
    g.add_argument("--resume", action="store_true")
    g.add_argument("--continue", dest="cont", action="store_true")
    a = ap.parse_args(argv)
    code, _ = run_stage(a.stage, resume=a.resume, cont=a.cont)
    return code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
