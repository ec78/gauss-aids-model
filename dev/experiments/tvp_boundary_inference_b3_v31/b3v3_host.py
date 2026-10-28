"""B3 protocol v3.1 host layer (Host-Isolation Amendment HI-1, 2026-10-27; v3.1 = v3 with only AUTH_TOKEN changed, HF-1).

Operational only: nothing here reads, writes or decides any statistical
quantity. Three parts, all used by b3v3_supervisor.py and by run_b3.ps1:

1. Read-only host facts (ctypes / winreg / wevtutil / powercfg queries):
   process table and ancestry, console window, job-object membership,
   session, available physical RAM, AC power, sleep/hibernate timeouts,
   pending reboot / update installation, Resource-Exhaustion and power
   events. Nothing is ever set, registered, terminated or changed.
2. Pure, deterministic rules: the frozen host gate (evaluate_gate), the exit
   classification (classify_exit) and the restart/lock ledger
   (check_ledger). Tests drive these with synthetic facts.
3. `verify-launch`, called by run_b3.ps1 before it creates or runs anything:
   the driver refuses unless it is the direct child of a live stage-mode
   supervisor session whose host gate passed and is durably recorded.

    python -I -B b3v3_host.py verify-launch --stage S1 --driver-pid N --results DIR [--resume]
    python -I -B b3v3_host.py child-facts       # JSON: console window and job ownership as seen by a child
    python -I -B b3v3_host.py probe             # JSON: current host facts (read-only)
"""

import ctypes
import ctypes.wintypes as wt
import datetime
import hashlib
import json
import os
import re
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- frozen HI-1 constants
STAGES = ("S0", "S1", "S2", "S3", "S4")
AUTH_TOKEN = "AUTHORIZE B3V31"           # HF-1: no v1, v2 or v3 token authorizes v3.1
RAM_FLOOR_GB = 4.0                  # available physical memory, GiB (2**30 bytes)
RAM_WINDOW_S = 300                  # held continuously for five minutes
RAM_SAMPLE_S = 10
HEARTBEAT_S = 30
HEARTBEAT_STALE_S = 90              # three missed beats = stale / telemetry gap
CANARY_S = {"S0": 600, "S1": 60, "S2": 60, "S3": 60, "S4": 60}
GATE_MAX_AGE_S = 1800               # a gate record older than this cannot license a launch
REX_LOOKBACK_S = 3600               # no Resource-Exhaustion event in the prior hour
MAX_RESTARTS_PER_STAGE = 1
AGENT_IMAGES = {"claude.exe", "codex.exe", "orca.exe", "node.exe", "code.exe", "cursor.exe", "chatgpt.exe"}
SUPERVISOR_IMAGES = {"pythonw.exe", "python.exe"}
CREATE_NO_WINDOW = 0x08000000
CREATE_NEW_PROCESS_GROUP = 0x00000200
LAUNCH_FLAGS = CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP
STATUS_CONTROL_C_EXIT = 0xC000013A
DRIVER_CODES = {0: "stage_done", 2: "driver_stop", 4: "driver_refused", 5: "session_cap"}
# Every class not in RESTARTABLE or CLEAN stops and locks the track (HI-1.5).
CLEAN = {"stage_done", "driver_stop", "driver_refused", "session_cap", "canary_ok", "selftest_ok"}
RESTARTABLE = {"external_terminated"}
LOCKING = {"console_control", "console_exposure", "telemetry_gap", "telemetry_missing", "unknown", "driver_error",
           "process_crash", "second_interruption", "unattributed", "agent_ancestry", "agent_job", "evidence_tampered",
           "canary_failed"}


def utcnow():
    return datetime.datetime.now(datetime.timezone.utc)


def iso(t=None):
    return (t or utcnow()).isoformat(timespec="milliseconds")


def parse_iso(s):
    return datetime.datetime.fromisoformat(s)


def write_json_durable(path, obj):
    """Write-then-rename with flush + fsync, so a record is either complete or absent."""
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def append_line_durable(path, line):
    with open(path, "a", encoding="utf-8", newline="\n") as fh:
        fh.write(line + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def read_json(path):
    with open(path, encoding="utf-8-sig") as fh:
        return json.load(fh)


def file_sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


# ---------------------------------------------------------------- read-only host facts (Windows)
k32 = ctypes.WinDLL("kernel32", use_last_error=True)
u32 = ctypes.WinDLL("user32", use_last_error=True)
k32.GetConsoleWindow.restype = ctypes.c_void_p
k32.OpenProcess.restype = ctypes.c_void_p
k32.OpenProcess.argtypes = [wt.DWORD, wt.BOOL, wt.DWORD]
k32.CloseHandle.argtypes = [ctypes.c_void_p]
k32.GetProcessTimes.argtypes = [ctypes.c_void_p] + [ctypes.POINTER(ctypes.c_ulonglong)] * 4
k32.CreateToolhelp32Snapshot.restype = ctypes.c_void_p
k32.GetCurrentProcess.restype = ctypes.c_void_p
k32.IsProcessInJob.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.POINTER(wt.BOOL)]
k32.QueryInformationJobObject.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, wt.DWORD, ctypes.POINTER(wt.DWORD)]
u32.IsWindowVisible.argtypes = [ctypes.c_void_p]


class PROCESSENTRY32W(ctypes.Structure):
    _fields_ = [("dwSize", wt.DWORD), ("cntUsage", wt.DWORD), ("th32ProcessID", wt.DWORD), ("th32DefaultHeapID", ctypes.c_size_t),
                ("th32ModuleID", wt.DWORD), ("cntThreads", wt.DWORD), ("th32ParentProcessID", wt.DWORD), ("pcPriClassBase", ctypes.c_long),
                ("dwFlags", wt.DWORD), ("szExeFile", ctypes.c_wchar * 260)]


class MEMORYSTATUSEX(ctypes.Structure):
    _fields_ = [("dwLength", wt.DWORD), ("dwMemoryLoad", wt.DWORD), ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong), ("ullTotalVirtual", ctypes.c_ulonglong),
                ("ullAvailVirtual", ctypes.c_ulonglong), ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]


class SYSTEM_POWER_STATUS(ctypes.Structure):
    _fields_ = [("ACLineStatus", ctypes.c_ubyte), ("BatteryFlag", ctypes.c_ubyte), ("BatteryLifePercent", ctypes.c_ubyte),
                ("SystemStatusFlag", ctypes.c_ubyte), ("BatteryLifeTime", wt.DWORD), ("BatteryFullLifeTime", wt.DWORD)]


class JOBOBJECT_BASIC_LIMIT_INFORMATION(ctypes.Structure):
    _fields_ = [("PerProcessUserTimeLimit", ctypes.c_longlong), ("PerJobUserTimeLimit", ctypes.c_longlong), ("LimitFlags", wt.DWORD),
                ("MinimumWorkingSetSize", ctypes.c_size_t), ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", wt.DWORD),
                ("Affinity", ctypes.c_size_t), ("PriorityClass", wt.DWORD), ("SchedulingClass", wt.DWORD)]


class JOBOBJECT_BASIC_PROCESS_ID_LIST(ctypes.Structure):
    _fields_ = [("NumberOfAssignedProcesses", wt.DWORD), ("NumberOfProcessIdsInList", wt.DWORD), ("ProcessIdList", ctypes.c_size_t * 8192)]


def process_table():
    """{pid: (ppid, exe name)} from a toolhelp snapshot (no process handle is opened)."""
    snap = k32.CreateToolhelp32Snapshot(2, 0)
    if not snap or snap == ctypes.c_void_p(-1).value:
        raise OSError("CreateToolhelp32Snapshot failed")
    out = {}
    try:
        e = PROCESSENTRY32W()
        e.dwSize = ctypes.sizeof(e)
        ok = k32.Process32FirstW(ctypes.c_void_p(snap), ctypes.byref(e))
        while ok:
            out[int(e.th32ProcessID)] = (int(e.th32ParentProcessID), e.szExeFile)
            ok = k32.Process32NextW(ctypes.c_void_p(snap), ctypes.byref(e))
    finally:
        k32.CloseHandle(snap)
    return out


def create_time(pid):
    """Process creation FILETIME (100 ns ticks), or None if the process cannot be queried."""
    h = k32.OpenProcess(0x1000, False, pid)
    if not h:
        return None
    try:
        c, e, kk, u = (ctypes.c_ulonglong() for _ in range(4))
        if not k32.GetProcessTimes(h, ctypes.byref(c), ctypes.byref(e), ctypes.byref(kk), ctypes.byref(u)):
            return None
        return int(c.value)
    finally:
        k32.CloseHandle(h)


def ancestry(pid, table=None):
    """[{pid, name, ppid}] from pid upward; stops at a parent that exited (its PID is absent or reused)."""
    table = table if table is not None else process_table()
    chain = []
    seen = set()
    cur = pid
    while cur in table and cur not in seen and len(chain) < 64:
        seen.add(cur)
        ppid, name = table[cur]
        chain.append({"pid": cur, "name": name, "ppid": ppid})
        if ppid not in table or ppid == cur:
            break
        ct, pt = create_time(cur), create_time(ppid)
        if ct is not None and pt is not None and pt > ct:
            break                       # PID reuse: the recorded parent is younger than the child
        cur = ppid
    return chain


def console_facts():
    h = k32.GetConsoleWindow()
    return {"console_hwnd": int(h or 0), "console_visible": bool(h) and bool(u32.IsWindowVisible(ctypes.c_void_p(h)))}


def descendants(root, table):
    """root and every process whose recorded parent chain reaches it."""
    kids = {}
    for pid, (ppid, _) in table.items():
        kids.setdefault(ppid, []).append(pid)
    out, todo = set(), [root]
    while todo:
        p = todo.pop()
        if p in out:
            continue
        out.add(p)
        todo.extend(c for c in kids.get(p, []) if c != p)
    return out


def job_facts(table=None, tree_root=None):
    """Immediate job of the calling process: membership, limit flags, member names and whether an agent owns it.

    A job is agent-owned when it holds an agent process and every member outside the
    caller's own tree (descendants of tree_root) is an agent or an agent's descendant
    -- e.g. Claude Code's private tool job. Co-membership in the interactive
    session's shared job (WINWORD, OneDrive, ... alongside agents) is recorded, not
    ownership."""
    inj = wt.BOOL()
    if not k32.IsProcessInJob(k32.GetCurrentProcess(), None, ctypes.byref(inj)):
        raise OSError("IsProcessInJob failed")
    if not inj.value:
        return {"in_job": False, "limit_flags": "0x0", "job_pids": [], "job_names": [], "job_agent_owned": False, "job_foreign_non_agent": 0}
    lim = JOBOBJECT_BASIC_LIMIT_INFORMATION()
    flags = None
    if k32.QueryInformationJobObject(None, 2, ctypes.byref(lim), ctypes.sizeof(lim), None):
        flags = int(lim.LimitFlags)
    lst = JOBOBJECT_BASIC_PROCESS_ID_LIST()
    if not k32.QueryInformationJobObject(None, 3, ctypes.byref(lst), ctypes.sizeof(lst), None):
        raise OSError("QueryInformationJobObject(process list) failed: %d" % ctypes.get_last_error())
    table = table if table is not None else process_table()
    pids = [int(lst.ProcessIdList[i]) for i in range(lst.NumberOfProcessIdsInList)]
    own = descendants(tree_root if tree_root is not None else os.getpid(), table)
    agents_in = [p for p in pids if p in table and table[p][1].lower() in AGENT_IMAGES]
    foreign = [p for p in pids if p in table and p not in own and not agent_names([a["name"] for a in ancestry(p, table)])]
    return {"in_job": True, "limit_flags": "0x%x" % flags if flags is not None else "unknown", "job_pids": pids,
            "job_names": sorted({table[p][1] for p in pids if p in table}), "job_assigned": int(lst.NumberOfAssignedProcesses),
            "job_agent_owned": bool(agents_in) and not foreign, "job_foreign_non_agent": len(foreign)}


def child_facts(tree_root=None):
    """Console and job facts of the calling process (a helper sharing its parent's console and job)."""
    table = process_table()
    if tree_root is None:
        par = table.get(os.getpid(), (None,))[0]
        tree_root = table.get(par, (par,))[0]          # the wrapper's parent: the supervisor
    f = console_facts()
    j = job_facts(table, tree_root)
    f.update({k: j[k] for k in ("in_job", "limit_flags", "job_agent_owned", "job_foreign_non_agent")})
    f["job_members"] = len(j["job_pids"])
    f["job_agents"] = agent_names(j["job_names"])
    return f


def session_id(pid):
    s = wt.DWORD()
    return int(s.value) if k32.ProcessIdToSessionId(pid, ctypes.byref(s)) else None


def avail_ram_gb():
    m = MEMORYSTATUSEX()
    m.dwLength = ctypes.sizeof(m)
    if not k32.GlobalMemoryStatusEx(ctypes.byref(m)):
        raise OSError("GlobalMemoryStatusEx failed")
    return round(m.ullAvailPhys / 2 ** 30, 3)


def power_facts():
    p = SYSTEM_POWER_STATUS()
    if not k32.GetSystemPowerStatus(ctypes.byref(p)):
        raise OSError("GetSystemPowerStatus failed")
    return {"ac_line_status": int(p.ACLineStatus), "battery_flag": int(p.BatteryFlag), "battery_percent": int(p.BatteryLifePercent)}


def _run(argv):
    out = subprocess.run(argv, capture_output=True, text=True, creationflags=CREATE_NO_WINDOW)
    return out.returncode, out.stdout


def sleep_facts():
    """AC standby / hibernate idle timeouts of the active scheme (powercfg /q is a read-only query)."""
    res = {}
    for key, alias in (("standby_ac", "STANDBYIDLE"), ("hibernate_ac", "HIBERNATEIDLE")):
        rc, txt = _run(["powercfg", "/q", "SCHEME_CURRENT", "SUB_SLEEP", alias])
        m = re.search(r"Current AC Power Setting Index:\s*0x([0-9a-fA-F]+)", txt)
        res[key] = int(m.group(1), 16) if rc == 0 and m else None
    return res


def pending_reboot_facts(table=None):
    import winreg
    hits = []

    def has_key(path):
        try:
            winreg.CloseKey(winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, path, 0, winreg.KEY_READ))
            return True
        except OSError:
            return False

    if has_key(r"SOFTWARE\Microsoft\Windows\CurrentVersion\Component Based Servicing\RebootPending"):
        hits.append("CBS RebootPending")
    if has_key(r"SOFTWARE\Microsoft\Windows\CurrentVersion\WindowsUpdate\Auto Update\RebootRequired"):
        hits.append("WindowsUpdate RebootRequired")
    try:
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Control\Session Manager", 0, winreg.KEY_READ) as kk:
            v, _ = winreg.QueryValueEx(kk, "PendingFileRenameOperations")
            if v and any(x for x in v):
                hits.append("PendingFileRenameOperations")
    except OSError:
        pass
    table = table if table is not None else process_table()
    upd = sorted({n for _, n in table.values() if n.lower() == "tiworker.exe"})
    return {"pending_reboot": hits, "update_install_procs": upd}


def count_events(channel, xpath):
    """Number of matching events (wevtutil qe, read-only); None if the query fails (fail closed)."""
    rc, txt = _run(["wevtutil", "qe", channel, "/q:" + xpath, "/c:50", "/f:text"])
    if rc != 0:
        return None
    return len(re.findall(r"(?m)^Event\[\d+\]", txt))


def resource_exhaustion_events(lookback_s=REX_LOOKBACK_S):
    ms = int(lookback_s * 1000)
    a = count_events("Microsoft-Windows-Resource-Exhaustion-Detector/Operational", "*[System[TimeCreated[timediff(@SystemTime) <= %d]]]" % ms)
    b = count_events("System", "*[System[Provider[@Name='Microsoft-Windows-Resource-Exhaustion-Detector'] and TimeCreated[timediff(@SystemTime) <= %d]]]" % ms)
    return None if a is None or b is None else a + b


def power_events_since(start_utc):
    """Sleep/resume/shutdown/unexpected-shutdown events since start_utc (System log); None on query failure."""
    ms = max(1, int((utcnow() - start_utc).total_seconds() * 1000) + 1000)
    q = ("*[System[(Provider[@Name='Microsoft-Windows-Kernel-Power'] and (EventID=42 or EventID=107 or EventID=41)) or "
         "(Provider[@Name='Microsoft-Windows-Power-Troubleshooter'] and EventID=1) or "
         "(Provider[@Name='User32'] and EventID=1074) or (Provider[@Name='EventLog'] and EventID=6008)] and "
         "System[TimeCreated[timediff(@SystemTime) <= %d]]]" % ms)
    return count_events("System", q)


class RealProbe:
    """Live host facts. The supervisor CLI and verify-launch only ever use this probe."""
    name = "real"

    def now(self):
        return utcnow()

    def sleep(self, s):
        time.sleep(s)

    def avail_ram_gb(self):
        return avail_ram_gb()

    def self_facts(self):
        t = process_table()
        pid = os.getpid()
        f = {"pid": pid, "ancestry": ancestry(pid, t), "session_id": session_id(pid), "image": os.path.basename(sys.executable)}
        f.update(console_facts())
        f.update(job_facts(t))
        return f

    def static_host_facts(self):
        f = {"power": power_facts(), "sleep": sleep_facts(), "rex_events_1h": resource_exhaustion_events()}
        f.update(pending_reboot_facts())
        return f

    def power_events_since(self, start_utc):
        return power_events_since(start_utc)


# ---------------------------------------------------------------- pure rules
def agent_names(names):
    return sorted({n for n in names if n.lower() in AGENT_IMAGES})


def evaluate_self(f):
    """Isolation of the calling process: [(item, ok, evidence)] plus the locking class of the first failure."""
    chain = [a["name"] for a in f.get("ancestry", [])]
    bad_anc = agent_names(chain[1:])
    items = [
        ("no_console", f.get("console_hwnd", 1) == 0, "console_hwnd=%s visible=%s" % (f.get("console_hwnd"), f.get("console_visible"))),
        ("no_agent_ancestry", not bad_anc and bool(chain), "chain=%s agents=%s" % ("<".join(chain), bad_anc)),
        ("no_agent_job", f.get("job_agent_owned", True) is False, "in_job=%s flags=%s members=%d agent_owned=%s foreign_non_agent=%s co-member agents=%s"
         % (f.get("in_job"), f.get("limit_flags"), len(f.get("job_pids", [])), f.get("job_agent_owned"), f.get("job_foreign_non_agent"),
            agent_names(f.get("job_names", [])))),
    ]
    lock = None
    for name, ok, _ in items:
        if not ok:
            lock = {"no_console": "console_exposure", "no_agent_ancestry": "agent_ancestry", "no_agent_job": "agent_job"}[name]
            break
    return items, lock


def evaluate_gate(stage, samples, static, self_items, heartbeat_age_s, canary, canary_required_s, ram_floor=RAM_FLOOR_GB, ram_window=RAM_WINDOW_S):
    """The frozen HI-1 host gate. samples = [(seconds since window start, avail GiB)] covering the RAM window.
    ram_floor/ram_window come from the session config; verify-launch accepts only the production values."""
    items = []
    span = (samples[-1][0] - samples[0][0]) if samples else 0
    low = [g for _, g in samples if g < ram_floor]
    items.append(("ram_floor", bool(samples) and span >= ram_window and not low,
                  "%d samples over %.0f s, min %.3f GiB (floor %.1f GiB for %d s)" % (len(samples), span, min([g for _, g in samples] or [0]), ram_floor, ram_window)))
    pw = static.get("power", {})
    items.append(("ac_power", pw.get("ac_line_status") == 1, "ACLineStatus=%s battery=%s%%" % (pw.get("ac_line_status"), pw.get("battery_percent"))))
    sl = static.get("sleep", {})
    items.append(("sleep_disabled", sl.get("standby_ac") == 0 and sl.get("hibernate_ac") == 0,
                  "AC standby idle=%s hibernate idle=%s (0 = never)" % (sl.get("standby_ac"), sl.get("hibernate_ac"))))
    items.append(("no_pending_reboot", static.get("pending_reboot") == [], "indicators=%s" % static.get("pending_reboot")))
    items.append(("no_update_install", static.get("update_install_procs") == [], "procs=%s" % static.get("update_install_procs")))
    rx = static.get("rex_events_1h")
    items.append(("no_resource_exhaustion", rx == 0, "events in prior %d s=%s" % (REX_LOOKBACK_S, rx)))
    items.append(("supervisor_fresh", heartbeat_age_s is not None and heartbeat_age_s <= HEARTBEAT_STALE_S, "heartbeat age %s s (<= %d)" % (heartbeat_age_s, HEARTBEAT_STALE_S)))
    items.extend(self_items)
    cy = canary or {}
    items.append(("canary", cy.get("class") == "canary_ok" and cy.get("rc") == 0 and cy.get("marker") is True and (cy.get("duration_s") or 0) >= canary_required_s,
                  "class=%s rc=%s marker=%s duration %s s (>= %d, identical launch path)" % (cy.get("class"), cy.get("rc"), cy.get("marker"), cy.get("duration_s"), canary_required_s)))
    return items


def classify_exit(kind, rc, driver_start, driver_exit, max_gap_s, power_events, resume_of=None):
    """Deterministic exit class of one supervised child (HI-1.4). rc is the raw process exit code."""
    rcu = rc & 0xFFFFFFFF
    if max_gap_s is None or max_gap_s > HEARTBEAT_STALE_S or power_events is None or power_events > 0:
        return "telemetry_gap"
    if driver_start is None:
        return "telemetry_missing"
    if driver_start.get("console_hwnd", 1) != 0:
        return "console_exposure"
    if driver_start.get("job_agent_owned", True) is not False:
        return "agent_job"
    if rcu == STATUS_CONTROL_C_EXIT:
        return "console_control"
    if driver_exit is not None:
        if (int(driver_exit.get("code", -1)) & 0xFFFFFFFF) != rcu:
            return "unknown"
        if kind == "canary":
            return "canary_ok" if rcu == 0 and driver_exit.get("marker") is True else "canary_failed"
        if kind == "selftest":
            return "selftest_ok" if driver_exit.get("how") == "returned" else "driver_error"
        if driver_exit.get("how") != "returned":
            return "driver_error"
        return DRIVER_CODES.get(rcu, "driver_error")
    if rcu >= 0xC0000000:
        return "process_crash"
    if rcu == 1:
        # The wrapper records every exit path it controls; no record + TerminateProcess code 1 = killed from outside.
        return "second_interruption" if resume_of else "external_terminated"
    return "unknown"


def hex32(rc):
    return "0x%08X" % (rc & 0xFFFFFFFF)


def max_heartbeat_gap(times, start, end):
    """Largest interval (s) between consecutive telemetry points start, beats..., end."""
    pts = [start] + sorted(times) + [end]
    return max((b - a) for a, b in zip(pts, pts[1:])) if len(pts) > 1 else None


def load_sessions(sup_root):
    out = []
    if not os.path.isdir(sup_root):
        return out
    for name in sorted(os.listdir(sup_root)):
        d = os.path.join(sup_root, name)
        if not os.path.isdir(d):
            continue
        s = {"id": name, "dir": d}
        for rec in ("start", "gate", "exit"):
            p = os.path.join(d, rec + ".json")
            s[rec] = read_json(p) if os.path.exists(p) else None
        out.append(s)
    return out


def jobs_fingerprint(results):
    p = os.path.join(results, "jobs.csv")
    if not os.path.exists(p):
        return {"rows": 0, "sha256": None}
    with open(p, encoding="utf-8-sig") as fh:
        rows = max(0, sum(1 for line in fh if line.strip()) - 1)
    return {"rows": rows, "sha256": file_sha256(p)}


def check_ledger(sup_root, results, stage, resume, live_ids=(), mode="stage"):
    """(ok, reason, lock_class) for a new session. Locks are decided here only for records that prove one."""
    if os.path.exists(os.path.join(sup_root, "LOCKED.json")):
        return False, "track locked: %s" % read_json(os.path.join(sup_root, "LOCKED.json")).get("reason"), None
    sess = [s for s in load_sessions(sup_root) if s["start"] and s["start"].get("mode") == mode]
    for s in sess:
        if s["exit"] is None and s["id"] not in live_ids:
            return False, "session %s has a start record and no exit record (unattributed supervisor exit)" % s["id"], "unattributed"
    mine = [s for s in sess if s["start"].get("stage") == stage and s["exit"] and s["exit"].get("launched")]
    last = mine[-1] if mine else None
    resumed = [s for s in mine if s["start"].get("resume_of")]
    if not resume:
        if last and last["exit"].get("class") in RESTARTABLE:
            return False, "the last %s session (%s) ended external_terminated; only --resume may follow it" % (stage, last["id"]), None
        return True, "no pending interruption for %s" % stage, None
    if not last or last["exit"].get("class") not in RESTARTABLE:
        return False, "--resume needs a supervisor-classified external_terminated %s session; last is %s" % (stage, last["exit"].get("class") if last else None), None
    if len(resumed) >= MAX_RESTARTS_PER_STAGE:
        # Unreachable through the supervisor (a kill after a restart classifies as second_interruption); kept as a hard ceiling.
        return False, "restart ceiling: %s already used its %d restart" % (stage, MAX_RESTARTS_PER_STAGE), "second_interruption"
    ev = last["exit"].get("evidence") or {}
    if not last["exit"].get("evidence_preserved") or not ev:
        return False, "--resume needs preserved evidence of session %s" % last["id"], None
    for rel, h in ev.items():
        p = os.path.join(last["dir"], "evidence", rel)
        if not os.path.exists(p) or file_sha256(p) != h:
            return False, "preserved evidence %s of session %s changed or missing" % (rel, last["id"]), "evidence_tampered"
    if jobs_fingerprint(results) != last["exit"].get("jobs_at_exit"):
        return False, "jobs.csv changed since session %s ended (recorded jobs must stay recorded; no rerun)" % last["id"], "evidence_tampered"
    return True, "resume of %s (restart 1 of %d for %s)" % (last["id"], MAX_RESTARTS_PER_STAGE, stage), None


def production_config(stage):
    """The only configuration verify-launch accepts (recorded verbatim in start.json)."""
    return {"stage": stage, "canary_s": CANARY_S[stage], "ram_floor_gb": RAM_FLOOR_GB, "ram_window_s": RAM_WINDOW_S,
            "ram_sample_s": RAM_SAMPLE_S, "heartbeat_s": HEARTBEAT_S, "heartbeat_stale_s": HEARTBEAT_STALE_S,
            "launch_flags": "0x%08X" % LAUNCH_FLAGS, "enforce_isolation": True, "probe": "real", "wrapper_extra": []}


# ---------------------------------------------------------------- verify-launch (called by run_b3.ps1)
def verify_launch(stage, driver_pid, results, resume, env, probe_self, table):
    """[(item, ok, evidence)] for the driver process. probe_self = this helper's own facts (it shares the driver's console and job)."""
    items = []

    def add(name, ok, ev):
        items.append((name, bool(ok), ev))
        return bool(ok)

    sid, sdir = env.get("B3V3_SUPERVISOR_SESSION", ""), env.get("B3V3_SUPERVISOR_DIR", "")
    sup_root = os.path.join(results, "supervisor")
    want = os.path.normcase(os.path.abspath(os.path.join(sup_root, sid))) if sid else None
    if not add("supervisor_session", sid and want == os.path.normcase(os.path.abspath(sdir)) and os.path.isdir(sdir),
               "session=%r dir=%r expected under %s" % (sid, sdir, sup_root)):
        return items
    start = read_json(os.path.join(sdir, "start.json")) if os.path.exists(os.path.join(sdir, "start.json")) else {}
    add("stage_mode", start.get("mode") == "stage" and start.get("stage") == stage and bool(start.get("resume_of")) == bool(resume)
        and start.get("config") == production_config(stage), "mode=%s stage=%s resume_of=%s production_config=%s"
        % (start.get("mode"), start.get("stage"), start.get("resume_of"), start.get("config") == production_config(stage)))
    spid = start.get("pid")
    ppid = table.get(driver_pid, (None, None))[0]
    add("driver_parent_is_supervisor", spid is not None and ppid == spid and table.get(spid, (0, ""))[1].lower() in SUPERVISOR_IMAGES
        and create_time(spid) == start.get("create_time"), "driver %s parent %s supervisor %s (%s)" % (driver_pid, ppid, spid, table.get(spid, (0, "?"))[1]))
    add("helper_is_driver_child", table.get(os.getpid(), (None,))[0] == driver_pid, "helper %s parent %s" % (os.getpid(), table.get(os.getpid(), (None,))[0]))
    ds = os.path.join(sdir, "driver_start.json")
    dsr = read_json(ds) if os.path.exists(ds) else {}
    add("driver_start_record", dsr.get("pid") == driver_pid and dsr.get("console_hwnd") == 0 and dsr.get("job_agent_owned") is False,
        "wrapper record pid=%s console_hwnd=%s job_agent_owned=%s" % (dsr.get("pid"), dsr.get("console_hwnd"), dsr.get("job_agent_owned")))
    hb = os.path.join(sdir, "heartbeat.json")
    age = None
    if os.path.exists(hb):
        age = round((utcnow() - parse_iso(read_json(hb)["t"])).total_seconds(), 1)
    add("supervisor_fresh", age is not None and age <= HEARTBEAT_STALE_S, "heartbeat age %s s (<= %d)" % (age, HEARTBEAT_STALE_S))
    gp = os.path.join(sdir, "gate.json")
    gate = read_json(gp) if os.path.exists(gp) else {}
    gage = round((utcnow() - parse_iso(gate["t"])).total_seconds(), 1) if gate.get("t") else None
    names = [i["item"] for i in gate.get("items", [])]
    required = ["ram_floor", "ac_power", "sleep_disabled", "no_pending_reboot", "no_update_install", "no_resource_exhaustion",
                "supervisor_fresh", "no_console", "no_agent_ancestry", "no_agent_job", "canary"]
    cy = gate.get("canary") or {}
    add("host_gate_recorded", gate.get("passed") is True and names == required and all(i["ok"] for i in gate.get("items", []))
        and gage is not None and gage <= GATE_MAX_AGE_S and (cy.get("duration_s") or 0) >= CANARY_S[stage],
        "passed=%s items=%d age %s s (<= %d) canary %s s (>= %d)" % (gate.get("passed"), len(names), gage, GATE_MAX_AGE_S, cy.get("duration_s"), CANARY_S[stage]))
    for i in gate.get("items", []):
        items.append(("gate_" + i["item"], i["ok"], i["evidence"]))
    chain = ancestry(driver_pid, table)
    bad = agent_names([a["name"] for a in chain])
    add("driver_no_agent_ancestry", chain and not bad, "chain=%s agents=%s" % ("<".join(a["name"] for a in chain), bad))
    add("driver_no_console", probe_self.get("console_hwnd", 1) == 0, "console_hwnd=%s" % probe_self.get("console_hwnd"))
    add("driver_no_agent_job", probe_self.get("job_agent_owned", True) is False, "in_job=%s members=%s agent_owned=%s foreign_non_agent=%s"
        % (probe_self.get("in_job"), probe_self.get("job_members"), probe_self.get("job_agent_owned"), probe_self.get("job_foreign_non_agent")))
    ok, why, _ = check_ledger(sup_root, results, stage, resume, live_ids=(sid,))
    add("ledger", ok, why)
    return items


def main(argv):
    if len(argv) >= 1 and argv[0] == "child-facts":
        try:
            print(json.dumps(child_facts()))
        except OSError as e:
            print(json.dumps({"error": str(e)}))
        return 0
    if len(argv) >= 1 and argv[0] == "probe":
        p = RealProbe()
        print(json.dumps({"self": p.self_facts(), "host": p.static_host_facts(), "avail_ram_gb": p.avail_ram_gb()}, indent=1, default=str))
        return 0
    if len(argv) >= 1 and argv[0] == "verify-launch":
        import argparse
        ap = argparse.ArgumentParser(prog="b3v3_host.py verify-launch")
        ap.add_argument("--stage", required=True, choices=STAGES)
        ap.add_argument("--driver-pid", required=True, type=int)
        ap.add_argument("--results", required=True)
        ap.add_argument("--resume", action="store_true")
        a = ap.parse_args(argv[1:])
        try:
            table = process_table()
            sdir = os.environ.get("B3V3_SUPERVISOR_DIR", "")
            spid = None
            if sdir and os.path.exists(os.path.join(sdir, "start.json")):
                spid = read_json(os.path.join(sdir, "start.json")).get("pid")
            me = child_facts(spid if spid is not None else a.driver_pid)
            items = verify_launch(a.stage, a.driver_pid, os.path.abspath(a.results), a.resume, dict(os.environ), me, table)
        except (OSError, ValueError, KeyError) as e:
            print("B3V3_LAUNCH_REFUSED host facts unavailable: %s" % e)
            return 3
        for name, ok, ev in items:
            print("HOSTGATE %s %s %s" % (name, "PASS" if ok else "FAIL", " ".join(str(ev).split())))
        bad = [n for n, ok, _ in items if not ok]
        if bad:
            print("B3V3_LAUNCH_REFUSED %s" % ", ".join(bad))
            return 3
        print("B3V3_LAUNCH_OK session=%s" % os.environ.get("B3V3_SUPERVISOR_SESSION"))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
