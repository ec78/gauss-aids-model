"""Independent (Python) verification of the B3 protocol v3.1 freeze (Operational Hotfix HF-1, 2026-10-28).

v3.1 carries the v3 statistical design (itself byte-identical to v2) and the
v3 host-isolation layer (HI-1) unchanged, and corrects only the operational
driver-launch path: b3v3_launch_driver.ps1 v3 splatted @("-Stage", $Stage)
positionally into run_b3.ps1, so Stage bound the literal "-Stage" and the
only v3 driver launch (S0 session 20261028T180000Z-S0-8ecf4048) threw at
parameter validation and locked v3. This verifier proves that and pins all
history:

- FREEZE.sha256 lists exactly the frozen set and every hash matches
  (SHA-256 of UTF-8 text with CR removed, as run_b3.ps1 -Freeze computes).
- SAME_AS_V3: every carried-over file is byte-identical (raw bytes and
  normalized text) to its ../tvp_boundary_inference_b3_v3/ original: protocol,
  HI-1 amendment, decision, budget, seeds and seed rule, GAUSS harness and
  templates, analyzer and its fixtures, design checks, diagnostics, canary,
  V1/V2 evidence manifests.
- DERIVED: run_b3.ps1, test_run_b3_guards.ps1, b3v3_host.py,
  b3v3_supervisor.py, b3v3_launch_driver.ps1, test_b3v3_host.py and
  b3v3_task_template.xml equal their v3 originals after exactly the listed
  substitutions (old, new, exact occurrence count in v3). Nothing else
  differs from v3.
- History: every git-tracked v3 file plus every file of the v3 supervisor
  evidence (results/supervisor/, both S0 sessions and LOCKED.json) equals
  V3_EVIDENCE.sha256 with exactly that file set; the v3 freeze is
  8dec086b... and v3's own verifier prints B3V3_FREEZE_OK at it (which
  re-verifies v2 865a5ff2..., v1 b0ed260a... and B2 0e892a0a...) with zero
  empirical rows; the v3 lock still records the S0 driver_error from the
  positional-splat defect, with no driver run state and no study table.
- Zero measurement: until the first v3.1 supervisor session, results/ holds
  only README.md; no study table exists anywhere in the v3.1 namespace.

    python -I -B verify_b3_freeze.py   # B3V31_FREEZE_OK <hash> ... or B3V31_FREEZE_FAIL <reason>
"""

import hashlib
import json
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
V3DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b3_v3"))
sys.path.insert(0, HERE)
import b3_seeds  # noqa: E402

SAME_AS_V3_FROZEN = ["PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "V1_EVIDENCE.sha256", "V2_EVIDENCE.sha256", "DECISION.md",
                     "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py", "seeds.csv", "b3_seeds.py", "b3_lib.src",
                     "b3_includes.inc", "b3_cell.inc", "b3_head.inc", "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e",
                     "b3_moracle.template.e", "b3_replay.template.e", "analyze_b3.py", "test_analyze_b3.py", "b3v3_canary.ps1"]
SAME_AS_V3 = SAME_AS_V3_FROZEN + [".gitignore", "diag/d1_reproduction.csv", "diag/d2_law.csv", "diag/d3_uncertainty.csv",
                                  "diag/d4_nuisance.csv", "diag/diag_summary.json"]
DERIVED = ["run_b3.ps1", "test_run_b3_guards.ps1", "b3v3_host.py", "b3v3_supervisor.py", "b3v3_launch_driver.ps1", "test_b3v3_host.py",
           "b3v3_task_template.xml"]
NEW = ["OPERATIONAL_HOTFIX_HF1_2026-10-28.md", "V3_EVIDENCE.sha256", "verify_b3_freeze.py", "test_b3v31_wrapper_path.py"]
FROZEN = ["PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "OPERATIONAL_HOTFIX_HF1_2026-10-28.md", "V1_EVIDENCE.sha256",
          "V2_EVIDENCE.sha256", "V3_EVIDENCE.sha256", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
          "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc", "b3_inve.template.e",
          "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e", "run_b3.ps1", "analyze_b3.py",
          "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py", "b3v3_host.py", "b3v3_supervisor.py",
          "b3v3_launch_driver.ps1", "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml", "test_b3v31_wrapper_path.py"]
V3_FREEZE_HASH = "8dec086b9be221fa8f2401a3a691649e4373256eafbc50451bcd627b457784c1"
V2_FREEZE_HASH = "865a5ff246da5892c8f5fe50ff901f938077420a8dea3c8bd546392c2561983f"
V1_FREEZE_HASH = "b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26"
B2_FREEZE_HASH = "0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe"
V3_LOCK_SESSION = "20261028T180000Z-S0-8ecf4048"
V3_GATE_SESSION = "20261028T123001Z-S0-c3851911"
V3_DEFECT_TEXT = "Cannot validate argument on parameter 'Stage'. The argument \"-Stage\" does not belong to the set"
STUDY_TABLES = ["jobs.csv", "fits.csv", "fitstarts.csv", "fitq.csv", "sims.csv", "init.csv", "nullq.csv", "invsim.csv", "inve.csv",
                "replay.csv", "design.csv", "skipped.csv", "oracle.csv", "outer.csv", "warp.csv", "floor.csv", "geq.csv", "geq_units.csv"]
# First-preflight files the driver may create, plus the supervisor's session records.
RESULTS_ALLOWED = {"README.md", "preflight.csv", "run_log.txt", "logs", "gen", "work", "geq", "supervisor"}

# ---------------------------------------------------------------- the only differences from v3 (operational; HF-1 section 3)
# Each entry: (v3 text, v3.1 text, exact number of occurrences in the v3 file); every occurrence is replaced.
V31_FROZEN_PS = '''$FROZEN_FILES = @("PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "OPERATIONAL_HOTFIX_HF1_2026-10-28.md", "V1_EVIDENCE.sha256",
    "V2_EVIDENCE.sha256", "V3_EVIDENCE.sha256", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
    "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc", "b3_inve.template.e",
    "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e", "run_b3.ps1", "analyze_b3.py",
    "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py", "b3v3_host.py", "b3v3_supervisor.py",
    "b3v3_launch_driver.ps1", "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml", "test_b3v31_wrapper_path.py")'''
DRIVER_SUBS = [
    ('''.SYNOPSIS
  TVP-AIDS boundary-inference Phase B3 driver, protocol v3 (''', '''.SYNOPSIS
  Protocol v3.1 (Operational Hotfix HF-1, 2026-10-28,
  OPERATIONAL_HOTFIX_HF1_2026-10-28.md): the v3 driver with only the
  substitutions listed in verify_b3_freeze.py DRIVER_SUBS: token
  "AUTHORIZE B3V31 <stage>", freeze marker B3V31_FREEZE_OK, protected-path
  base 0613c3f (allowed: this directory, the pinned v3 supervisor evidence
  and PROJECT_STATUS.md) and the v3.1 frozen-file list. The statistical
  design, plan, jobs, analyzer and every other line are v3's. The v3 text
  below is kept as history.
  TVP-AIDS boundary-inference Phase B3 driver, protocol v3 (''', 1),
    ('''$DESIGN_COMMIT = "2d77148"                 # v3 base: the committed v2 S1 stop + host diagnostic (v1 and v2 stay byte-identical)''',
     '''$DESIGN_COMMIT = "0613c3f"                 # v3.1 base: the committed v3 S0 authorization (v1, v2 and v3 stay byte-identical)''', 1),
    ('''$FROZEN_FILES = @("PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "V1_EVIDENCE.sha256", "V2_EVIDENCE.sha256", "DECISION.md", "budget.json",
    "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py", "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc",
    "b3_head.inc", "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
    "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py",
    "b3v3_host.py", "b3v3_supervisor.py", "b3v3_launch_driver.ps1", "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml")''',
     V31_FROZEN_PS, 1),
    ('''$ALLOWED_PREFIXES = @("dev/experiments/tvp_boundary_inference_b3_v3/", "PROJECT_STATUS.md")''',
     '''# v3.1: the v3 supervisor evidence is committed with the v3.1 freeze and hash-pinned by V3_EVIDENCE.sha256 (verify_b3_freeze.py).
$ALLOWED_PREFIXES = @("dev/experiments/tvp_boundary_inference_b3_v31/", "dev/experiments/tvp_boundary_inference_b3_v3/results/supervisor/", "PROJECT_STATUS.md")''', 1),
    ('''$authOk = (Test-Path $authFile) -and (@(Get-Content $authFile | Where-Object { $_.Trim() -eq "AUTHORIZE B3V3 $Stage" }).Count -eq 1)
if (-not $authOk) { Exit-Refused "stage $Stage requires the line 'AUTHORIZE B3V3 $Stage' in a committed AUTHORIZATION.txt (explicit owner authorization)" }''',
     '''$authOk = (Test-Path $authFile) -and (@(Get-Content $authFile | Where-Object { $_.Trim() -eq "AUTHORIZE B3V31 $Stage" }).Count -eq 1)
if (-not $authOk) { Exit-Refused "stage $Stage requires the line 'AUTHORIZE B3V31 $Stage' in a committed AUTHORIZATION.txt (explicit owner authorization)" }''', 1),
    ('''    if ($vf.code -ne 0 -or $vf.text -notmatch "B3V3_FREEZE_OK") { Stop-Study $st "preflight: verify_b3_freeze.py failed: $($vf.text)" }
    Add-Pre "verify_b3_freeze.py" (Get-Line $vf.text "B3V3_FREEZE_OK.*")''',
     '''    if ($vf.code -ne 0 -or $vf.text -notmatch "B3V31_FREEZE_OK") { Stop-Study $st "preflight: verify_b3_freeze.py failed: $($vf.text)" }
    Add-Pre "verify_b3_freeze.py" (Get-Line $vf.text "B3V31_FREEZE_OK.*")''', 1),
]
GUARD_SUBS = [
    ('''  Scope-lock and plan fixtures for run_b3.ps1, protocol v3 (no GAUSS job''',
     '''  Scope-lock and plan fixtures for run_b3.ps1, protocol v3.1 (no GAUSS job''', 1),
    ('''AUTHORIZE B3V3 ''', '''AUTHORIZE B3V31 ''', 4),
    ('''    Check "neither the v1 nor the v2 token authorizes v3" (-not ($authLines | Where-Object { $_ -match '^AUTHORIZE B3V?2? ' })) ($authLines -join ' | ')''',
     '''    Check "no v1, v2 or v3 token authorizes v3.1" (-not ($authLines | Where-Object { $_ -match '^AUTHORIZE B3(V2|V3)? ' })) ($authLines -join ' | ')''', 1),
    ('''("b3v3guard_" + [guid]::NewGuid().ToString("N"))''', '''("b3v31guard_" + [guid]::NewGuid().ToString("N"))''', 1),
]
HOST_SUBS = [
    ('''"""B3 protocol v3 host layer (Host-Isolation Amendment HI-1, 2026-10-27).''',
     '''"""B3 protocol v3.1 host layer (Host-Isolation Amendment HI-1, 2026-10-27; v3.1 = v3 with only AUTH_TOKEN changed, HF-1).''', 1),
    ('''AUTH_TOKEN = "AUTHORIZE B3V3"''', '''AUTH_TOKEN = "AUTHORIZE B3V31"           # HF-1: no v1, v2 or v3 token authorizes v3.1''', 1),
]
SUPERVISOR_SUBS = [
    ('''"""B3 protocol v3 console-less supervisor (Host-Isolation Amendment HI-1, 2026-10-27).
''', '''"""B3 protocol v3.1 console-less supervisor (Host-Isolation Amendment HI-1, 2026-10-27; Operational Hotfix HF-1, 2026-10-28).

v3.1 is the v3 supervisor with only the substitutions listed in
verify_b3_freeze.py SUPERVISOR_SUBS: this docstring, the token in it, and
driver_args(), which now builds the driver's wrapper arguments (same values
as v3) so that test_b3v31_wrapper_path.py drives the exact production
argument list through launch_child() and the wrapper's driver branch.
''', 1),
    (''' 1. Authorization (AUTHORIZE B3V3 <stage> in AUTHORIZATION.txt)''', ''' 1. Authorization (AUTHORIZE B3V31 <stage> in AUTHORIZATION.txt)''', 1),
    ('''def launch_child(sdir, here, kind, wrapper_args, hb, probe, cfg, resume_of):''',
     '''def driver_args(stage, resume, cont, cfg):
    """The driver's wrapper arguments (HF-1: one definition, shared by run_stage and test_b3v31_wrapper_path.py)."""
    return ["-Stage", stage] + (["-Resume"] if resume else []) + (["-Continue"] if cont else []) + list(cfg["wrapper_extra"])


def launch_child(sdir, here, kind, wrapper_args, hb, probe, cfg, resume_of):''', 1),
    ('''        args = ["-Stage", stage] + (["-Resume"] if resume else []) + (["-Continue"] if cont else []) + list(cfg["wrapper_extra"])''',
     '''        args = driver_args(stage, resume, cont, cfg)''', 1),
]
WRAPPER_SUBS = [
    ('''  B3 protocol v3 launch wrapper (Host-Isolation Amendment HI-1). The one''',
     '''  B3 protocol v3.1 launch wrapper (Host-Isolation Amendment HI-1, corrected
  by Operational Hotfix HF-1, 2026-10-28: the driver branch binds -Stage and
  -Resume/-Continue by name through a hashtable splat. v3 splatted the array
  @("-Stage", $Stage) into run_b3.ps1, which binds positionally, so Stage
  received the literal "-Stage", failed ValidateSet and the v3 S0 driver
  launch ended driver_error and locked v3). The one''', 1),
    ('''        $a = @("-Stage", $Stage)
        if ($Resume) { $a += "-Resume" }
        if ($Continue) { $a += "-Continue" }''',
     '''        # HF-1: named binding. An array splat into a script binds positionally (v3 defect: Stage = "-Stage").
        $a = @{ Stage = $Stage }
        if ($Resume) { $a["Resume"] = $true }
        if ($Continue) { $a["Continue"] = $true }''', 1),
]
HOSTTEST_SUBS = [
    ('''"""Fixtures for the B3 v3 host layer (Host-Isolation Amendment HI-1).''',
     '''"""Fixtures for the B3 v3.1 host layer (Host-Isolation Amendment HI-1; v3.1 token, Operational Hotfix HF-1).''', 1),
    ('''AUTHORIZE B3V3 ''', '''AUTHORIZE B3V31 ''', 6),
    ('''dst = os.path.join(repo, "dev", "experiments", "tvp_boundary_inference_b3_v3")''',
     '''dst = os.path.join(repo, "dev", "experiments", "tvp_boundary_inference_b3_v31")''', 1),
]
TEMPLATE_SUBS = [
    ('''  INERT TEMPLATE - B3 protocol v3, Host-Isolation Amendment HI-1 (2026-10-27).''',
     '''  INERT TEMPLATE - B3 protocol v3.1, Host-Isolation Amendment HI-1 (2026-10-27)
  with Operational Hotfix HF-1 (2026-10-28).''', 1),
    ('''"AUTHORIZE B3V3 <stage>" line''', '''"AUTHORIZE B3V31 <stage>" line''', 1),
    ('''full path of dev\\experiments\\tvp_boundary_inference_b3_v3''', '''full path of dev\\experiments\\tvp_boundary_inference_b3_v31''', 1),
    ('''<Description>B3 v3 supervised stage session''', '''<Description>B3 v3.1 supervised stage session''', 1),
]
SUBS = {"run_b3.ps1": DRIVER_SUBS, "test_run_b3_guards.ps1": GUARD_SUBS, "b3v3_host.py": HOST_SUBS, "b3v3_supervisor.py": SUPERVISOR_SUBS,
        "b3v3_launch_driver.ps1": WRAPPER_SUBS, "test_b3v3_host.py": HOSTTEST_SUBS, "b3v3_task_template.xml": TEMPLATE_SUBS}


def norm_text(path):
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8-sig").replace("\r", "")


def norm_hash(path):
    return hashlib.sha256(norm_text(path).encode("utf-8")).hexdigest()


def raw_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def apply_subs(text, subs, label):
    for a, b, k in subs:
        if text.count(a) != k:
            raise ValueError("%s: substitution source occurs %d times (expected %d): %r" % (label, text.count(a), k, a[:80]))
        text = text.replace(a, b)
    return text


def derived_text(name):
    return apply_subs(norm_text(os.path.join(V3DIR, name)), SUBS[name], name)


def read_manifest(path):
    listed = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line.rstrip("\r\n"))
            if not m:
                raise ValueError("malformed manifest line %r in %s" % (line, os.path.basename(path)))
            listed[m.group(2)] = m.group(1)
    return listed


def tracked(d):
    out = subprocess.run(["git", "ls-files", "-z", "--", "."], cwd=d, capture_output=True)
    if out.returncode != 0:
        raise ValueError("git ls-files failed in %s" % d)
    return sorted(p for p in out.stdout.decode("utf-8").split("\0") if p)


def v3_evidence_set():
    """Every git-tracked v3 file plus every file under v3 results/supervisor/ (tracked or not)."""
    files = set(tracked(V3DIR))
    sup = os.path.join(V3DIR, "results", "supervisor")
    for a, _, fs in os.walk(sup):
        for f in fs:
            files.add(os.path.relpath(os.path.join(a, f), V3DIR).replace(os.sep, "/"))
    return sorted(files)


def table_rows(root):
    n, found = 0, []
    for sub in ("", "geq"):
        for t in STUDY_TABLES:
            p = os.path.join(root, sub, t)
            if os.path.exists(p):
                with open(p, encoding="utf-8-sig") as fh:
                    k = max(0, sum(1 for line in fh if line.strip()) - 1)
                n += k
                found.append(os.path.join(sub, t))
    return n, found


def read_json(path):
    with open(path, encoding="utf-8-sig") as fh:
        return json.load(fh)


def fail(msg):
    print("B3V31_FREEZE_FAIL %s" % msg)
    return 1


def check_v3_lock():
    """The v3 lock still records exactly the S0 positional-splat driver_error, before any study output. Returns a reason or None."""
    sup = os.path.join(V3DIR, "results", "supervisor")
    if sorted(os.listdir(sup)) != sorted([V3_GATE_SESSION, V3_LOCK_SESSION, "LOCKED.json"]):
        return "v3 supervisor evidence is not exactly the two S0 sessions and LOCKED.json: %s" % sorted(os.listdir(sup))
    lock = read_json(os.path.join(sup, "LOCKED.json"))
    if lock.get("class") != "driver_error" or lock.get("session") != V3_LOCK_SESSION:
        return "v3 LOCKED.json does not record the %s driver_error: %s" % (V3_LOCK_SESSION, lock)
    g = read_json(os.path.join(sup, V3_GATE_SESSION, "exit.json"))
    if g.get("class") != "gate_refused" or g.get("launched") is not False or g.get("jobs_at_exit", {}).get("rows") != 0:
        return "v3 session %s is not a gate_refused, unlaunched, zero-row session" % V3_GATE_SESSION
    e = read_json(os.path.join(sup, V3_LOCK_SESSION, "exit.json"))
    de = read_json(os.path.join(sup, V3_LOCK_SESSION, "driver_exit.json"))
    dl = read_json(os.path.join(sup, V3_LOCK_SESSION, "driver_launch.json"))
    if e.get("class") != "driver_error" or e.get("launched") is not True or e.get("locking") is not True \
            or e.get("jobs_at_exit") != {"rows": 0, "sha256": None}:
        return "v3 session %s exit.json is not the locking zero-row driver_error" % V3_LOCK_SESSION
    if V3_DEFECT_TEXT not in de.get("how", "") or de.get("code") != 1 or dl.get("argv", [])[-2:] != ["-Stage", "S0"]:
        return "v3 session %s driver records do not show the positional-splat Stage defect" % V3_LOCK_SESSION
    rd = os.path.join(V3DIR, "results")
    if sorted(os.listdir(rd)) != ["README.md", "supervisor"] or table_rows(rd)[1]:
        return "v3 results/ holds driver output beyond README.md and supervisor/: %s" % sorted(os.listdir(rd))
    return None


def main():
    mf = os.path.join(HERE, "FREEZE.sha256")
    if not os.path.exists(mf):
        return fail("FREEZE.sha256 missing")
    try:
        listed = read_manifest(mf)
        v3ev = read_manifest(os.path.join(HERE, "V3_EVIDENCE.sha256"))
        v3set = v3_evidence_set()
    except (ValueError, OSError) as e:
        return fail(str(e))
    if sorted(listed) != sorted(FROZEN) or sorted(FROZEN) != sorted(set(SAME_AS_V3_FROZEN) | set(DERIVED) | set(NEW)) \
            or len(set(SAME_AS_V3_FROZEN) | set(DERIVED) | set(NEW)) != len(SAME_AS_V3_FROZEN) + len(DERIVED) + len(NEW):
        return fail("manifest differs from the frozen set: %s" % sorted(set(listed) ^ set(FROZEN)))
    for f in FROZEN:
        h = norm_hash(os.path.join(HERE, f))
        if h != listed[f]:
            return fail("%s hash %s != manifest %s" % (f, h, listed[f]))
    for f in SAME_AS_V3:
        a, b = os.path.join(HERE, f), os.path.join(V3DIR, f)
        if raw_bytes(a) != raw_bytes(b) or norm_hash(a) != norm_hash(b):
            return fail("%s is not byte-identical to its v3 original" % f)
    try:
        for f in DERIVED:
            if norm_text(os.path.join(HERE, f)) != derived_text(f):
                return fail("%s differs from v3 beyond the listed operational substitutions" % f)
    except ValueError as e:
        return fail(str(e))
    wrapper = norm_text(os.path.join(HERE, "b3v3_launch_driver.ps1"))
    if '$a = @("-Stage", $Stage)' in wrapper or "$a = @{ Stage = $Stage }" not in wrapper:
        return fail("b3v3_launch_driver.ps1 does not carry the HF-1 named-binding driver branch")
    if norm_text(os.path.join(HERE, "seeds.csv")) != b3_seeds.text():
        return fail("seeds.csv differs from the frozen seed rule (b3_seeds.py)")
    m = re.search(r"`seeds\.csv` SHA-256 `([0-9a-f]{64})`", norm_text(os.path.join(HERE, "PROTOCOL.md")))
    if not m or m.group(1) != norm_hash(os.path.join(HERE, "seeds.csv")):
        return fail("PROTOCOL.md does not record the current seeds.csv hash")
    # History: v3 (freeze, authorization, S0 supervisor evidence, lock) pinned, untouched, still verifying, still locked.
    if v3set != sorted(v3ev):
        return fail("v3 tracked + supervisor file set differs from V3_EVIDENCE.sha256: %s" % sorted(set(v3set) ^ set(v3ev))[:5])
    for f in v3set:
        if norm_hash(os.path.join(V3DIR, f)) != v3ev[f]:
            return fail("v3 evidence file %s changed" % f)
    for must in ("FREEZE.sha256", "AUTHORIZATION.txt", "verify_b3_freeze.py", "b3v3_launch_driver.ps1", "results/supervisor/LOCKED.json",
                 "results/supervisor/%s/exit.json" % V3_GATE_SESSION, "results/supervisor/%s/gate.json" % V3_GATE_SESSION,
                 "results/supervisor/%s/exit.json" % V3_LOCK_SESSION, "results/supervisor/%s/driver_exit.json" % V3_LOCK_SESSION):
        if must not in v3ev:
            return fail("V3_EVIDENCE.sha256 does not pin %s" % must)
    if norm_hash(os.path.join(V3DIR, "FREEZE.sha256")) != V3_FREEZE_HASH:
        return fail("v3 FREEZE.sha256 is not at the v3 freeze hash %s" % V3_FREEZE_HASH[:12])
    out = subprocess.run([sys.executable, "-I", "-B", "verify_b3_freeze.py"], cwd=V3DIR, capture_output=True, text=True)
    want = ["B3V3_FREEZE_OK %s " % V3_FREEZE_HASH, "v2_freeze=%s" % V2_FREEZE_HASH[:12], "v1_freeze=%s" % V1_FREEZE_HASH[:12],
            "b2_freeze=%s" % B2_FREEZE_HASH[:12], "authorized=S0 measurement=started empirical_rows=0"]
    if out.returncode != 0 or any(w not in out.stdout for w in want):
        return fail("v3 does not verify at %s (with v2 %s, v1 %s, B2 %s, zero rows): %s"
                    % (V3_FREEZE_HASH[:12], V2_FREEZE_HASH[:12], V1_FREEZE_HASH[:12], B2_FREEZE_HASH[:12], out.stdout.strip()))
    try:
        why = check_v3_lock()
    except (OSError, ValueError, KeyError) as e:
        why = "v3 lock records unreadable: %s" % e
    if why:
        return fail(why)
    # Authorization and the zero-measurement namespace.
    with open(os.path.join(HERE, "AUTHORIZATION.txt"), encoding="utf-8-sig") as fh:
        auth = [x.strip() for x in fh if x.strip().startswith("AUTHORIZE")]
    if any(not re.fullmatch(r"AUTHORIZE B3V31 S[0-4]", x) for x in auth):
        return fail("AUTHORIZATION.txt holds a line that is not 'AUTHORIZE B3V31 S<k>': %s" % auth)
    rd = os.path.join(HERE, "results")
    if not os.path.isdir(rd):
        return fail("results/ (the v3.1 namespace) is missing")
    started = os.path.exists(os.path.join(rd, "run_state.json")) or os.path.isdir(os.path.join(rd, "supervisor"))
    rows, tables = table_rows(rd)
    if not started:
        if sorted(os.listdir(rd)) != ["README.md"]:
            return fail("results/ is not the fresh v3.1 namespace before any v3.1 session: %s" % sorted(os.listdir(rd))[:5])
        if tables:
            return fail("study tables exist before any v3.1 session: %s" % tables)
    elif sorted(set(os.listdir(rd)) - RESULTS_ALLOWED - set(STUDY_TABLES) - {"run_state.json", "STOP.txt", "summary_S0.json", "summary_S1.json",
                                                                             "summary_S2.json", "summary_S3.json", "summary_S4.json"}):
        return fail("unexpected content in results/: %s" % sorted(set(os.listdir(rd)) - RESULTS_ALLOWED)[:5])
    print("B3V31_FREEZE_OK %s files=%d same_as_v3=%d derived=%d new=%d seeds=%d v3_evidence=%d v3_freeze=%s v2_freeze=%s v1_freeze=%s "
          "b2_freeze=%s v3_lock=driver_error authorization=%s measurement=%s empirical_rows=%d"
          % (norm_hash(mf), len(FROZEN), len(SAME_AS_V3), len(DERIVED), len(NEW), len(b3_seeds.seed_rows()), len(v3ev), V3_FREEZE_HASH[:12],
             V2_FREEZE_HASH[:12], V1_FREEZE_HASH[:12], B2_FREEZE_HASH[:12], ";".join(x.split()[-1] for x in auth) or "none",
             "started" if started else "zero", rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
