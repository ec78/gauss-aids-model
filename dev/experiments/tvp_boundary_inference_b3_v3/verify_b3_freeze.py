"""Independent (Python) verification of the B3 protocol v3 freeze (Host-Isolation Amendment HI-1).

v3 carries the v2 statistical design unchanged and replaces only the
host-launch, exit-telemetry, host-gate and interruption-accounting layer.
This verifier proves that, and pins all history:

- FREEZE.sha256 lists exactly the frozen set and every hash matches
  (SHA-256 of UTF-8 text with CR removed, as run_b3.ps1 -Freeze computes).
- SAME_AS_V2: every carried-over file is byte-identical (raw bytes and
  normalized text) to its ../tvp_boundary_inference_b3_v2/ original: protocol,
  decision, budget, seeds and seed rule, GAUSS harness and templates, analyzer
  and its fixtures, design checks, diagnostics, V1 evidence manifest.
- DERIVED: run_b3.ps1 and test_run_b3_guards.ps1 equal their v2 originals
  after exactly the operational substitutions listed in DRIVER_SUBS /
  GUARD_SUBS (each source snippet must occur exactly once in v2). Nothing
  else in either file differs from v2.
- History: every git-tracked v2 file (protocol, freeze, results, STOP, S0/S1
  evidence, host diagnostic) equals V2_EVIDENCE.sha256 with exactly that file
  set; the v2 freeze is 865a5ff2... and v2's own verifier prints
  B3V2_FREEZE_OK at it (which re-verifies v1 b0ed260a... and B2 0e892a0a...);
  v2 and v1 are still recorded as stopped.
- Zero measurement: until the first v3 supervisor session, results/ holds
  only README.md; no study table exists anywhere in the v3 namespace.

    python -I -B verify_b3_freeze.py   # B3V3_FREEZE_OK <hash> ... or B3V3_FREEZE_FAIL <reason>
"""

import hashlib
import json
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
V2DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b3_v2"))
V1DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b3"))
sys.path.insert(0, HERE)
import b3_seeds  # noqa: E402

SAME_AS_V2_FROZEN = ["PROTOCOL.md", "V1_EVIDENCE.sha256", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
                     "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc",
                     "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
                     "analyze_b3.py", "test_analyze_b3.py"]
SAME_AS_V2 = SAME_AS_V2_FROZEN + [".gitignore", "diag/d1_reproduction.csv", "diag/d2_law.csv", "diag/d3_uncertainty.csv",
                                  "diag/d4_nuisance.csv", "diag/diag_summary.json"]
DERIVED = ["run_b3.ps1", "test_run_b3_guards.ps1"]
NEW = ["HOST_ISOLATION_AMENDMENT_2026-10-27.md", "V2_EVIDENCE.sha256", "b3v3_host.py", "b3v3_supervisor.py", "b3v3_launch_driver.ps1",
       "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml", "verify_b3_freeze.py"]
FROZEN = ["PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "V1_EVIDENCE.sha256", "V2_EVIDENCE.sha256", "DECISION.md", "budget.json",
          "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py", "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc",
          "b3_head.inc", "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
          "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py",
          "b3v3_host.py", "b3v3_supervisor.py", "b3v3_launch_driver.ps1", "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml"]
V2_FREEZE_HASH = "865a5ff246da5892c8f5fe50ff901f938077420a8dea3c8bd546392c2561983f"
V1_FREEZE_HASH = "b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26"
B2_FREEZE_HASH = "0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe"
STUDY_TABLES = ["jobs.csv", "fits.csv", "fitstarts.csv", "fitq.csv", "sims.csv", "init.csv", "nullq.csv", "invsim.csv", "inve.csv",
                "replay.csv", "design.csv", "skipped.csv", "oracle.csv", "outer.csv", "warp.csv", "floor.csv", "geq.csv", "geq_units.csv"]
# First-preflight files the v2 driver may create, plus the v3 supervisor's session records.
RESULTS_ALLOWED = {"README.md", "preflight.csv", "run_log.txt", "logs", "gen", "work", "geq", "supervisor"}

# ---------------------------------------------------------------- the only differences from v2 (operational; HI-1 section 4)
V3_FROZEN_PS = '''$FROZEN_FILES = @("PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "V1_EVIDENCE.sha256", "V2_EVIDENCE.sha256", "DECISION.md", "budget.json",
    "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py", "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc",
    "b3_head.inc", "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
    "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py",
    "b3v3_host.py", "b3v3_supervisor.py", "b3v3_launch_driver.ps1", "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml")'''
DRIVER_SUBS = [
    ('''.SYNOPSIS
  TVP-AIDS boundary-inference Phase B3 driver, protocol v2 (B3-W/O: warp
  plus oracle CRN negative control, cell E only, M = 1). See PROTOCOL.md,
  section "Amendment A1 (2026-10-27)".
''', '''.SYNOPSIS
  TVP-AIDS boundary-inference Phase B3 driver, protocol v3 (B3-W/O: warp
  plus oracle CRN negative control, cell E only, M = 1). Statistical design:
  PROTOCOL.md (byte-identical to v2, Amendment A1). Operational layer:
  HOST_ISOLATION_AMENDMENT_2026-10-27.md (Host-Isolation Amendment HI-1).
  v3 is the v2 driver with only the operational substitutions listed in
  verify_b3_freeze.py DRIVER_SUBS: token "AUTHORIZE B3V3 <stage>", markers
  B3V3_*, protected-path base 2d77148 (allowed: this directory and
  PROJECT_STATUS.md), the v3 frozen-file list, the host-layer launch check
  (b3v3_host.py verify-launch: only the direct child of a live, stage-mode,
  gate-passed supervisor session runs; refused before anything is created),
  the host-gate items recorded in preflight.csv, the host-layer tests in the
  preflight, and at most one -Resume per stage, which the supervisor
  licenses only after a classified external_terminated exit. The v2 text
  below is kept as history.
'''),
    ('''$DESIGN_COMMIT = "8b5774a"                 # v2 base: the committed v1 S1 stop evidence (v1 stays byte-identical)''',
     '''$DESIGN_COMMIT = "2d77148"                 # v3 base: the committed v2 S1 stop + host diagnostic (v1 and v2 stay byte-identical)'''),
    ('''$FROZEN_FILES = @("PROTOCOL.md", "V1_EVIDENCE.sha256", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
    "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc",
    "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
    "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py")''', V3_FROZEN_PS),
    ('''$ALLOWED_PREFIXES = @("dev/experiments/tvp_boundary_inference_b3_v2/", "PROJECT_STATUS.md")''',
     '''$ALLOWED_PREFIXES = @("dev/experiments/tvp_boundary_inference_b3_v3/", "PROJECT_STATUS.md")'''),
    ('''Write-Host "B3V2_PLAN_ONLY stage''', '''Write-Host "B3V3_PLAN_ONLY stage'''),
    ('''function Exit-Refused([string]$msg) { Write-Host "B3V2_REFUSED $msg"; exit 4 }''',
     '''function Exit-Refused([string]$msg) { Write-Host "B3V3_REFUSED $msg"; exit 4 }'''),
    ('''$authOk = (Test-Path $authFile) -and (@(Get-Content $authFile | Where-Object { $_.Trim() -eq "AUTHORIZE B3V2 $Stage" }).Count -eq 1)
if (-not $authOk) { Exit-Refused "stage $Stage requires the line 'AUTHORIZE B3V2 $Stage' in a committed AUTHORIZATION.txt (explicit owner authorization)" }''',
     '''$authOk = (Test-Path $authFile) -and (@(Get-Content $authFile | Where-Object { $_.Trim() -eq "AUTHORIZE B3V3 $Stage" }).Count -eq 1)
if (-not $authOk) { Exit-Refused "stage $Stage requires the line 'AUTHORIZE B3V3 $Stage' in a committed AUTHORIZATION.txt (explicit owner authorization)" }'''),
    ('''Exit-Refused "the B3 v2 track stopped''', '''Exit-Refused "the B3 v3 track stopped'''),
    ('''Write-Host "B3 v2 stage ${Stage}:''', '''Write-Host "B3 v3 stage ${Stage}:'''),
    ('''foreach ($d in @($resultsDir, $logDir, $genDir, $workDir, $geqDir, $geqWork))''',
     '''# ---------------------------------------------------------------- host layer (HI-1): only a supervised, console-less, gate-passed launch runs
$hostArgs = @("verify-launch", "--stage", $Stage, "--driver-pid", "$PID", "--results", $resultsDir)
if ($Resume) { $hostArgs += "--resume" }
$oldEap = $ErrorActionPreference; $ErrorActionPreference = "Continue"
try { $script:hostGate = @(& $PythonExe -I -B (Join-Path $here "b3v3_host.py") @hostArgs 2>&1 | ForEach-Object { "$_" }) } finally { $ErrorActionPreference = $oldEap }
if ($LASTEXITCODE -ne 0 -or -not ($script:hostGate -match '^B3V3_LAUNCH_OK')) {
    Exit-Refused "host layer: $(@($script:hostGate | Where-Object { $_ -match '^(B3V3_LAUNCH_REFUSED|HOSTGATE \\S+ FAIL)' }) -join '; ')"
}

foreach ($d in @($resultsDir, $logDir, $genDir, $workDir, $geqDir, $geqWork))'''),
    ('''    Write-RunLog "preflight start"
''', '''    Write-RunLog "preflight start"
    foreach ($hg in @($script:hostGate | Where-Object { $_ -match '^HOSTGATE \\S+ PASS' })) { $hp = $hg -split ' ', 4; Add-Pre "host_$($hp[1])" $(if ($hp.Count -gt 3) { $hp[3] } else { "" }) }
'''),
    ('''    if ($vf.code -ne 0 -or $vf.text -notmatch "B3V2_FREEZE_OK") { Stop-Study $st "preflight: verify_b3_freeze.py failed: $($vf.text)" }
    Add-Pre "verify_b3_freeze.py" (Get-Line $vf.text "B3V2_FREEZE_OK.*")''',
     '''    if ($vf.code -ne 0 -or $vf.text -notmatch "B3V3_FREEZE_OK") { Stop-Study $st "preflight: verify_b3_freeze.py failed: $($vf.text)" }
    Add-Pre "verify_b3_freeze.py" (Get-Line $vf.text "B3V3_FREEZE_OK.*")'''),
    ('''    foreach ($t in @("test_analyze_b3.py", "test_b3.py")) {''', '''    foreach ($t in @("test_analyze_b3.py", "test_b3.py", "test_b3v3_host.py")) {'''),
    ('''    Write-RunLog "preflight PASS (HEAD $head, frozen hashes''', '''    Write-RunLog "preflight PASS (HEAD $head, host layer: supervised console-less launch + recorded host gate, frozen hashes'''),
    ('''    if ([int]$sessRec.restarts -ge 1) { Stop-Study $st "second host kill in one $Stage session after its documented restart" }''',
     '''    # HI-1: at most one restart per stage (not only per session), licensed by the supervisor after a classified external_terminated exit.
    if ((@($st.sessions | Where-Object { $_.stage -eq $Stage } | ForEach-Object { [int]$_.restarts }) | Measure-Object -Sum).Sum -ge 1) { Stop-Study $st "second interruption in stage $Stage after its single restart" }'''),
    ('''    Write-RunLog "RESUME after documented host kill (session restart $($sessRec.restarts)); accumulated clocks unchanged"''',
     '''    Write-RunLog "RESUME after a supervisor-classified external_terminated exit (supervisor session $env:B3V3_SUPERVISOR_SESSION; stage restart 1 of 1); accumulated clocks unchanged"'''),
]
GUARD_SUBS = [
    ('''  Scope-lock and plan fixtures for run_b3.ps1, protocol v2 (no GAUSS job''',
     '''  Scope-lock and plan fixtures for run_b3.ps1, protocol v3 (no GAUSS job'''),
    ('''  v1 checks (token "AUTHORIZE B3V2 <stage>"): every stage not authorized in''',
     '''  v1 checks (token "AUTHORIZE B3V3 <stage>"): every stage not authorized in'''),
    ('''("b3v2guard_" + [guid]::NewGuid().ToString("N"))''', '''("b3v3guard_" + [guid]::NewGuid().ToString("N"))'''),
    ('''        if ($authLines -contains "AUTHORIZE B3V2 $stg") {''', '''        if ($authLines -contains "AUTHORIZE B3V3 $stg") {'''),
    ('''$r.text -match "B3 v2 stage S0: 16 GAUSS jobs''', '''$r.text -match "B3 v3 stage S0: 16 GAUSS jobs'''),
    ('''$r.text -match "B3V2_REFUSED .*requires a (passed|completed)")''', '''$r.text -match "B3V3_REFUSED .*requires a (passed|completed)")'''),
    ('''$r.text -match "B3V2_REFUSED stage $stg requires the line 'AUTHORIZE B3V2 $stg'")''',
     '''$r.text -match "B3V3_REFUSED stage $stg requires the line 'AUTHORIZE B3V3 $stg'")'''),
    ('''    Check "the v1 token does not authorize v2" (-not ($authLines | Where-Object { $_ -match '^AUTHORIZE B3 ' })) ($authLines -join ' | ')''',
     '''    Check "neither the v1 nor the v2 token authorizes v3" (-not ($authLines | Where-Object { $_ -match '^AUTHORIZE B3V?2? ' })) ($authLines -join ' | ')'''),
    ('''"B3V2_PLAN_ONLY stage ${stg}:''', '''"B3V3_PLAN_ONLY stage ${stg}:'''),
    ('''    if ($authLines -contains "AUTHORIZE B3V2 S0") {''', '''    if ($authLines -contains "AUTHORIZE B3V3 S0") {'''),
    ('''$r.text -match "B3 v2 track stopped")''', '''$r.text -match "B3 v3 track stopped")'''),
    ('''        Check "-Resume accepted for an interrupted session (dry run)" ($r.code -eq 0 -and $r.text -match "B3 v2 stage S0:") $r.text''',
     '''        Check "-Resume accepted for an interrupted session (dry run)" ($r.code -eq 0 -and $r.text -match "B3 v3 stage S0:") $r.text'''),
    ('''        Check "-Continue accepted after a session cap (dry run)" ($r.code -eq 0 -and $r.text -match "B3 v2 stage S0:") $r.text''',
     '''        Check "-Continue accepted after a session cap (dry run)" ($r.code -eq 0 -and $r.text -match "B3 v3 stage S0:") $r.text'''),
]


def norm_text(path):
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8-sig").replace("\r", "")


def norm_hash(path):
    return hashlib.sha256(norm_text(path).encode("utf-8")).hexdigest()


def raw_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def apply_subs(text, subs, label):
    for a, b in subs:
        if text.count(a) != 1:
            raise ValueError("%s: substitution source occurs %d times: %r" % (label, text.count(a), a[:80]))
        text = text.replace(a, b)
    return text


def derived_text(name):
    subs = DRIVER_SUBS if name == "run_b3.ps1" else GUARD_SUBS
    return apply_subs(norm_text(os.path.join(V2DIR, name)), subs, name)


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


def fail(msg):
    print("B3V3_FREEZE_FAIL %s" % msg)
    return 1


def main():
    mf = os.path.join(HERE, "FREEZE.sha256")
    if not os.path.exists(mf):
        return fail("FREEZE.sha256 missing")
    try:
        listed = read_manifest(mf)
        v2ev = read_manifest(os.path.join(HERE, "V2_EVIDENCE.sha256"))
        v1ev = read_manifest(os.path.join(HERE, "V1_EVIDENCE.sha256"))
        v2t, v1t = tracked(V2DIR), tracked(V1DIR)
    except (ValueError, OSError) as e:
        return fail(str(e))
    if sorted(listed) != sorted(FROZEN) or sorted(FROZEN) != sorted(set(SAME_AS_V2_FROZEN) | set(DERIVED) | set(NEW)):
        return fail("manifest differs from the frozen set: %s" % sorted(set(listed) ^ set(FROZEN)))
    for f in FROZEN:
        h = norm_hash(os.path.join(HERE, f))
        if h != listed[f]:
            return fail("%s hash %s != manifest %s" % (f, h, listed[f]))
    for f in SAME_AS_V2:
        a, b = os.path.join(HERE, f), os.path.join(V2DIR, f)
        if raw_bytes(a) != raw_bytes(b) or norm_hash(a) != norm_hash(b):
            return fail("%s is not byte-identical to its v2 original" % f)
    try:
        for f in DERIVED:
            if norm_text(os.path.join(HERE, f)) != derived_text(f):
                return fail("%s differs from v2 beyond the listed operational substitutions" % f)
    except ValueError as e:
        return fail(str(e))
    if norm_text(os.path.join(HERE, "seeds.csv")) != b3_seeds.text():
        return fail("seeds.csv differs from the frozen seed rule (b3_seeds.py)")
    m = re.search(r"`seeds\.csv` SHA-256 `([0-9a-f]{64})`", norm_text(os.path.join(HERE, "PROTOCOL.md")))
    if not m or m.group(1) != norm_hash(os.path.join(HERE, "seeds.csv")):
        return fail("PROTOCOL.md does not record the current seeds.csv hash")
    # History: v2 (incl. S1 STOP and host diagnostic) and v1 pinned, untouched, still verifying and stopped.
    if v2t != sorted(v2ev):
        return fail("v2 tracked file set differs from V2_EVIDENCE.sha256: %s" % sorted(set(v2t) ^ set(v2ev))[:5])
    for f in v2t:
        if norm_hash(os.path.join(V2DIR, f)) != v2ev[f]:
            return fail("v2 evidence file %s changed" % f)
    for must in ("FREEZE.sha256", "HOST_DIAGNOSTIC.md", "RESULTS_S1.md", "results/STOP.txt", "results/run_state.json", "results/jobs.csv"):
        if must not in v2ev:
            return fail("V2_EVIDENCE.sha256 does not pin %s" % must)
    if norm_hash(os.path.join(V2DIR, "FREEZE.sha256")) != V2_FREEZE_HASH:
        return fail("v2 FREEZE.sha256 is not at the v2 freeze hash %s" % V2_FREEZE_HASH[:12])
    out = subprocess.run([sys.executable, "-I", "-B", "verify_b3_freeze.py"], cwd=V2DIR, capture_output=True, text=True)
    if "B3V2_FREEZE_OK %s" % V2_FREEZE_HASH not in out.stdout or "v1_freeze=%s" % V1_FREEZE_HASH[:12] not in out.stdout \
            or "b2_freeze=%s" % B2_FREEZE_HASH[:12] not in out.stdout:
        return fail("v2 does not verify at %s (with v1 %s, B2 %s): %s" % (V2_FREEZE_HASH[:12], V1_FREEZE_HASH[:12], B2_FREEZE_HASH[:12], out.stdout.strip()))
    if v1t != sorted(v1ev) or any(norm_hash(os.path.join(V1DIR, f)) != v1ev[f] for f in v1t):
        return fail("v1 tracked files differ from V1_EVIDENCE.sha256")
    for d, label in ((V2DIR, "v2"), (V1DIR, "v1")):
        try:
            with open(os.path.join(d, "results", "run_state.json"), encoding="utf-8-sig") as fh:
                state = json.load(fh)
        except (OSError, ValueError) as e:
            return fail("%s run_state.json unreadable: %s" % (label, e))
        if state.get("stopped") is not True or not os.path.exists(os.path.join(d, "results", "STOP.txt")):
            return fail("%s is no longer recorded as stopped" % label)
    # Authorization and the zero-measurement namespace.
    with open(os.path.join(HERE, "AUTHORIZATION.txt"), encoding="utf-8-sig") as fh:
        auth = [x.strip() for x in fh if x.strip().startswith("AUTHORIZE")]
    if any(not re.fullmatch(r"AUTHORIZE B3V3 S[0-4]", x) for x in auth):
        return fail("AUTHORIZATION.txt holds a line that is not 'AUTHORIZE B3V3 S<k>': %s" % auth)
    rd = os.path.join(HERE, "results")
    if not os.path.isdir(rd):
        return fail("results/ (the v3 namespace) is missing")
    started = os.path.exists(os.path.join(rd, "run_state.json")) or os.path.isdir(os.path.join(rd, "supervisor"))
    rows, tables = table_rows(rd)
    if not started:
        if sorted(os.listdir(rd)) != ["README.md"]:
            return fail("results/ is not the fresh v3 namespace before any v3 session: %s" % sorted(os.listdir(rd))[:5])
        if tables:
            return fail("study tables exist before any v3 session: %s" % tables)
    elif sorted(set(os.listdir(rd)) - RESULTS_ALLOWED - set(STUDY_TABLES) - {"run_state.json", "STOP.txt", "summary_S0.json", "summary_S1.json",
                                                                             "summary_S2.json", "summary_S3.json", "summary_S4.json"}):
        return fail("unexpected content in results/: %s" % sorted(set(os.listdir(rd)) - RESULTS_ALLOWED)[:5])
    print("B3V3_FREEZE_OK %s files=%d same_as_v2=%d derived=%d new=%d seeds=%d v2_evidence=%d v1_evidence=%d v2_freeze=%s v1_freeze=%s "
          "b2_freeze=%s authorized=%s measurement=%s empirical_rows=%d"
          % (norm_hash(mf), len(FROZEN), len(SAME_AS_V2), len(DERIVED), len(NEW), len(b3_seeds.seed_rows()), len(v2ev), len(v1ev),
             V2_FREEZE_HASH[:12], V1_FREEZE_HASH[:12], B2_FREEZE_HASH[:12], ";".join(x.split()[-1] for x in auth) or "none",
             "started" if started else "zero", rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
