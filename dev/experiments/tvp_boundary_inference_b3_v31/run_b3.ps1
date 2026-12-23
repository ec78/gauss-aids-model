<#
.SYNOPSIS
  Protocol v3.1 (Operational Hotfix HF-1, 2026-10-28,
  OPERATIONAL_HOTFIX_HF1_2026-10-28.md): the v3 driver with only the
  substitutions listed in verify_b3_freeze.py DRIVER_SUBS: token
  "AUTHORIZE B3V31 <stage>", freeze marker B3V31_FREEZE_OK, protected-path
  base 0613c3f (allowed: this directory, the pinned v3 supervisor evidence
  and PROJECT_STATUS.md) and the v3.1 frozen-file list. The statistical
  design, plan, jobs, analyzer and every other line are v3's. The v3 text
  below is kept as history.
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
.DESCRIPTION
  v2 amends the frozen v1 driver (../tvp_boundary_inference_b3/run_b3.ps1,
  freeze b0ed260a..., stopped in S1) and nothing else: study-mode moracle
  jobs get a real empty dependency array (v1 bound $null and skipped every
  one); a $null or blank dependency list is a plan defect that throws before
  anything runs; a planned job whose inputs are missing is recorded in
  skipped.csv by the analyzer (--mode skip), counted against its family's
  failure budget and never planned again; a finished stage must account for
  every planned job (--stage-complete); -PlanOnly prints the plan with
  dependencies, seeds and missing-input counts and runs nothing. The
  authorization token is "AUTHORIZE B3V2 <stage>" and the results namespace
  is this directory's results\ (fresh; nothing from v1 is read).

  Derived from the frozen B2 driver (run_b2.ps1). One stage per invocation:
  -Stage S0 | S1 | S2 | S3 | S4. Strictly sequential, one GAUSS process at
  a time, one replicate per GAUSS job. Every session runs the preflight:
  frozen hashes (FREEZE.sha256) and verify_b3_freeze.py (manifest, seed
  table, copy fidelity of the B3 GAUSS files against the frozen B2 files,
  the B2 freeze itself), reused Q0/Phase C files unchanged against their own
  freezes, seeds.csv equal to a fresh `b3_seeds.py --write`, every path
  changed since the B3 design commit inside the B3 directory or
  PROJECT_STATUS.md, clean tree outside results\, strict sslib pin, the
  analyzer fixtures, the B3 design checks (test_b3.py), the driver guard
  fixtures, Stage 6 30/30 and P5 12/12.

  Scope locks: every stage (S0 included) refuses to start unless
  AUTHORIZATION.txt in this directory holds the line "AUTHORIZE B3
  <stage>" and the tree is clean (so the authorization is committed);
  S1 needs a passed S0 and S2..S4 need the previous stage completed; a
  stopped track refuses every stage; no job id already in jobs.csv is ever
  rerun; a job that could pass the 14,625-fit ceiling is refused; the
  accumulated wall clock (795 min, summed over sessions) bounds every job's
  outer timeout; a session that reaches 240 min ends at the next job
  boundary (exit 5) and the stage continues in a new session with
  -Continue; -Resume restarts a session once after a documented host kill
  (a second kill in the same session is a stop).

  -DryRun prints the plan (scope locks still apply). -Freeze writes
  FREEZE.sha256 and prints the freeze hash.
#>
param(
    [ValidateSet("S0", "S1", "S2", "S3", "S4")][string]$Stage = "S0",
    [switch]$DryRun,
    [switch]$Freeze,
    [switch]$Resume,
    [switch]$Continue,
    [switch]$PlanOnly,
    [string]$ResultsDir = "",
    [string]$GaussExe = "C:\gauss26\tgauss.exe",
    [string]$PythonExe = "python"
)

$ErrorActionPreference = "Stop"
$inv = [System.Globalization.CultureInfo]::InvariantCulture
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$repoRoot = (Resolve-Path (Join-Path $here "..\..\..")).Path
$cfgDir = Join-Path $repoRoot "tests\gauss26_cfg_override"
$resultsDir = if ($ResultsDir) { $ResultsDir } else { Join-Path $here "results" }
$logDir = Join-Path $resultsDir "logs"
$genDir = Join-Path $resultsDir "gen"
$workDir = Join-Path $resultsDir "work"
$geqDir = Join-Path $resultsDir "geq"
$geqWork = Join-Path $workDir "geq"
$stateFile = Join-Path $resultsDir "run_state.json"
$runLog = Join-Path $resultsDir "run_log.txt"
$Q0_DIR = Join-Path $here "..\tvp_q_identification"
$PHASEC_DIR = Join-Path $here "..\tvp_conv_study"
$B2_DIR = Join-Path $here "..\tvp_boundary_inference_b2"
$skippedCsv = Join-Path $resultsDir "skipped.csv"

# ---------------------------------------------------------------- frozen design (DECISION.md 6.1-6.6, O1-O10)
$SLOTS = @(1, 2, 3, 4)
$E_DESIGN = @{ 1 = 1001; 2 = 1002; 3 = 1003; 4 = 1004 }
$STAGE_R = @{ "S1" = @(1, 50); "S2" = @(51, 100); "S3" = @(101, 150); "S4" = @(151, 200) }
$PREV = @{ "S2" = "S1"; "S3" = "S2"; "S4" = "S3" }
$FLOOR_R = 10
$GEQ_R = 5
$NINV = 10
$CAP_ITERS = 500; $CAP_TIME = 2           # CMLMT per start (B2, unchanged)
$FIT_CEIL = 14625
$WALL_MIN = 795.0
$SESSION_CAP_MIN = 240.0
$TO_E = 900; $TO_REPLAY = 600              # outer job timeouts (s)
$MIN_FREE_GB = 1.0
$MEM_WAIT_SEC = 600
$PEAK_WS_CAP_MB = 6144
$DESIGN_COMMIT = "0613c3f"                 # v3.1 base: the committed v3 S0 authorization (v1, v2 and v3 stay byte-identical)
$FROZEN_FILES = @("PROTOCOL.md", "HOST_ISOLATION_AMENDMENT_2026-10-27.md", "OPERATIONAL_HOTFIX_HF1_2026-10-28.md", "V1_EVIDENCE.sha256",
    "V2_EVIDENCE.sha256", "V3_EVIDENCE.sha256", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
    "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc", "b3_inve.template.e",
    "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e", "run_b3.ps1", "analyze_b3.py",
    "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py", "b3v3_host.py", "b3v3_supervisor.py",
    "b3v3_launch_driver.ps1", "b3v3_canary.ps1", "test_b3v3_host.py", "b3v3_task_template.xml", "test_b3v31_wrapper_path.py")
$REUSED = @(@($Q0_DIR, @("q0_data.inc", "q0_design.inc")), @($PHASEC_DIR, @("conv_lib.src")))
# v3.1: the v3 supervisor evidence is committed with the v3.1 freeze and hash-pinned by V3_EVIDENCE.sha256 (verify_b3_freeze.py).
$ALLOWED_PREFIXES = @("dev/experiments/tvp_boundary_inference_b3_v31/", "dev/experiments/tvp_boundary_inference_b3_v3/results/supervisor/", "PROJECT_STATUS.md")

function Get-NormHash([string]$path) {
    $txt = [System.IO.File]::ReadAllText($path) -replace "`r", ""
    $sha = [System.Security.Cryptography.SHA256]::Create()
    return (($sha.ComputeHash([System.Text.Encoding]::UTF8.GetBytes($txt)) | ForEach-Object { $_.ToString("x2") }) -join "")
}

if ($Freeze) {
    $lines = foreach ($f in $FROZEN_FILES) { "$(Get-NormHash (Join-Path $here $f))  $f" }
    $mf = Join-Path $here "FREEZE.sha256"
    [System.IO.File]::WriteAllText($mf, (($lines -join "`n") + "`n"))
    Write-Host "FREEZE HASH $(Get-NormHash $mf)"
    exit 0
}
if ($Resume -and $Continue) { throw "-Resume and -Continue are exclusive" }

# ---------------------------------------------------------------- job plan (pure; the scope locks follow it)
function Read-Seeds([string]$path, [string]$cellName) {
    $ix = @{}
    foreach ($s in Import-Csv $path) { if ($s.cell -eq $cellName) { $ix["$($s.slot)-$($s.hyp)-$($s.r)"] = $s } }
    return $ix
}
$seedIdx = Read-Seeds (Join-Path $here "seeds.csv") "E"
$b2SeedIdx = Read-Seeds (Join-Path $B2_DIR "seeds.csv") "E"
function Get-Seed($ix, [int]$slot, [int]$r) {
    $k = "$slot-2-$r"
    if (-not $ix.ContainsKey($k)) { throw "no frozen seed row for $k" }
    return $ix[$k]
}
function New-Job([string]$id, [string]$jtype, [string]$stg, [int]$slot, [int]$hyp, [int]$r, [int]$fits, [string]$tmpl, [hashtable]$subs, [int]$timeout, [string[]]$needs, [bool]$geq) {
    # v2 (A1): a job with no inputs passes a real empty array; $null or a blank name is a plan defect.
    if ($null -eq $needs) { throw "plan defect: $id has a null dependency list (pass an explicit empty array)" }
    if (@($needs | Where-Object { [string]::IsNullOrWhiteSpace($_) }).Count -gt 0) { throw "plan defect: $id has a blank dependency name" }
    return [pscustomobject]@{ id = $id; jtype = $jtype; stage = $stg; cell = 1; slot = $slot; hyp = $hyp; r = $r; fits = $fits; tmpl = $tmpl; subs = $subs; timeout = $timeout; needs = $needs; geq = $geq }
}
function Get-UnitJobs([string]$stg, [int]$slot, [int]$r, [bool]$geq) {
    $common = @{ "__CELLINC__" = "b3_cell.inc"; "__DATASEED__" = $E_DESIGN[$slot]; "__CELL__" = 1; "__SLOT__" = $slot; "__R__" = $r;
        "__CAPITERS__" = $CAP_ITERS; "__CAPTIME__" = $CAP_TIME }
    $s = if ($geq) { Get-Seed $b2SeedIdx $slot $r } else { Get-Seed $seedIdx $slot $r }
    $fr = if ($geq) { 1 } else { [int]($r -le $FLOOR_R) }
    $p = if ($geq) { "geq-" } else { "" }
    $out = @()
    $out += New-Job "${p}mout-s$slot-r$r" "${p}mout" $stg $slot 2 $r (6 + 3 * $fr) "b3_mout.template.e" ($common + @{ "__SSEED__" = $s.outer_state; "__OSEED__" = $s.outer_obs; "__FLOORREOPT__" = $fr }) $TO_E @() $geq
    $out += New-Job "${p}mwarp-s$slot-r$r" "${p}mwarp" $stg $slot 2 $r 6 "b3_mwarp.template.e" ($common + @{ "__SSEED__" = $s.boot_state; "__OSEED__" = $s.boot_obs }) $TO_E @("nq_1_${slot}_2_${r}_1", "a1_1_${slot}_2_${r}_1") $geq
    # v1 assigned this from an if/else expression, which yields $null for the empty branch (A1).
    [string[]]$needO = @()
    if ($geq) { $needO = @("nq_1_${slot}_2_${r}_1", "a1_1_${slot}_2_${r}_1") }
    $out += New-Job "${p}moracle-s$slot-r$r" "${p}moracle" $stg $slot 2 $r 6 "b3_moracle.template.e" ($common + @{ "__SSEED__" = $s.boot_state; "__OSEED__" = $s.boot_obs; "__OMODE__" = [int](-not $geq) }) $TO_E $needO $geq
    return $out
}
function Get-StageJobs([string]$stg) {
    $jobs = @()
    if ($stg -eq "S0") {
        $lst = @()
        foreach ($r in 1..$NINV) { $s = Get-Seed $seedIdx 1 $r; $lst += "(2~$r~$($s.outer_state)~$($s.outer_obs))" }
        $jobs += New-Job "inve-s1" "inve" "S0" 1 0 0 0 "b3_inve.template.e" @{ "__CELLINC__" = "b3_cell.inc"; "__DATASEED__" = $E_DESIGN[1]; "__CELL__" = 1; "__SLOT__" = 1; "__LIST__" = ($lst -join "|") } $TO_E @() $false
        foreach ($r in 1..$GEQ_R) { $jobs += Get-UnitJobs "S0" 1 $r $true }
    } else {
        $rr = $STAGE_R[$stg]
        foreach ($slot in $SLOTS) { foreach ($r in $rr[0]..$rr[1]) { $jobs += Get-UnitJobs $stg $slot $r $false } }
    }
    return $jobs
}
# Whole-plan fit count must equal the frozen ceiling exactly (no job outside the design).
$planFits = 0
$planByStage = @()
foreach ($stg in "S0", "S1", "S2", "S3", "S4") {
    $sj = @(Get-StageJobs $stg)
    $nf = [int]($sj | Measure-Object -Property fits -Sum).Sum
    $planFits += $nf
    $planByStage += "$stg $($sj.Count)/$nf"
}
if ($planFits -ne $FIT_CEIL) { throw "plan fit count $planFits differs from the frozen ceiling $FIT_CEIL" }
$allStage = @(Get-StageJobs $Stage)
# The same input test the main loop uses (A1: foreach over a checked array, never a pipeline over $null).
function Get-MissingInputs($j) {
    if ($null -eq $j.needs) { throw "plan defect: $($j.id) has a null dependency list" }
    $wd = if ($j.geq) { $geqWork } else { $workDir }
    $miss = @()
    foreach ($nd in @($j.needs)) { if (-not (Test-Path (Join-Path $wd "$nd.fmt"))) { $miss += $nd } }
    return $miss                                # callers wrap in @()
}
function Format-PlanLine($j) {
    $nd = if (@($j.needs).Count -gt 0) { @($j.needs) -join ";" } else { "-" }
    $om = if ($j.subs.ContainsKey("__OMODE__")) { $j.subs["__OMODE__"] } else { "-" }
    $ss = if ($j.subs.ContainsKey("__SSEED__")) { $j.subs["__SSEED__"] } else { "-" }
    $os = if ($j.subs.ContainsKey("__OSEED__")) { $j.subs["__OSEED__"] } else { "-" }
    return ("  {0,-22} {1,-12} slot {2} r {3,3} fits {4} needs={5} missing={6} sseed={7} oseed={8} omode={9}" -f $j.id, $j.jtype, $j.slot, $j.r, $j.fits, $nd, @(Get-MissingInputs $j).Count, $ss, $os, $om)
}

if ($PlanOnly) {
    # Inspection only: no scope lock applies because nothing is run, written or authorized.
    $nf = [int]($allStage | Measure-Object -Property fits -Sum).Sum
    Write-Host "B3V3_PLAN_ONLY stage ${Stage}: $($allStage.Count) planned GAUSS jobs, $nf optimized fit starts; plan total $planFits (ceiling $FIT_CEIL; jobs/fits by stage: $($planByStage -join ', ')); runs nothing and authorizes nothing"
    foreach ($j in $allStage) { Write-Host (Format-PlanLine $j) }
    exit 0
}

# ---------------------------------------------------------------- scope locks (before anything runs)
function Exit-Refused([string]$msg) { Write-Host "B3V3_REFUSED $msg"; exit 4 }
$authFile = Join-Path $here "AUTHORIZATION.txt"
$authOk = (Test-Path $authFile) -and (@(Get-Content $authFile | Where-Object { $_.Trim() -eq "AUTHORIZE B3V31 $Stage" }).Count -eq 1)
if (-not $authOk) { Exit-Refused "stage $Stage requires the line 'AUTHORIZE B3V31 $Stage' in a committed AUTHORIZATION.txt (explicit owner authorization)" }
$prior = if (Test-Path $stateFile) { Get-Content -Raw $stateFile | ConvertFrom-Json } else { $null }
$priorJobs = @()
$jobsCsv = Join-Path $resultsDir "jobs.csv"
if (Test-Path $jobsCsv) { $priorJobs = @(Import-Csv $jobsCsv | ForEach-Object { $_.job_id }) }
# A1: a recorded skip is final like a recorded job (never planned again).
if (Test-Path $skippedCsv) { $priorJobs += @(Import-Csv $skippedCsv | ForEach-Object { $_.job_id }) }
if ($prior -and $prior.stopped) { Exit-Refused "the B3 v3 track stopped ($($prior.stop_reason)); no further stage may run" }
$done = @(); if ($prior) { $done = @($prior.stages_done) }
if ($Stage -eq "S1" -and -not ($prior -and $prior.s0_passed)) { Exit-Refused "S1 requires a passed S0" }
if ($PREV.ContainsKey($Stage) -and -not ($done -contains $PREV[$Stage])) { Exit-Refused "$Stage requires a completed $($PREV[$Stage])" }
if ($done -contains $Stage) { Exit-Refused "stage $Stage already completed in $resultsDir" }
$stageSessions = @(); if ($prior) { $stageSessions = @($prior.sessions | Where-Object { $_.stage -eq $Stage }) }
$lastSess = if ($stageSessions.Count -gt 0) { $stageSessions[-1] } else { $null }
if ($lastSess -and -not $Resume -and -not $Continue) { Exit-Refused "results already contain a started $Stage session; use -Continue after a session cap or -Resume after a documented host kill" }
if ($Continue -and -not ($lastSess -and $lastSess.end_reason -eq "session_cap")) { Exit-Refused "-Continue requires a $Stage session that ended at the $SESSION_CAP_MIN-min session cap" }
if ($Resume -and -not ($lastSess -and -not $lastSess.end_reason)) { Exit-Refused "-Resume requires an interrupted (host-killed) $Stage session" }
$stageJobs = @($allStage | Where-Object { $priorJobs -notcontains $_.id })

if ($DryRun) {
    $nf = [int]($stageJobs | Measure-Object -Property fits -Sum).Sum
    Write-Host "B3 v3 stage ${Stage}: $($stageJobs.Count) GAUSS jobs to run, $nf optimized fit starts; plan total $planFits (ceiling $FIT_CEIL; jobs/fits by stage: $($planByStage -join ', ')); already recorded $($allStage.Count - $stageJobs.Count)"
    foreach ($j in $stageJobs) { Write-Host (Format-PlanLine $j) }
    if ($Stage -eq "S4") { Write-Host "  + replay of every simulated dataset (4 replay jobs) and the single final analysis" }
    exit 0
}

# ---------------------------------------------------------------- host layer (HI-1): only a supervised, console-less, gate-passed launch runs
$hostArgs = @("verify-launch", "--stage", $Stage, "--driver-pid", "$PID", "--results", $resultsDir)
if ($Resume) { $hostArgs += "--resume" }
$oldEap = $ErrorActionPreference; $ErrorActionPreference = "Continue"
try { $script:hostGate = @(& $PythonExe -I -B (Join-Path $here "b3v3_host.py") @hostArgs 2>&1 | ForEach-Object { "$_" }) } finally { $ErrorActionPreference = $oldEap }
if ($LASTEXITCODE -ne 0 -or -not ($script:hostGate -match '^B3V3_LAUNCH_OK')) {
    Exit-Refused "host layer: $(@($script:hostGate | Where-Object { $_ -match '^(B3V3_LAUNCH_REFUSED|HOSTGATE \S+ FAIL)' }) -join '; ')"
}

foreach ($d in @($resultsDir, $logDir, $genDir, $workDir, $geqDir, $geqWork)) { if (-not (Test-Path $d)) { New-Item -ItemType Directory -Force $d | Out-Null } }

function Write-RunLog([string]$msg) {
    $line = "$((Get-Date).ToString('s')) [$Stage] $msg"
    Write-Host $line
    $line | Out-File -Encoding utf8 -Append $runLog
}
function Get-State {
    $h = @{ stages_done = @(); restarts = 0; elapsed_min = 0.0; sessions = @(); stopped = $false }
    if (Test-Path $stateFile) {
        $s = Get-Content -Raw $stateFile | ConvertFrom-Json
        foreach ($p in $s.PSObject.Properties) { $h[$p.Name] = $p.Value }
        $h.stages_done = @($h.stages_done)
        $h.sessions = @($h.sessions)
    }
    return $h
}
function Save-State($st) { ($st | ConvertTo-Json -Depth 6) | Out-File -Encoding utf8 $stateFile }
$script:clockPrior = $null
$script:sessPrior = 0.0
function Get-ElapsedMin($st) {
    if ($null -eq $script:clockPrior) { return [double]$st.elapsed_min }
    return $script:clockPrior + ((Get-Date) - $script:clockStart).TotalMinutes
}
function Get-SessionMin { if ($null -eq $script:clockPrior) { return $script:sessPrior } return $script:sessPrior + ((Get-Date) - $script:clockStart).TotalMinutes }
function Update-Clock($st) {
    if ($null -ne $script:clockPrior) {
        $st.elapsed_min = Get-ElapsedMin $st
        $st.sessions[-1].session_min = Get-SessionMin
        Save-State $st
    }
}
function Invoke-Native([scriptblock]$cmd) {
    $old = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try { $out = & $cmd 2>&1 | ForEach-Object { "$_" } } finally { $ErrorActionPreference = $old }
    return [pscustomobject]@{ code = $LASTEXITCODE; text = ($out -join "`n") }
}
function Invoke-Analyzer([string[]]$argList) {
    return Invoke-Native { & $PythonExe -I -B (Join-Path $here "analyze_b3.py") --results $resultsDir --seeds (Join-Path $here "seeds.csv") --stage $Stage @argList }
}
function Stop-Study($st, [string]$reason) {
    Update-Clock $st
    $st.stopped = $true; $st.stop_reason = $reason
    if ($st.sessions.Count -gt 0 -and -not $st.sessions[-1].end_reason) { $st.sessions[-1].end_reason = "stop" }
    Save-State $st
    Write-RunLog "STAGE $Stage HALTED: $reason"
    "[$Stage] $reason" | Out-File -Encoding utf8 -Append (Join-Path $resultsDir "STOP.txt")
    $a = Invoke-Analyzer @("--mode", "final", "--stop-reason", $reason)
    Write-RunLog "final analysis (partial, no verdict): $($a.text)"
    exit 2
}
function Get-FreeGB { return [math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB, 2) }
function Test-OtherGauss {
    if (@(Get-Process -ErrorAction SilentlyContinue -Name tgauss).Count -gt 0) { return $true }
    $g = @(Get-Process -ErrorAction SilentlyContinue -Name gauss)
    if ($g.Count -eq 0) { return $false }
    $c0 = ($g | Measure-Object -Property CPU -Sum).Sum
    Start-Sleep -Seconds 3
    $c1 = (@(Get-Process -ErrorAction SilentlyContinue -Name gauss) | Measure-Object -Property CPU -Sum).Sum
    return ($c1 - $c0) -gt 0.3
}
function Wait-JobGate($st, [string]$id) {
    $sw = [System.Diagnostics.Stopwatch]::StartNew()
    while ($true) {
        $other = Test-OtherGauss
        $free = Get-FreeGB
        if (-not $other -and $free -ge $MIN_FREE_GB) { return $free }
        if ($sw.Elapsed.TotalSeconds -gt $MEM_WAIT_SEC) { Stop-Study $st "job gate for ${id}: other GAUSS=$other, free memory $free GB after $MEM_WAIT_SEC s wait" }
        Start-Sleep -Seconds 15
    }
}
function Invoke-GaussJob([string]$scriptRel, [string]$wd, [int]$timeoutSec) {
    $tmp = Join-Path $resultsDir ("_job_" + [guid]::NewGuid().ToString("N"))
    $outFile = "$tmp.out"; $errFile = "$tmp.err"
    $psi = [System.Diagnostics.ProcessStartInfo]::new()
    $psi.FileName = "cmd.exe"
    $psi.Arguments = "/c `"`"$GaussExe`" -b -x `"$scriptRel`" > `"$outFile`" 2> `"$errFile`"`""
    $psi.UseShellExecute = $false
    $psi.WorkingDirectory = $wd
    $psi.EnvironmentVariables["GAUSS26_CFG"] = $cfgDir
    $started = Get-Date
    $sw = [System.Diagnostics.Stopwatch]::StartNew()
    $proc = [System.Diagnostics.Process]::Start($psi)
    $timedOut = $false; $memKill = $false; $peak = 0
    while (-not $proc.HasExited) {
        foreach ($x in @(Get-CimInstance Win32_Process -Filter "ParentProcessId=$($proc.Id)" -ErrorAction SilentlyContinue | Where-Object Name -eq 'tgauss.exe')) {
            $pp = Get-Process -Id $x.ProcessId -ErrorAction SilentlyContinue
            if ($pp -and $pp.PeakWorkingSet64 -gt $peak) { $peak = $pp.PeakWorkingSet64 }
        }
        if ($peak / 1MB -gt $PEAK_WS_CAP_MB) { $memKill = $true }
        if ($sw.Elapsed.TotalSeconds -gt $timeoutSec) { $timedOut = $true }
        if ($memKill -or $timedOut) { & taskkill.exe /PID $proc.Id /T /F 2>&1 | Out-Null; [void]$proc.WaitForExit(30000); break }
        Start-Sleep -Milliseconds 500
    }
    $sw.Stop()
    $text = ""
    if (Test-Path $outFile) { $text += (Get-Content -Raw $outFile) }
    if (Test-Path $errFile) { $e = Get-Content -Raw $errFile; if ($e) { $text += "`n--- stderr ---`n" + $e } }
    Remove-Item -ErrorAction SilentlyContinue $outFile, $errFile
    return [pscustomobject]@{ text = $text; timedOut = $timedOut; memKill = $memKill; peakMB = [math]::Round($peak / 1MB, 0); wall = [math]::Round($sw.Elapsed.TotalSeconds, 2); started = $started.ToString('s') }
}
function Get-Line([string]$text, [string]$pat) { $m = [regex]::Match($text, $pat); if ($m.Success) { return $m.Value } else { return "" } }
function Test-GaussError([string]$text) { return [regex]::IsMatch($text, '(?i)\bG\d{4}\b|error G|Undefined symbol') }
function Export-Rows([string]$text, [string]$tag, [string]$dir, [string]$csv, [string]$header) {
    $p = Join-Path $dir $csv
    if (-not (Test-Path $p)) { $header | Out-File -Encoding ascii $p }
    $rows = foreach ($m in [regex]::Matches($text, "(?m)^$tag[ \t]+(.+?)\s*$")) { ($m.Groups[1].Value.Trim() -split '\s+') -join "," }
    if ($rows) { $rows | Out-File -Encoding ascii -Append $p }
}
# Same extraction tags, files and headers as B2 (so G-EQ compares like with like).
$T5 = "cell,slot,hyp,r,kind"
$QCOLS = (1..12 | ForEach-Object { "q$_" }) -join ","
$ACOLS = (1..12 | ForEach-Object { "a1_$_" }) -join ","
function Export-AllRows([string]$text, [string]$dir) {
    Export-Rows $text "B2_FITSTART" $dir "fitstarts.csv" "$T5,arm,start,qmult"
    Export-Rows $text "B2_FIT" $dir "fits.csv" "$T5,arm,start,qmult,rc,iters,fct,llfit,valid,nfree,minfreeq,maxfixdiff,sec"
    Export-Rows $text "B2_Q" $dir "fitq.csv" "$T5,arm,start,$QCOLS"
    Export-Rows $text "B2_SIM" $dir "sims.csv" "$T5,sseed,oseed,sumy,sumabsy,sumstates"
    Export-Rows $text "B2_INIT" $dir "init.csv" "$T5,bestidx,llsmooth,rtsdiff,$ACOLS"
    Export-Rows $text "B2_NULLQ" $dir "nullq.csv" "$T5,$QCOLS"
    Export-Rows $text "B2_INVSIM" $dir "invsim.csv" "cell,slot,hyp,r,sseed,oseed,sumy,sumabsy,sumstates"
    Export-Rows $text "B2_INVE" $dir "inve.csv" "cell,slot,hyp,r,qid,cid,ll0,ll1,dll"
    Export-Rows $text "B2_REPLAY" $dir "replay.csv" "$T5,maxdiff"
    Export-Rows $text "B2_DESIGN" $dir "design.csv" "cell,slot,dataseed,tobs,k,sumy,sumlx,sumh,qsc"
}
$jobsHeader = "job_id,jtype,stage,cell,slot,hyp,r,started,wall_s,outer_timeout_s,timed_out,budget_killed,mem_killed,peak_ws_mb,free_gb,gauss_error,done,log"
function Get-StartedFits {
    $n = 0
    foreach ($d in @($resultsDir, $geqDir)) { $p = Join-Path $d "fitstarts.csv"; if (Test-Path $p) { $n += @(Import-Csv $p).Count } }
    return $n
}
function Invoke-Job($j, $st) {
    $existing = if (Test-Path $jobsCsv) { @(Import-Csv $jobsCsv | ForEach-Object { $_.job_id }) } else { @() }
    if ($existing -contains $j.id) { Stop-Study $st "refused to rerun job $($j.id) (already in jobs.csv)" }
    $nStarted = Get-StartedFits
    if ($nStarted + $j.fits -gt $FIT_CEIL) { Stop-Study $st "fit ceiling: $nStarted started + $($j.fits) > $FIT_CEIL" }
    $remain = [int][math]::Floor(($WALL_MIN - (Get-ElapsedMin $st)) * 60)
    if ($remain -le 0) { Stop-Study $st "wall ceiling ($WALL_MIN min) exhausted before $($j.id)" }
    $free = Wait-JobGate $st $j.id
    $remain = [int][math]::Floor(($WALL_MIN - (Get-ElapsedMin $st)) * 60)
    if ($remain -le 0) { Stop-Study $st "wall ceiling ($WALL_MIN min) exhausted before $($j.id)" }
    $to = [math]::Min($j.timeout, $remain)
    $src = Get-Content -Raw (Join-Path $here $j.tmpl)
    $wd = if ($j.geq) { $geqWork } else { $workDir }
    $subs = $j.subs + @{ "__WORK__" = ($wd -replace '\\', '/') }
    foreach ($k in $subs.Keys) { $src = $src.Replace($k, [string]$subs[$k]) }
    if ($src -match '__[A-Z0-9]+__') { throw "unsubstituted placeholder $($Matches[0]) in $($j.id)" }
    $genPath = Join-Path $genDir "$($j.id).e"
    [System.IO.File]::WriteAllText($genPath, $src)
    $r = Invoke-GaussJob $genPath $here $to
    $budgetKill = $r.timedOut -and ($to -lt $j.timeout)
    $pin = (Get-Content -Raw (Join-Path $repoRoot 'sslib.pin.json') | ConvertFrom-Json).pinnedCommit
    $logRel = "logs/$($j.id).log"
    ("# job=$($j.id) stage=$Stage head=$($st.session_head) outer_timeout_s=$to timed_out=$($r.timedOut) budget_killed=$budgetKill mem_killed=$($r.memKill) peak_ws_mb=$($r.peakMB) wall_s=$($r.wall) sslib_pin=$pin started=$($r.started)`n" + $r.text) |
        Out-File -Encoding utf8 (Join-Path $resultsDir $logRel)
    $done = $r.text -match "(?m)^B2_JOB_DONE"
    $gerr = (Test-GaussError $r.text) -or (-not $done -and -not $r.timedOut -and -not $r.memKill)
    Export-AllRows $r.text $(if ($j.geq) { $geqDir } else { $resultsDir })
    if (-not (Test-Path $jobsCsv)) { $jobsHeader | Out-File -Encoding ascii $jobsCsv }
    (@($j.id, $j.jtype, $j.stage, $j.cell, $j.slot, $j.hyp, $j.r, $r.started, $r.wall.ToString($inv), $to, $r.timedOut, $budgetKill, $r.memKill, $r.peakMB, $free.ToString($inv), $gerr, $done, $logRel) -join ",") | Out-File -Encoding ascii -Append $jobsCsv
    Update-Clock $st
    Write-RunLog "$($j.id) wall=$($r.wall)s peak=$($r.peakMB)MB free@start=${free}GB done=$done gerr=$gerr timeout=$($r.timedOut) budgetkill=$budgetKill memkill=$($r.memKill) elapsed=$([math]::Round((Get-ElapsedMin $st),2))min session=$([math]::Round((Get-SessionMin),2))min"
    if ($budgetKill) { Stop-Study $st "wall ceiling reached during $($j.id)" }
    if ($r.memKill) { Stop-Study $st "memory cap ($PEAK_WS_CAP_MB MB) exceeded in $($j.id)" }
    return $r
}

# ---------------------------------------------------------------- preflight
function Add-Pre([string]$check, [string]$evidence) {
    $p = Join-Path $resultsDir "preflight.csv"
    if (-not (Test-Path $p)) { "stage,time,check,result,evidence" | Out-File -Encoding ascii $p }
    $ev = ($evidence -replace '[\r\n,"]+', ' ').Trim()
    "$Stage,$((Get-Date).ToString('s')),$check,PASS,$ev" | Out-File -Encoding ascii -Append $p
}
function Invoke-Preflight($st) {
    Write-RunLog "preflight start"
    foreach ($hg in @($script:hostGate | Where-Object { $_ -match '^HOSTGATE \S+ PASS' })) { $hp = $hg -split ' ', 4; Add-Pre "host_$($hp[1])" $(if ($hp.Count -gt 3) { $hp[3] } else { "" }) }
    $manifest = Get-Content (Join-Path $here "FREEZE.sha256")
    foreach ($f in $FROZEN_FILES) {
        $line = $manifest | Where-Object { $_ -match "^([0-9a-f]{64})\s+$([regex]::Escape($f))$" }
        if (-not $line) { Stop-Study $st "preflight: $f missing from FREEZE.sha256" }
        if ((Get-NormHash (Join-Path $here $f)) -ne ($line -split '\s+')[0]) { Stop-Study $st "preflight: frozen file $f changed" }
    }
    foreach ($pair in $REUSED) {
        $m = Get-Content (Join-Path $pair[0] "FREEZE.sha256")
        foreach ($f in $pair[1]) {
            $line = $m | Where-Object { $_ -match "\s$([regex]::Escape($f))$" }
            if (-not $line -or ($line -split '\s+')[0] -ne (Get-NormHash (Join-Path $pair[0] $f))) { Stop-Study $st "preflight: reused file $f differs from its study's frozen hash" }
        }
    }
    Add-Pre "freeze_hashes_driver" "$($FROZEN_FILES.Count) files; freeze hash $(Get-NormHash (Join-Path $here 'FREEZE.sha256'))"
    Add-Pre "reused_files" "Q0 q0_data.inc q0_design.inc; Phase C conv_lib.src equal their freezes"
    $vf = Invoke-Native { & $PythonExe -I -B (Join-Path $here "verify_b3_freeze.py") }
    $vf.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_verify_b3_freeze.log")
    if ($vf.code -ne 0 -or $vf.text -notmatch "B3V31_FREEZE_OK") { Stop-Study $st "preflight: verify_b3_freeze.py failed: $($vf.text)" }
    Add-Pre "verify_b3_freeze.py" (Get-Line $vf.text "B3V31_FREEZE_OK.*")
    $tmpSeeds = Join-Path $resultsDir "_seeds_regen.csv"
    $sg = Invoke-Native { & $PythonExe -I -B (Join-Path $here "b3_seeds.py") --write $tmpSeeds }
    if ($sg.code -ne 0 -or (Get-NormHash $tmpSeeds) -ne (Get-NormHash (Join-Path $here "seeds.csv"))) { Stop-Study $st "preflight: seeds.csv differs from b3_seeds.py --write" }
    Remove-Item -ErrorAction SilentlyContinue $tmpSeeds
    Add-Pre "seeds_regenerated" "seeds.csv equals b3_seeds.py --write"
    Push-Location $repoRoot
    try {
        $head = (& git rev-parse HEAD).Trim()
        $rel = if ($resultsDir.StartsWith($repoRoot)) { ($resultsDir.Substring($repoRoot.Length + 1) -replace '\\', '/') + '/' } else { "::outside::" }
        $porc = @(& git status --porcelain --untracked-files=all)
        $dirty = @($porc | Where-Object { -not $_.Substring(3).StartsWith($rel) })
        $changed = @(& git diff --name-only $DESIGN_COMMIT) + @($porc | ForEach-Object { $_.Substring(3) })
    } finally { Pop-Location }
    $outside = @($changed | Where-Object { $p = $_; -not ($ALLOWED_PREFIXES | Where-Object { $p.StartsWith($_) }) } | Sort-Object -Unique)
    if ($outside.Count -gt 0) { Stop-Study $st "preflight: protected paths changed since ${DESIGN_COMMIT}: $($outside -join '; ')" }
    if ($dirty.Count -gt 0) { Stop-Study $st "preflight: working tree not clean outside results/: $($dirty -join '; ')" }
    $st.session_head = $head
    Save-State $st
    Add-Pre "protected_paths" "changes since $DESIGN_COMMIT only under $($ALLOWED_PREFIXES -join ' or '); clean outside results: True; HEAD $head"
    [void](Wait-JobGate $st "preflight")
    $pv = Invoke-Native { & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $repoRoot "scripts\verify_sslib_pin.ps1") -Strict }
    $pv.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_sslib_pin.log")
    if ($pv.code -ne 0) { Stop-Study $st "preflight: verify_sslib_pin.ps1 -Strict failed" }
    Add-Pre "sslib_pin_strict" (Get-Line $pv.text "verify_sslib_pin.ps1: PASS.*")
    foreach ($t in @("test_analyze_b3.py", "test_b3.py", "test_b3v3_host.py")) {
        $fx = Invoke-Native { & $PythonExe -I -B (Join-Path $here $t) }
        $fx.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_$t.log")
        if ($fx.code -ne 0 -or $fx.text -notmatch "ALL \d+ CHECKS PASSED") { Stop-Study $st "preflight: $t failed" }
        Add-Pre $t (Get-Line $fx.text "ALL \d+ CHECKS PASSED")
    }
    $gt = Invoke-Native { & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $here "test_run_b3_guards.ps1") }
    $gt.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_test_run_b3_guards.log")
    if ($gt.code -ne 0 -or $gt.text -notmatch "ALL \d+ CHECKS PASSED") { Stop-Study $st "preflight: test_run_b3_guards.ps1 failed" }
    Add-Pre "test_run_b3_guards.ps1" (Get-Line $gt.text "ALL \d+ CHECKS PASSED")
    $tests = Join-Path $repoRoot "tests"
    foreach ($t in @(@("quaidstvpfit_test.e", 30), @("quaidstvp_loglik_xcheck_test.e", 12))) {
        [void](Wait-JobGate $st $t[0])
        $r = Invoke-GaussJob $t[0] $tests 900
        $r.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_$($t[0]).log")
        if ($r.timedOut -or $r.text -notmatch "ALL $($t[1]) CHECKS PASSED") { Stop-Study $st "preflight: $($t[0]) did not report ALL $($t[1]) CHECKS PASSED" }
        Add-Pre $t[0] "ALL $($t[1]) CHECKS PASSED wall $($r.wall) s peak $($r.peakMB) MB"
    }
    Write-RunLog "preflight PASS (HEAD $head, host layer: supervised console-less launch + recorded host gate, frozen hashes, B3 freeze + copy fidelity + B2 freeze, reused Q0/Phase C files, seeds regenerated identical, protected paths unchanged since $DESIGN_COMMIT, clean tree, no other GAUSS, pin strict, analyzer fixtures, B3 design checks, driver guards, Stage6 30/30, P5 12/12)"
}

function Get-ReplayList([int]$slot) {
    $sims = @()
    if (Test-Path (Join-Path $resultsDir "sims.csv")) { $sims = @(Import-Csv (Join-Path $resultsDir "sims.csv")) }
    $doneR = @{}
    if (Test-Path (Join-Path $resultsDir "replay.csv")) { foreach ($x in Import-Csv (Join-Path $resultsDir "replay.csv")) { $doneR["$([int][double]::Parse($x.slot,$inv))-$([int][double]::Parse($x.r,$inv))-$([int][double]::Parse($x.kind,$inv))"] = 1 } }
    $lst = @()
    foreach ($s in $sims) {
        $sl = [int][double]::Parse($s.slot, $inv); $rr = [int][double]::Parse($s.r, $inv); $k = [int][double]::Parse($s.kind, $inv)
        if ($sl -ne $slot -or $doneR.ContainsKey("$sl-$rr-$k")) { continue }
        $sd = Get-Seed $seedIdx $sl $rr
        $ss = if ($k -eq 1) { $sd.outer_state } else { $sd.boot_state }
        $os = if ($k -eq 1) { $sd.outer_obs } else { $sd.boot_obs }
        $lst += "(1~$sl~2~$rr~$k~$ss~$os)"
    }
    return $lst
}
function Invoke-Replay($st, [int]$slot) {
    $lst = Get-ReplayList $slot
    if ($lst.Count -eq 0) { return }
    $j = New-Job "replay-c1-s$slot" "replay" $Stage $slot 0 0 0 "b3_replay.template.e" @{ "__CELLINC__" = "b3_cell.inc"; "__DATASEED__" = $E_DESIGN[$slot]; "__CELL__" = 1; "__SLOT__" = $slot; "__LIST__" = ($lst -join "|") } $TO_REPLAY @() $false
    [void](Invoke-Job $j $st)
}

# ---------------------------------------------------------------- main
$st = Get-State
$sessRec = $null
if ($Resume) {
    $sessRec = $st.sessions[-1]
    # HI-1: at most one restart per stage (not only per session), licensed by the supervisor after a classified external_terminated exit.
    if ((@($st.sessions | Where-Object { $_.stage -eq $Stage } | ForEach-Object { [int]$_.restarts }) | Measure-Object -Sum).Sum -ge 1) { Stop-Study $st "second interruption in stage $Stage after its single restart" }
    $sessRec.restarts = [int]$sessRec.restarts + 1
    $st.restarts = [int]$st.restarts + 1
    Save-State $st
    Write-RunLog "RESUME after a supervisor-classified external_terminated exit (supervisor session $env:B3V3_SUPERVISOR_SESSION; stage restart 1 of 1); accumulated clocks unchanged"
}
Invoke-Preflight $st
if (-not $Resume) {
    $st.sessions = @($st.sessions) + [pscustomobject]@{ stage = $Stage; started = (Get-Date).ToString('o', $inv); head = $st.session_head; restarts = 0; session_min = 0.0; end_reason = $null }
    Save-State $st
    $st = Get-State
} else { $st = Get-State }
$script:clockStart = Get-Date
$script:clockPrior = [double]$st.elapsed_min
$script:sessPrior = [double]$st.sessions[-1].session_min
Write-RunLog "measurement start: $($stageJobs.Count) jobs, accumulated $($script:clockPrior) of $WALL_MIN min, session $($script:sessPrior) of $SESSION_CAP_MIN min$(if ($Continue) { ' (continued after session cap)' })"

foreach ($j in $stageJobs) {
    if ((Get-SessionMin) -ge $SESSION_CAP_MIN) {
        $st.sessions[-1].end_reason = "session_cap"
        Update-Clock $st
        Write-RunLog "SESSION CAP ($SESSION_CAP_MIN min) reached before $($j.id); stage $Stage continues with -Continue in a new session"
        exit 5
    }
    $missing = @(Get-MissingInputs $j)
    if ($missing.Count -gt 0) {
        # A1: the analyzer records the skip (skipped.csv), counts it against the family budget and checks.
        $why = "input $($missing -join ';') was not saved by its source job"
        Write-RunLog "$($j.id) not run: $why (recorded as SKIPPED)"
        $a = Invoke-Analyzer @("--mode", "skip", "--job", $j.id, "--reason", $why)
        Write-RunLog "analyzer skip $($j.id): $($a.text)"
        if ($a.code -ne 0) { Stop-Study $st "analyzer after skipping $($j.id): $($a.text)" }
        continue
    }
    [void](Invoke-Job $j $st)
    $a = Invoke-Analyzer @("--mode", "check")
    Write-RunLog "analyzer $($j.id): $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "analyzer after $($j.id): $($a.text)" }
}

if ($Stage -eq "S0") {
    $a = Invoke-Analyzer @("--mode", "gate")
    Write-RunLog "analyzer S0 gates: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "S0 gate: $($a.text)" }
    $st.s0_passed = $true
} elseif ($Stage -eq "S4") {
    foreach ($s in $SLOTS) { Invoke-Replay $st $s }
    $a = Invoke-Analyzer @("--mode", "check", "--replay-done")
    Write-RunLog "analyzer S4 after replay: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "analyzer after S4 replay: $($a.text)" }
}
if ($Stage -ne "S0") {
    # A1: every planned job of the stage must now be recorded as run or skipped; any other gap is counted.
    $a = Invoke-Analyzer @("--mode", "check", "--stage-complete")
    Write-RunLog "analyzer $Stage completeness: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "analyzer at the end of ${Stage}: $($a.text)" }
}
$st.sessions[-1].end_reason = "stage_done"
Update-Clock $st
$a = Invoke-Analyzer @("--mode", "final")
Write-RunLog "final analysis: $($a.text); elapsed_min $([math]::Round((Get-ElapsedMin $st),2)) of $WALL_MIN min"
$st.stages_done = @($st.stages_done) + $Stage
Save-State $st
exit 0
