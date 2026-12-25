<#
.SYNOPSIS
  TVP speed stage T2 driver: CMLMT BFGS (arm BFGS) against the shipped
  Newton-switch configuration (arm SHIP). Implements dev/TVP_SPEED_PROTOCOL.md
  (FROZEN v0.2) sections 3, 5, 6 and 7. See README.md in this directory.
.DESCRIPTION
  Study mode (no switch): runs the fixed stage order N2, N3, ANCHOR3, then
  the automatic N4 decision, then -- only if N4 is included -- N4 and
  ANCHOR4. Strictly sequential, one GAUSS process at a time, under
  tests\gauss26_cfg_override. Every invocation resumes from
  results\run_state.json at the next unstarted job (resumption after an
  environmental stop is mandatory, protocol section 7); a job that was
  started and did not finish (driver killed, crash, reboot) is an
  integrity stop, recovered only by -IntegrityRerun (review B1).

  Before every stage: P0 (protocol section 6): --verify and
  --prerun-verify of make_freeze_manifest.py, HEAD and the clean-tree
  rule, verify_sslib_pin.ps1 -Strict, quaidstvpfit_test.e ALL 30,
  quaidstvp_loglik_xcheck_test.e ALL 12, t2_equiv.e. Before every job:
  the section 5 load controls (another GAUSS computation, 5 s mean CPU
  load above 50%, free memory below 1 GB): waits in 60 s steps for up to
  10 minutes, then an environmental stop (exit code 3). After every job:
  the reference-probe load-outlier rule (one whole-job redo whose
  endpoints must be byte-identical) and the gates. Gate and integrity
  stops exit 2 and write results\STOP.txt; they go to the owner via the
  Orca coordinator before anything else is done.

  The driver prints no speed ratio (protocol section 7, interim look):
  runs.csv holds the raw timings, analyze_t2.py computes the ratios.

  Modes:
   -DryRun        print the frozen plan and the budget projections; runs nothing.
   -Smoke         stand-in grid on non-study seeds (Stage 6 fixture seed 7
                  and Phase C seed 1001), -ResultsDir outside this directory
                  required; P0's manifest/clean-tree items are reported, not
                  binding; t2_equiv.e runs as a copy with a non-study
                  calibration seed. Never study evidence.
   -Calibration   protocol section 9 step 4: seeds 7901-7910 only, working in
                  results\calibration_run (or -ResultsDir), then writes the
                  calibration record calibration\calibration_*.csv/run_log and
                  calibration\REFERENCE_BASELINE.json. Gates are reported,
                  not binding. Refused unless the committed harness review record
                  names an Approved commit that is an ancestor of HEAD with
                  nothing under this directory changed since (review C1).
   -IntegrityRerun <stage> -Reason <text>
                  protocol section 7 integrity rerun after an integrity stop
                  (GAUSS error, an endpoint mismatch or a started job that did
                  not finish): keeps the failed outputs, records the reason and
                  reruns the affected stage in full. <stage> must be the stage
                  the stop recorded as affected (integrity_stage in the state;
                  re-check R1) -- never one the operator chooses. Refused after
                  one integrity failure (the second stops the study). With
                  -Calibration the stage is CAL: the calibration is restarted
                  from its first job under a new run index (calibration is never
                  study evidence, section 9 step 4, so no failure limit applies).
   -TestHooks <file>  synthetic tests only (requires -Smoke): dot-sourced
                  after the definitions to replace load sampling, sleeping,
                  memory reading or the baseline. Refused in study mode.
#>
param(
    [switch]$DryRun,
    [switch]$Smoke,
    [switch]$Calibration,
    [string]$SmokeStages = "N2",
    [switch]$SmokeSkipP0Gauss,
    [string]$IntegrityRerun = "",
    [string]$Reason = "",
    [string]$ResultsDir = "",
    [string]$GaussExe = "C:\gauss26\tgauss.exe",
    [string]$TestHooks = ""
)

$ErrorActionPreference = "Stop"
$inv = [System.Globalization.CultureInfo]::InvariantCulture
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$repoRoot = (Resolve-Path (Join-Path $here "..\..\..")).Path
$convDir = Join-Path $here "..\tvp_conv_study"
$cfgDir = Join-Path $repoRoot "tests\gauss26_cfg_override"
$T2REL = "dev/experiments/tvp_speed_t2"

# ================================================================ frozen constants (protocol sections 3-7)
$QSCALE = 0.01                       # true Q = _convTrueQ(n1, 0.01) (Phase C)
$MAXITERS = 500                      # DGP caps
$MAXTIME = 600                       # minutes, every fit
$ANCHOR_MAXITERS = @{ 3 = 2000; 4 = 500 }
$ANCHOR_TOBS = 500
$ANCHOR_SEED = 204
$QMULTS = @(1, 10, 0.1)              # shipped start, 10x, 0.1x
$RESERVES = 7101..7120               # per (n1, tobs), in order
$CAL_SEEDS = 7901..7910
$BUDGET_MIN = 300.0
$TIMEOUT_SEC = @{ N2 = 900; N3 = 1800; N4 = 1800; ANCHOR3 = 5400; ANCHOR4 = 2700 }
$P0_TIMEOUT_SEC = 900
$SCREEN_TIMEOUT_SEC = 600
$LOAD_MAX_PCT = 50.0
$LOAD_MIN_FREE_GB = 1.0
$LOAD_WAIT_STEP_SEC = 60
$LOAD_WAIT_MAX_SEC = 600
$GAUSS_IDE_CPU_SEC = 0.3             # over a 3 s window
$REF_NEVAL = 50
$OUTLIER_FACTOR = 1.5
$N4_MIN_FREE_GB = 4.0
$N4_PHASEC_MEDIAN_WALL = 52.6        # s per fit, Phase C n1 = 4
$N4_JOBS = 12
$A4_PHASEC_WALL = @{ "1" = 212.2; "10" = 195.59; "0.1" = 153.35 }   # Phase C n1 = 4 anchor wall s (sum 561.14)
$PROJ_FACTOR = 1.5
$ENV_STOP_DEADLINE_DAYS = 14
$STAGE_ORDER = @("N2", "N3", "ANCHOR3", "N4", "ANCHOR4")
$STAGE_N1 = @{ N2 = 2; N3 = 3; ANCHOR3 = 3; N4 = 4; ANCHOR4 = 4 }
# DGP stage grids: (tobs, harm) configurations and study seeds.
$STAGE_CONFIGS = @{
    N2 = @(@(200, 1), @(200, 2), @(500, 1)); N3 = @(@(200, 1), @(200, 2)); N4 = @(, @(200, 1))
}
$STAGE_SEEDS = @{ N2 = 7001..7008; N3 = 7001..7006; N4 = 7001..7004 }
$PHASEC_ANCHOR_BEST = @{ 3 = -6841.8654840494210; 4 = -5093.0797856105437 }

# Calibration cells (protocol section 9 step 4; one job per seed; 7901 is t2_equiv.e's calibration cell).
$CAL_CELLS = @(
    @(7901, 2, 200, 1, 1), @(7902, 2, 200, 2, 1), @(7903, 2, 500, 1, 1), @(7904, 2, 200, 1, 10), @(7905, 2, 200, 1, 0.1),
    @(7906, 3, 200, 1, 1), @(7907, 3, 200, 2, 1), @(7908, 3, 200, 1, 10), @(7909, 3, 200, 1, 0.1), @(7910, 2, 500, 1, 10))

# Process priority of each GAUSS job (study: Normal). Test hooks may lower it.
$script:GaussPriority = "Normal"
$script:BaselineFile = Join-Path $here "calibration\REFERENCE_BASELINE.json"
$script:TestExitAfterJob = ""

# ================================================================ mode checks and paths
$mode = "study"
if ($Smoke) { $mode = "smoke" }
if ($Calibration) { if ($Smoke) { throw "-Smoke and -Calibration are exclusive" }; $mode = "calibration" }
if ($mode -eq "study" -and ($ResultsDir -or $TestHooks)) { throw "study mode writes to this directory's results\ only; -TestHooks is allowed only with -Smoke (or a -Calibration test run with -ResultsDir outside this directory)" }
if ($mode -eq "smoke" -and -not $ResultsDir) { throw "-Smoke requires -ResultsDir outside this directory" }
if ($TestHooks -and -not $ResultsDir) { throw "-TestHooks is allowed only with -Smoke, or with -Calibration and a -ResultsDir outside this directory" }
if ($ResultsDir) {
    $rdFull = [System.IO.Path]::GetFullPath($ResultsDir)
    if ($rdFull.StartsWith([System.IO.Path]::GetFullPath($here), [System.StringComparison]::OrdinalIgnoreCase)) { throw "-ResultsDir must be outside $here" }
}
# Calibration works in results\calibration_run (its per-job logs are gitignored,
# and an ignored file outside results\ would fail --prerun-verify, S1), then
# copies its summary record into calibration\.
$resultsDir = if ($ResultsDir) { $ResultsDir } elseif ($mode -eq "calibration") { Join-Path $here "results\calibration_run" } else { Join-Path $here "results" }
$logDir = Join-Path $resultsDir "logs"
$genDir = Join-Path $resultsDir "gen"
$runsCsv = Join-Path $resultsDir "runs.csv"
$gatesCsv = Join-Path $resultsDir "gates.csv"
$loadCsv = Join-Path $resultsDir "load.csv"
$stateFile = Join-Path $resultsDir "run_state.json"
$runLog = Join-Path $resultsDir "run_log.txt"
$stopFile = Join-Path $resultsDir "STOP.txt"

$RUNS_HEADER = "run_index,cell_id,stage,n1,tobs,harm,seed_study,seed_used,qmult,attempt,kind,arm,rep,rc,iters,n_obj_eval,cmlmt_s,mle_s,chain_s,fct,llfit,maxgrad,qfit_sum,ll_true,tol,ref_s,job_wall_s,log"
$GATES_HEADER = "run_index,cell_id,stage,n1,tobs,harm,seed_study,seed_used,qmult,group,rc_SHIP,rc_BFGS,iters_SHIP,iters_BFGS,nobj_SHIP,nobj_BFGS,ll_SHIP,ll_BFGS,dll,ll_true,tol,best_ll,cat_SHIP,cat_BFGS,E1,E2,E3,E4,E4_note,Q_agree,B_agree,dq_rel,db_abs,outlier_first,redone,outlier_redo,flagged,attempt_used"
$LOAD_HEADER = "time,event,job_id,attempt,kind,free_gb,cpu_pct,other_gauss,waits,wait_s,condition,ref_s,baseline_s,outlier,note"

# ================================================================ small helpers
function D([string]$s) { return [double]::Parse($s, $inv) }
function F($v) { if ($null -eq $v) { return "" }; if ($v -is [double] -or $v -is [single]) { return ([double]$v).ToString("R", $inv) }; return "$v" }
function Q([string]$s) { if ($s -match '[,"]') { return '"' + ($s -replace '"', '""') + '"' }; return $s }
function Write-RunLog([string]$msg) {
    $line = "$((Get-Date).ToString('s')) $msg"
    Write-Host $line
    if (-not $DryRun) { $line | Out-File -Encoding utf8 -Append $runLog }
}
function Add-Csv([string]$path, [string]$header, [object[]]$vals) {
    if (-not (Test-Path $path)) { $header | Out-File -Encoding ascii $path }
    (($vals | ForEach-Object { Q (F $_) }) -join ",") | Out-File -Encoding ascii -Append $path
}
function Add-LoadRow([string]$evt, [string]$jobId, $attempt, [string]$kind, $s, $nWaits, $waitSec, [string]$cond, $ref, $base, $outl, [string]$note) {
    $fg = $null; $cp = $null; $og = $null
    if ($s) { $fg = $s.free_gb; $cp = $s.cpu_pct; $og = $s.other_gauss }
    Add-Csv $loadCsv $LOAD_HEADER @((Get-Date).ToString('s'), $evt, $jobId, $attempt, $kind, $fg, $cp, $og, $nWaits, $waitSec, $cond, $ref, $base, $outl, $note)
}

# ---------------------------------------------------------------- state
function ConvertTo-Hash($o) {
    if ($null -eq $o) { return $null }
    if ($o -is [System.Management.Automation.PSCustomObject]) {
        $h = @{}
        foreach ($p in $o.PSObject.Properties) { $h[$p.Name] = ConvertTo-Hash $p.Value }
        return $h
    }
    # Arrays stay arrays (empty and one-element ones included); null elements are dropped.
    if ($o -is [System.Collections.IEnumerable] -and -not ($o -is [string])) { return , @($o | Where-Object { $null -ne $_ } | ForEach-Object { ConvertTo-Hash $_ }) }
    return $o
}
function Get-State {
    if (Test-Path $stateFile) { return ConvertTo-Hash (Get-Content -Raw $stateFile | ConvertFrom-Json) }
    return @{ mode = $mode; run_index = 1; stages_done = @(); jobs_done = @(); stopped = $false; budget_used_s = 0.0
        cells = @{}; seedmaps = @{}; stage_jobs = @{}; env_stop = $null; env_stops = @(); integrity_failures = 0; integrity_reruns = @() }
}
function Save-State($st) { Update-Budget $st; if (-not $DryRun) { ($st | ConvertTo-Json -Depth 12) | Out-File -Encoding utf8 $stateFile } }
# Budget clock (protocol section 7): starts at the first P0 (Stage N2's preflight
# in study mode); counts this session's wall time since then, minus time spent
# in load checks and waits (section 5 item 2). Time between sessions (an
# environmental stop, or after a crash) is never counted.
$script:SessionStart = $null
$script:SessionBase = 0.0
$script:SessionWait = 0.0
function Start-BudgetClock($st) {
    if (-not $st.budget_start) { $st.budget_start = (Get-Date).ToString('s'); $st.budget_used_s = 0.0 }
    if ($null -eq $script:SessionStart) { $script:SessionStart = Get-Date; $script:SessionBase = [double]$st.budget_used_s; $script:SessionWait = 0.0 }
}
function Update-Budget($st) {
    if ($null -eq $script:SessionStart) { return }
    $st.budget_used_s = $script:SessionBase + ((Get-Date) - $script:SessionStart).TotalSeconds - $script:SessionWait
}
function Get-UsedMin($st) { Update-Budget $st; return [double]$st.budget_used_s / 60.0 }
function N($v) { if ($null -eq $v -or $v -eq "") { return $null }; if ($v -is [string]) { return D $v }; return [double]$v }
function Stop-Study($st, [string]$kind, [string]$reason) {
    # Re-check R1: an integrity stop records the affected stage, the only one
    # -IntegrityRerun accepts. Every integrity reason starts with "[<stage>]".
    if ($kind -eq "integrity") {
        $st.integrity_stage = $(if ($reason -match '^\[([A-Z0-9]+)\]') { $Matches[1] } else { $null })
    }
    $st.stopped = $true
    $st.stop_kind = $kind
    $st.stop_reason = $reason
    $st.stop_time = (Get-Date).ToString('s')
    Save-State $st
    Write-RunLog "STUDY HALTED ($kind): $reason"
    "kind=$kind`nrun_index=$($st.run_index)`ntime=$($st.stop_time)`nreason=$reason" | Out-File -Encoding utf8 $stopFile
    if ($kind -eq "gate" -or $kind -eq "integrity") { Write-Host "GATE/INTEGRITY STOP: report to the owner via the Orca coordinator before anything else is done (protocol section 7)." }
    exit 2
}

# ---------------------------------------------------------------- GAUSS jobs
# One tgauss job under an outer timeout; stdout goes straight to $outFile so
# an interrupted job leaves its partial output behind (kept as evidence).
function Invoke-GaussJob([string]$scriptPath, [string]$workDir, [int]$timeoutSec, [string]$outFile) {
    $errFile = "$outFile.err"
    $psi = [System.Diagnostics.ProcessStartInfo]::new()
    $psi.FileName = "cmd.exe"
    $psi.Arguments = "/c `"`"$GaussExe`" -b -x `"$scriptPath`" > `"$outFile`" 2> `"$errFile`"`""
    $psi.UseShellExecute = $false
    $psi.WorkingDirectory = $workDir
    $psi.EnvironmentVariables["GAUSS26_CFG"] = $cfgDir
    $started = Get-Date
    $sw = [System.Diagnostics.Stopwatch]::StartNew()
    $proc = [System.Diagnostics.Process]::Start($psi)
    if ($script:GaussPriority -ne "Normal") { try { $proc.PriorityClass = $script:GaussPriority } catch { } }
    $timedOut = $false
    if (-not $proc.WaitForExit($timeoutSec * 1000)) {
        $timedOut = $true
        & taskkill.exe /PID $proc.Id /T /F 2>&1 | Out-Null
        [void]$proc.WaitForExit(30000)
    }
    $sw.Stop()
    $text = ""
    if (Test-Path $outFile) { $text += (Get-Content -Raw $outFile) }
    if (Test-Path $errFile) { $e = Get-Content -Raw $errFile; if ($e) { $text += "`n--- stderr ---`n" + $e }; Remove-Item -ErrorAction SilentlyContinue $errFile }
    return [pscustomobject]@{ text = $text; timedOut = $timedOut; wall = [math]::Round($sw.Elapsed.TotalSeconds, 2); started = $started.ToString('s') }
}
function Get-Tag([string]$text, [string]$tag) {
    $m = [regex]::Match($text, "(?m)^$tag[ \t]+(\S+)")
    if ($m.Success) { return $m.Groups[1].Value } else { return "" }
}
function Get-Block([string]$text, [string]$tag) {
    $m = [regex]::Match($text, "(?ms)^$tag[ \t]*\r?\n(.*?)(?=^T2_)")
    if ($m.Success) { return (($m.Groups[1].Value -split "\r?\n" | ForEach-Object { $_.Trim() } | Where-Object { $_ }) -join "`n") }
    return $null
}
function Test-GaussError([string]$text) { return [regex]::IsMatch($text, '(?i)\bG\d{4}\b|error G|Undefined symbol') }

# ---------------------------------------------------------------- load controls (protocol section 5 item 1-2)
# Another GAUSS computation: any tgauss.exe, or an interactive gauss.exe that
# used more than 0.3 s of CPU over a 3 s window (an idle IDE is allowed).
function Get-OtherGauss {
    if (@(Get-Process -ErrorAction SilentlyContinue -Name tgauss).Count -gt 0) { return $true }
    $g = @(Get-Process -ErrorAction SilentlyContinue -Name gauss)
    if ($g.Count -eq 0) { return $false }
    $c0 = ($g | Measure-Object -Property CPU -Sum).Sum
    Start-Sleep -Seconds 3
    $c1 = (@(Get-Process -ErrorAction SilentlyContinue -Name gauss) | Measure-Object -Property CPU -Sum).Sum
    return ($c1 - $c0) -gt $GAUSS_IDE_CPU_SEC
}
function Get-FreeGB { return [math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB, 3) }
function Get-CpuPct5s {
    $v = @()
    for ($i = 0; $i -lt 5; $i++) {
        $v += (@(Get-CimInstance Win32_Processor) | Measure-Object -Property LoadPercentage -Average).Average
        if ($i -lt 4) { Start-Sleep -Seconds 1 }
    }
    return [math]::Round(($v | Measure-Object -Average).Average, 1)
}
function Get-LoadSample { return [pscustomobject]@{ other_gauss = (Get-OtherGauss); cpu_pct = (Get-CpuPct5s); free_gb = (Get-FreeGB) } }
function Invoke-Sleep([int]$sec) { Start-Sleep -Seconds $sec }
function Get-Condition($s) {
    $c = @()
    if ($s.other_gauss) { $c += "other-GAUSS" }
    if ([double]$s.cpu_pct -gt $LOAD_MAX_PCT) { $c += "cpu>$LOAD_MAX_PCT%" }
    if ([double]$s.free_gb -lt $LOAD_MIN_FREE_GB) { $c += "free<$($LOAD_MIN_FREE_GB)GB" }
    return ($c -join "+")
}
# Waits while a load condition holds (60 s steps, up to 10 minutes), then an
# environmental stop. Returns the clean sample and the wait record. Only the
# waiting is excluded from the budget (protocol section 7: "time spent waiting
# under item 2"): from the first reading that shows a load condition until the
# condition clears. The load check itself (about 8 s per job) is counted.
function Wait-Load($st, [string]$jobId, $attempt, [string]$kind) {
    $script:WaitStart = $null
    try { return (Wait-LoadInner $st $jobId $attempt $kind) } finally { if ($script:WaitStart) { $script:SessionWait += ((Get-Date) - $script:WaitStart).TotalSeconds } }
}
function Wait-LoadInner($st, [string]$jobId, $attempt, [string]$kind) {
    $waited = 0; $waits = 0
    while ($true) {
        $s = Get-LoadSample
        $cond = Get-Condition $s
        if ($cond -and -not $script:WaitStart) { $script:WaitStart = Get-Date }
        if (-not $cond) {
            if ($st.env_stop) {
                $es = $st.env_stop
                $es.cleared = (Get-Date).ToString('s')
                $st.env_stops = @(@($st.env_stops) + $es)
                $st.env_stop = $null
                Save-State $st
                Write-RunLog "environmental stop of $($es.started) cleared; resuming at the next unstarted job $jobId"
                Add-LoadRow "env_resume" $jobId $attempt $kind $s 0 0 "" $null $null $null "stop began $($es.started)"
            }
            return [pscustomobject]@{ sample = $s; waits = $waits; wait_s = $waited }
        }
        if ($waited -ge $LOAD_WAIT_MAX_SEC) {
            $now = (Get-Date).ToString('s')
            if ($st.env_stop) {
                $st.env_stop.attempts = @(@($st.env_stop.attempts) + @{ time = $now; condition = $cond })
            } else {
                $st.env_stop = @{ started = $now; job_id = $jobId; condition = $cond; attempts = @() }
            }
            Save-State $st
            Add-LoadRow "env_stop" $jobId $attempt $kind $s $waits $waited $cond $null $null $null "environmental stop; resumption is mandatory"
            Write-RunLog "ENVIRONMENTAL STOP before $jobId : load condition '$cond' held for $LOAD_WAIT_MAX_SEC s. Resumption is mandatory (protocol section 7): rerun this driver once the condition clears; it resumes at the next unstarted job."
            exit 3
        }
        Add-LoadRow "load_wait" $jobId $attempt $kind $s ($waits + 1) $waited $cond $null $null $null "waiting $LOAD_WAIT_STEP_SEC s"
        Invoke-Sleep $LOAD_WAIT_STEP_SEC
        $waited += $LOAD_WAIT_STEP_SEC; $waits++
    }
}

# ---------------------------------------------------------------- Phase C reference (budget projection, N4 rule)
$PHASEC_SUMMARY = Join-Path $convDir "results\summary.csv"
$phaseC = @()
if (Test-Path $PHASEC_SUMMARY) { $phaseC = @(Import-Csv $PHASEC_SUMMARY | Where-Object { $_.replicate -eq "r1" }) }
function Get-PhaseCWorstWall([int]$n1, [int]$tobs, [int]$harm, [double]$qmult, [int]$pcMode) {
    $w = @($phaseC | Where-Object { [int]$_.mode -eq $pcMode -and [int]$_.n1 -eq $n1 -and [int]$_.tobs -eq $tobs -and [int]$_.harm -eq $harm -and (D $_.qmult) -eq $qmult } | ForEach-Object { D $_.wall_s })
    if ($w.Count -eq 0) { return $null }
    return ($w | Measure-Object -Maximum).Maximum
}
# S0's worst-case per-job rule with BFGS's rate taken as SHIP's: each fit of
# the job is projected at 1.5 x the Phase C wall time of that cell
# configuration (the worst over Phase C's seeds), i.e. 6 fits for a DGP job
# and 2 for an anchor job.
function Get-JobProjectionSec($job) {
    if ($mode -eq "smoke") { return 0.0 }
    if ($job.kind -eq "anchor") { $w = Get-PhaseCWorstWall $job.n1 $ANCHOR_TOBS 2 $job.qmult 2; return 2 * $PROJ_FACTOR * $w }
    $w = Get-PhaseCWorstWall $job.n1 $job.tobs $job.harm $job.qmult 1
    if ($null -eq $w) { throw "no Phase C reference for projection of $($job.id)" }
    return 6 * $PROJ_FACTOR * $w
}

# ---------------------------------------------------------------- grid
function Get-HName([int]$harm) { if ($harm -eq 1) { return "Horacle" } else { return "Hstatic" } }
function New-Job([string]$stg, [string]$kind, [int]$n1, [int]$tobs, [int]$harm, [int]$seedStudy, [int]$seedUsed, [double]$qmult, [int]$maxIters, [double]$qscale) {
    $qs = $qmult.ToString($inv)
    $id = "$stg-n1$n1-t$tobs-s$seedUsed-$(Get-HName $harm)-q$qs"
    return [pscustomobject]@{ id = $id; stage = $stg; kind = $kind; n1 = $n1; tobs = $tobs; harm = $harm; seed_study = $seedStudy; seed_used = $seedUsed
        qmult = $qmult; maxIters = $maxIters; maxTime = $MAXTIME; qscale = $qscale; group = "$stg|$n1|$tobs|$seedUsed|$harm" }
}
# Smoke stand-ins: non-study seeds only (Stage 6 fixture seed 7 at qscale 1;
# Phase C seed 1001), anchors capped at 5 iterations.
function Get-SmokeSpec([string]$stg) {
    switch ($stg) {
        "N2" { return @{ configs = @(, @(120, 1)); seeds = @(7); qscale = 1.0; reserves = @(1101, 1102) } }
        "N3" { return @{ configs = @(, @(200, 1)); seeds = @(1001); qscale = $QSCALE; reserves = @(1101, 1102) } }
        "N4" { return @{ configs = @(, @(200, 1)); seeds = @(1001); qscale = $QSCALE; reserves = @(1101, 1102) } }
    }
}
function Get-StageJobs([string]$stg, $st) {
    $n1 = $STAGE_N1[$stg]
    $jobs = @()
    if ($stg -like "ANCHOR*") {
        $cap = if ($mode -eq "smoke") { 5 } else { $ANCHOR_MAXITERS[$n1] }
        foreach ($q in $QMULTS) { $jobs += New-Job $stg "anchor" $n1 $ANCHOR_TOBS 2 $ANCHOR_SEED $ANCHOR_SEED $q $cap 0 }
        return $jobs
    }
    if ($mode -eq "smoke") { $sp = Get-SmokeSpec $stg; $cfgs = $sp.configs; $seeds = $sp.seeds; $qsc = $sp.qscale } else { $cfgs = $STAGE_CONFIGS[$stg]; $seeds = $STAGE_SEEDS[$stg]; $qsc = $QSCALE }
    foreach ($cfg in $cfgs) {
        $map = $st.seedmaps["$stg|$n1|$($cfg[0])"]
        foreach ($sd in $seeds) {
            $used = [int]$map["$sd"]
            foreach ($q in $QMULTS) { $jobs += New-Job $stg "dgp" $n1 $cfg[0] $cfg[1] $sd $used $q $MAXITERS $qsc }
        }
    }
    return $jobs
}
function Get-CalibrationJobs {
    $jobs = @()
    foreach ($c in $CAL_CELLS) { $jobs += New-Job "CAL" "dgp" $c[1] $c[2] $c[3] $c[0] $c[0] $c[4] $MAXITERS $QSCALE }
    return $jobs
}

# ---------------------------------------------------------------- P0 preflight (protocol section 6)
function Invoke-Python([string[]]$a) {
    $out = & python -B -I @a 2>&1 | Out-String
    return [pscustomobject]@{ rc = $LASTEXITCODE; text = $out }
}
# Paths of `git status --porcelain -z` output: entries are NUL-separated
# "XY path"; a rename or copy (R or C in XY) is followed by an entry holding
# the original path. Both paths of a rename are returned (review nit 10), with
# no quoting (-z never quotes).
function Get-PorcelainPaths([string]$z) {
    $e = @($z -split "`0")
    $out = @()
    $i = 0
    while ($i -lt $e.Count) {
        $x = $e[$i]
        if ($x.Length -ge 4) {
            $out += [pscustomobject]@{ status = $x.Substring(0, 2); path = $x.Substring(3) }
            if ($x.Substring(0, 2) -match '[RC]' -and $i + 1 -lt $e.Count) { $i++; $out += [pscustomobject]@{ status = $x.Substring(0, 2); path = $e[$i] } }
        }
        $i++
    }
    return $out
}
# P0 clean tree (S1): the protocol's `git status --porcelain --untracked-files=all
# --ignored` (here with -z) lists nothing outside $allowedPrefix. Returns the
# offending paths. $z is for tests only.
function Test-CleanTree([string]$allowedPrefix, $z = $null) {
    if ($null -eq $z) {
        Push-Location $repoRoot
        try { $z = (@(& git status --porcelain -z --untracked-files=all --ignored) -join "`n") } finally { Pop-Location }
    }
    return @(Get-PorcelainPaths $z | Where-Object { $_.path -notlike "$allowedPrefix*" } | ForEach-Object { "$($_.status) $($_.path)" })
}
function Invoke-P0([string]$stg, $st) {
    Start-BudgetClock $st
    Write-RunLog "[$stg] P0 preflight start (mode $mode)"
    $binding = ($mode -eq "study")
    $fails = @()
    $notes = @()
    $passed = @("freeze manifest")
    $mf = Join-Path $here "make_freeze_manifest.py"
    $r = Invoke-Python @($mf, "--verify")
    $r.text | Out-File -Encoding utf8 (Join-Path $logDir "P0_$($stg)_verify.log")
    if ($r.rc -ne 0 -or $r.text -notmatch '(?m)^MANIFEST OK') { $fails += "freeze manifest --verify" }
    if ($mode -ne "calibration") {
        $r = Invoke-Python @($mf, "--prerun-verify")
        $r.text | Out-File -Encoding utf8 (Join-Path $logDir "P0_$($stg)_prerun_verify.log")
        if ($r.rc -ne 0 -or $r.text -notmatch '(?m)^MANIFEST OK') { if ($binding) { $fails += "pre-run manifest --prerun-verify" } else { $notes += "prerun-verify not OK (smoke: not binding)" } } else { $passed += "pre-run manifest" }
    }
    Push-Location $repoRoot
    try { $head = "$(& git rev-parse HEAD)".Trim(); $prerunCommit = "$(& git log -1 --format=%H -- "$T2REL/PRERUN_MANIFEST.json")".Trim() } finally { Pop-Location }
    $allowed = if ($mode -ne "smoke") { "$T2REL/results/" } else { "" }
    if ($mode -ne "smoke") {
        $dirty = Test-CleanTree $allowed
        if ($dirty.Count -gt 0) { $fails += "tree not clean outside $allowed : $(($dirty | Select-Object -First 5) -join '; ')" } else { $passed += "clean tree" }
    } else { $notes += "clean-tree and HEAD rules not applied (smoke)" }
    if ($binding) {
        if (-not $prerunCommit) { $fails += "no committed PRERUN_MANIFEST.json" }
        else {
            Push-Location $repoRoot
            try { & git merge-base --is-ancestor $prerunCommit $head; $anc = $LASTEXITCODE } finally { Pop-Location }
            if ($anc -ne 0) { $fails += "HEAD $head is not the pre-run-manifest commit $prerunCommit or later" }
        }
        if (-not $st.run_head) { $st.run_head = $head; Save-State $st }
        if ($head -ne $st.run_head) { $fails += "HEAD $head differs from the run commit $($st.run_head)" }
    } elseif ($mode -eq "calibration") {
        if (-not $st.run_head) { $st.run_head = $head; Save-State $st }
        if ($head -ne $st.run_head) { $fails += "HEAD $head differs from the calibration commit $($st.run_head)" }
    }
    & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $repoRoot "scripts\verify_sslib_pin.ps1") -Strict *> (Join-Path $logDir "P0_$($stg)_sslib_pin.log")
    if ($LASTEXITCODE -ne 0) { $fails += "verify_sslib_pin.ps1 -Strict" } else { $passed += "sslib pin strict" }
    if ($fails.Count -gt 0) { Stop-Study $st "gate" "[$stg] P0 failed: $($fails -join ' | ')" }
    if (-not ($mode -eq "smoke" -and $SmokeSkipP0Gauss)) {
        $tests = Join-Path $repoRoot "tests"
        foreach ($t in @(@("quaidstvpfit_test.e", 30), @("quaidstvp_loglik_xcheck_test.e", 12))) {
            $w = Wait-Load $st "P0-$stg-$($t[0])" 1 "p0"
            $r = Invoke-GaussJob (Join-Path $tests $t[0]) $tests $P0_TIMEOUT_SEC (Join-Path $logDir "P0_$($stg)_$($t[0]).log")
            if ($r.timedOut -or $r.text -notmatch "ALL $($t[1]) CHECKS PASSED") { $fails += "$($t[0]) did not report ALL $($t[1]) CHECKS PASSED" } else { $passed += "$($t[0]) $($t[1])/$($t[1])" }
        }
        $eqPath = Join-Path $here "t2_equiv.e"
        if ($mode -eq "smoke") {
            $eqPath = Join-Path $genDir "t2_equiv_smoke.e"
            $src = (Get-Content -Raw (Join-Path $here "t2_equiv.e")) -replace '(?m)^equivCalSeed = 7901;', 'equivCalSeed = 1001;'
            [System.IO.File]::WriteAllText($eqPath, $src)
        }
        $w = Wait-Load $st "P0-$stg-t2_equiv" 1 "p0"
        $r = Invoke-GaussJob $eqPath $here $P0_TIMEOUT_SEC (Join-Path $logDir "P0_$($stg)_t2_equiv.log")
        $ok = (Get-Tag $r.text "T2_EQ_PASS") -ne "" -and (D (Get-Tag $r.text "T2_EQ_PASS")) -eq 1 -and $r.text -match '(?m)^T2_EQ_DONE'
        if ($r.timedOut -or -not $ok -or (Test-GaussError $r.text)) { $fails += "t2_equiv.e (arm SHIP == shipped path) failed" } else { $passed += "t2_equiv exact" }
    } else { $notes += "P0 GAUSS tests skipped (-SmokeSkipP0Gauss)" }
    if ($fails.Count -gt 0) { Stop-Study $st "gate" "[$stg] P0 failed: $($fails -join ' | ')" }
    if ($binding) { $passed += "HEAD is the run commit" }
    Write-RunLog "[$stg] P0 PASS (HEAD $head; $($passed -join '; '))$(if ($notes.Count) { ' NOTES: ' + ($notes -join '; ') })"
}

# ---------------------------------------------------------------- admissibility (protocol section 3)
function Get-SeedMap([string]$stg, [int]$n1, [int]$tobs, [int[]]$seeds, [int[]]$reserves, [double]$qsc, $st) {
    $all = @($seeds) + @($reserves)
    $name = "screen_$($stg)_n1$($n1)_t$tobs"
    $tmpl = Get-Content -Raw (Join-Path $here "t2_screen.template.e")
    $src = $tmpl -replace '__N1__', $n1 -replace '__TOBS__', $tobs -replace '__SEEDS__', ("{" + ($all -join ",") + "}") -replace '__QSCALE__', $qsc.ToString($inv)
    [System.IO.File]::WriteAllText((Join-Path $genDir "$name.e"), $src)
    $w = Wait-Load $st $name 1 "screen"
    $r = Invoke-GaussJob (Join-Path $genDir "$name.e") $here $SCREEN_TIMEOUT_SEC (Join-Path $logDir "$name.log")
    if ($r.timedOut) { Stop-Study $st "gate" "[$stg] outer timeout in admissibility screen n1=$n1 tobs=$tobs" }
    if ((Test-GaussError $r.text) -or $r.text -notmatch '(?m)^T2_SCREEN_DONE') { Stop-Study $st "integrity" "[$stg] GAUSS error in admissibility screen n1=$n1 tobs=$tobs" }
    $ok = @{}
    foreach ($m in [regex]::Matches($r.text, 'seed=\s*(\S+)\s+minw=\s*(\S+)\s+maxw=\s*(\S+)\s+admissible=\s*(\S+)')) {
        $ok[[int](D $m.Groups[1].Value)] = ((D $m.Groups[4].Value) -eq 1)
    }
    $map = @{}
    $next = 0
    foreach ($sd in $seeds) {
        if ($ok[$sd]) { $map["$sd"] = $sd; continue }
        while ($next -lt $reserves.Count -and -not $ok[$reserves[$next]]) { $next++ }
        if ($next -ge $reserves.Count) { Stop-Study $st "gate" "[$stg] reserve seeds exhausted for n1=$n1 tobs=$tobs" }
        $map["$sd"] = $reserves[$next]; $next++
        Write-RunLog "[$stg] seed $sd inadmissible for n1=$n1 tobs=$tobs -> reserve $($map["$sd"])"
    }
    return $map
}
function Initialize-SeedMaps([string]$stg, $st) {
    if ($stg -like "ANCHOR*") { return }
    $n1 = $STAGE_N1[$stg]
    if ($mode -eq "smoke") { $sp = Get-SmokeSpec $stg; $cfgs = $sp.configs; $seeds = $sp.seeds; $res = $sp.reserves; $qsc = $sp.qscale } else { $cfgs = $STAGE_CONFIGS[$stg]; $seeds = $STAGE_SEEDS[$stg]; $res = $RESERVES; $qsc = $QSCALE }
    foreach ($tobs in @($cfgs | ForEach-Object { $_[0] } | Select-Object -Unique)) {
        $key = "$stg|$n1|$tobs"
        if ($st.seedmaps.ContainsKey($key)) { continue }
        $st.seedmaps[$key] = Get-SeedMap $stg $n1 $tobs $seeds $res $qsc $st
        Save-State $st
    }
}

# ---------------------------------------------------------------- job output parsing
function Read-JobOutput([string]$t) {
    $runs = @()
    $a = @([regex]::Matches($t, '(?m)^T2_RUN_A[ \t]+(.+)$'))
    $b = @([regex]::Matches($t, '(?m)^T2_RUN_B[ \t]+(.+)$'))
    for ($i = 0; $i -lt [math]::Min($a.Count, $b.Count); $i++) {
        $va = @($a[$i].Groups[1].Value.Trim() -split '\s+'); $vb = @($b[$i].Groups[1].Value.Trim() -split '\s+')
        $runs += [pscustomobject]@{ arm = $(if ((D $va[0]) -eq 0) { "SHIP" } else { "BFGS" }); rep = [int](D $va[1]); rc = (D $va[2]); iters = (D $va[3]); nobj = (D $va[4])
            cmlmt_s = (D $va[5]); mle_s = (D $vb[0]); chain_s = (D $vb[1]); fct = (D $vb[2]); llfit = (D $vb[3]); maxgrad = (D $vb[4]); qsum = (D $vb[5])
            endpoint = "$($va[0]) $($va[1]) $($va[2]) $($va[3]) $($va[4]) | $($vb[2]) $($vb[3]) $($vb[4]) $($vb[5])" }
    }
    return $runs
}
# Endpoint parts of a job's output, in order: every run's endpoint fields
# (arm rep rc iters nobj Fct LL maxgrad sum(Qfit); no timing), then the LL,
# determinism, Qfit and bFinal blocks. Equal parts = byte-identical endpoints.
function Get-EndpointParts([string]$t) {
    $parts = @(Read-JobOutput $t | ForEach-Object { "RUN " + $_.endpoint })
    foreach ($tag in @("T2_LL_SHIP", "T2_LL_BFGS", "T2_DET_SHIP", "T2_DET_BFGS")) { $v = Get-Tag $t $tag; if ($v) { $parts += "$tag $v" } }
    foreach ($tag in @("T2_QFIT_SHIP", "T2_QFIT_BFGS", "T2_BFINAL_SHIP", "T2_BFINAL_BFGS")) { $v = Get-Block $t $tag; if ($null -ne $v) { $parts += "$tag`n$v" } }
    return $parts
}
# Two finished attempts of one cell (first attempt and load-outlier redo) have
# byte-identical endpoints iff their endpoint parts are equal, in order. (An
# interrupted attempt is never compared: it is an integrity stop, see B1 in
# Assert-NoInterruptedJob.)
function Test-EndpointsMatch([string]$oldText, [string]$newText) {
    $o = @(Get-EndpointParts $oldText); $n = @(Get-EndpointParts $newText)
    if ($o.Count -eq 0 -or $o.Count -ne $n.Count) { return $false }
    for ($i = 0; $i -lt $o.Count; $i++) { if ($o[$i] -cne $n[$i]) { return $false } }
    return $true
}
# Protocol section 7 (harness review B1): a job that was started and did not
# finish (the driver was killed, crashed, or the machine went down) is an
# integrity event, never a silent rerun -- a rerun would draw a new timing for
# that cell after its partial log (which shows each fit's CMLMT seconds as it
# runs) could have been seen. Recovery is only -IntegrityRerun <that job's
# stage> (the recorded affected stage, re-check R1), which reruns it in full and counts toward the two-failure limit. An
# interruption between jobs (no job in progress) resumes normally.
function Assert-NoInterruptedJob($st) {
    $ip = $st.job_in_progress
    if (-not $ip) { return }
    Add-LoadRow "interrupted_job" $ip.id $ip.attempt $ip.kind $null $null $null "" $null $null $null "started job did not finish (log $($ip.log)); integrity stop"
    Stop-Study $st "integrity" "[$(($ip.id -split '-')[0])] job $($ip.id) attempt $($ip.attempt) ($($ip.kind)) was started and did not finish (log $($ip.log)). A started job is never rerun silently; recover with -IntegrityRerun $(($ip.id -split '-')[0]) -Reason <text> (protocol section 7)."
}

# ---------------------------------------------------------------- categories and gates (protocol section 6)
function Get-Category([double]$rc, [double]$ll, $llTrue, [double]$best, [double]$tol) {
    if ($rc -eq 0) {
        if ($null -ne $llTrue -and $ll -lt $llTrue - $tol) { return "CONV-FAILC3" }
        if ($ll -lt $best - $tol) { return "CONV-LOCAL" }
        return "CONV-GLOBAL"
    }
    if ($rc -eq 2) { return "CAPPED" }
    return "OTHER-RC($rc)"
}

# ---------------------------------------------------------------- one job (one cell attempt)
function Invoke-CellAttempt($job, $st, [int]$attempt, [string]$kind) {
    $timeout = $TIMEOUT_SEC[$job.stage]
    if ($job.stage -eq "CAL") { $timeout = $TIMEOUT_SEC["N$($job.n1)"] }
    $w = Wait-Load $st $job.id $attempt $kind
    $proj = Get-JobProjectionSec $job
    if ($mode -ne "calibration" -and (Get-UsedMin $st) + $proj / 60.0 -gt $BUDGET_MIN) {
        Add-LoadRow "budget_stop" $job.id $attempt $kind $w.sample $w.waits $w.wait_s "" $null $null $null "used $([math]::Round((Get-UsedMin $st),1)) min + projected $([math]::Round($proj/60,1)) min > $BUDGET_MIN"
        Stop-Study $st "budget" "[$($job.stage)] budget stop: next job $($job.id) projected $([math]::Round($proj/60,1)) min would take the used $([math]::Round((Get-UsedMin $st),1)) min past $BUDGET_MIN min"
    }
    $tmplName = if ($job.kind -eq "anchor") { "t2_anchor.template.e" } else { "t2_fit.template.e" }
    $src = (Get-Content -Raw (Join-Path $here $tmplName)) -replace '__N1__', $job.n1 -replace '__TOBS__', $job.tobs -replace '__SEED__', $job.seed_used -replace '__HARM__', $job.harm `
        -replace '__QMULT__', $job.qmult.ToString($inv) -replace '__MAXITERS__', $job.maxIters -replace '__MAXTIME__', $job.maxTime -replace '__QSCALE__', $job.qscale.ToString($inv) -replace '__NREF__', $REF_NEVAL
    $gen = Join-Path $genDir "$($job.id).e"
    [System.IO.File]::WriteAllText($gen, $src)
    $logRel = "logs/$($job.id).a$attempt.log"
    $st.job_in_progress = @{ id = $job.id; attempt = $attempt; kind = $kind; log = $logRel; run_index = $st.run_index }
    Save-State $st
    $r = Invoke-GaussJob $gen $here $timeout (Join-Path $resultsDir $logRel)
    "`n# job=$($job.id) attempt=$attempt kind=$kind run_index=$($st.run_index) head=$($st.run_head) outer_timeout_s=$timeout timed_out=$($r.timedOut) wall_s=$($r.wall) started=$($r.started) projected_s=$([math]::Round($proj,1))" | Out-File -Encoding utf8 -Append (Join-Path $resultsDir $logRel)
    $t = $r.text
    if ($r.timedOut) { Stop-Study $st "gate" "[$($job.stage)] outer timeout ($timeout s) in $($job.id) attempt $attempt" }
    if ((Test-GaussError $t) -or $t -notmatch '(?m)^T2_DONE') { Stop-Study $st "integrity" "[$($job.stage)] GAUSS error (no T2_DONE or an error code) in $($job.id) attempt $attempt" }
    $runs = @(Read-JobOutput $t)
    $want = if ($job.kind -eq "anchor") { 2 } else { 6 }
    if ($runs.Count -ne $want) { Stop-Study $st "integrity" "[$($job.stage)] $($job.id) reported $($runs.Count) fits, expected $want" }
    $ref = D (Get-Tag $t "T2_REF_SEC")
    $llTrueTxt = ""
    if ($job.kind -eq "dgp") { $llTrueTxt = Get-Tag $t "T2_LLTRUE" }
    $tolTxt = Get-Tag $t "T2_TOL"
    foreach ($x in $runs) {
        Add-Csv $runsCsv $RUNS_HEADER @($st.run_index, $job.id, $job.stage, $job.n1, $job.tobs, $job.harm, $job.seed_study, $job.seed_used, $job.qmult.ToString($inv), $attempt, $kind,
            $x.arm, $x.rep, $x.rc, $x.iters, $x.nobj, $x.cmlmt_s, $x.mle_s, $x.chain_s, $x.fct, $x.llfit, $x.maxgrad, $x.qsum, $llTrueTxt, $tolTxt, $ref, $r.wall, $logRel)
    }
    $minw = D (Get-Tag $t "T2_MINW"); $maxw = D (Get-Tag $t "T2_MAXW")
    if ($job.kind -eq "dgp" -and -not ($minw -gt 0 -and $maxw -lt 1)) { Stop-Study $st "integrity" "[$($job.stage)] $($job.id): dataset not admissible inside the job (minw $minw maxw $maxw) although the screen passed it" }
    return [pscustomobject]@{ text = $t; runs = $runs; ref = $ref; wall = $r.wall; sample = $w.sample; waits = $w.waits; wait_s = $w.wait_s; log = $logRel }
}

# Per-cell record from a finished attempt (no timing except the reference
# probe), stored in the state. Doubles are stored as round-trip strings.
function New-CellRecord($job, $res, [int]$attempt) {
    $t = $res.text
    $s1 = $res.runs | Where-Object { $_.arm -eq "SHIP" -and $_.rep -eq 1 } | Select-Object -First 1
    $b1 = $res.runs | Where-Object { $_.arm -eq "BFGS" -and $_.rep -eq 1 } | Select-Object -First 1
    $llTrue = $null
    if ($job.kind -eq "dgp") { $llTrue = D (Get-Tag $t "T2_LLTRUE") }
    $tol = D (Get-Tag $t "T2_TOL")
    $llS = D (Get-Tag $t "T2_LL_SHIP"); $llB = D (Get-Tag $t "T2_LL_BFGS")
    $det = ((D (Get-Tag $t "T2_DET_SHIP")) -eq 1) -and ((D (Get-Tag $t "T2_DET_BFGS")) -eq 1)
    # E4 (DGP only): no BFGS fit with rc 0 has LL < LL(true Q) - tol. Where SHIP
    # is CONV-FAILC3, E1 governs (evaluated with the group).
    $e4raw = $true
    if ($job.kind -eq "dgp") { foreach ($x in @($res.runs | Where-Object { $_.arm -eq "BFGS" -and $_.rc -eq 0 })) { if ($x.llfit -lt $llTrue - $tol) { $e4raw = $false } } }
    $shipFailC3 = ($job.kind -eq "dgp" -and $s1.rc -eq 0 -and $llS -lt $llTrue - $tol)
    return @{ id = $job.id; stage = $job.stage; kind = $job.kind; n1 = $job.n1; tobs = $job.tobs; harm = $job.harm; seed_study = $job.seed_study; seed_used = $job.seed_used
        qmult = $job.qmult.ToString($inv); group = $job.group; rc_S = $s1.rc; rc_B = $b1.rc; it_S = $s1.iters; it_B = $b1.iters; nobj_S = $s1.nobj; nobj_B = $b1.nobj
        ll_S = (F $llS); ll_B = (F $llB); ll_true = (F $llTrue); tol = (F $tol); det = $det; e2 = ([math]::Abs($llB - $llS) -le $tol); e4raw = $e4raw; ship_failc3 = $shipFailC3
        dq_rel = (Get-Tag $t "T2_DQ_REL"); db_abs = (Get-Tag $t "T2_DB_ABS"); ref_first = (F $res.ref); outlier_first = $null; redone = $false; ref_redo = $null; outlier_redo = $null
        attempt_used = $attempt; log = $res.log; gated = $false }
}

function Get-Baseline([string]$stg, $st) {
    if ($mode -ne "calibration" -and (Test-Path $script:BaselineFile)) {
        $b = Get-Content -Raw $script:BaselineFile | ConvertFrom-Json
        return [pscustomobject]@{ value = [double]$b.median_ref_s; source = "calibration" }
    }
    $refs = @(Get-StageCells $stg $st | Select-Object -First 3 | ForEach-Object { N $_.ref_first } | Where-Object { $null -ne $_ })
    if ($refs.Count -lt 3) { return $null }
    return [pscustomobject]@{ value = ($refs | Measure-Object -Minimum).Minimum; source = "first-three-jobs minimum" }
}
# The stage's cells of the current run index, in run order.
function Get-StageCells([string]$stg, $st) {
    return @(@($st.stage_jobs[$stg]) | Where-Object { $_ -and $st.cells.ContainsKey($_) -and [int]$st.cells[$_].run_index -eq [int]$st.run_index } | ForEach-Object { $st.cells[$_] })
}

# Load-outlier rule (protocol section 5 items 3-4): an outlier cell is redone
# once as a whole new job; its endpoints must be byte-identical to the first
# attempt's; the redo's timing enters r (analyze_t2.py uses each cell's
# highest attempt). An interrupted redo is an integrity stop (B1).
function Invoke-OutlierCheck($c, $st) {
    $job = $script:jobIndex[$c.id]
    if ($null -eq $c.outlier_first) {
        $b = Get-Baseline $c.stage $st
        if ($null -eq $b) { return }
        $c.baseline = (F $b.value); $c.baseline_source = $b.source
        $c.outlier_first = ((N $c.ref_first) -gt $OUTLIER_FACTOR * $b.value)
        Save-State $st
        Add-LoadRow "outlier_check" $c.id $c.attempt_used "first" $null $null $null "" $c.ref_first $b.value $c.outlier_first "baseline: $($b.source)"
    }
    if (-not $c.outlier_first -or $c.redone -or $mode -eq "calibration") { return }
    Write-RunLog "[$($c.stage)] $($c.id) load outlier (reference probe $($c.ref_first) s > $OUTLIER_FACTOR x baseline $($c.baseline) s): redo as a whole new job"
    $att = [int]$c.attempt_used + 1
    $res = Invoke-CellAttempt $job $st $att "redo"
    $first = Get-Content -Raw (Join-Path $resultsDir $c.log)
    if (-not (Test-EndpointsMatch $first $res.text)) { Stop-Study $st "integrity" "[$($c.stage)] $($c.id) load-outlier redo endpoints are not byte-identical to the first attempt" }
    $c.redone = $true; $c.ref_redo = (F $res.ref); $c.outlier_redo = ($res.ref -gt $OUTLIER_FACTOR * (N $c.baseline)); $c.attempt_used = $att; $c.log = $res.log
    $st.job_in_progress = $null
    Save-State $st
    Add-LoadRow "job" $c.id $att "redo" $res.sample $res.waits $res.wait_s "" $res.ref $c.baseline $c.outlier_redo "redo; endpoints identical"
    Write-RunLog "[$($c.stage)] $($c.id) redo done: endpoints identical; redo outlier=$($c.outlier_redo)$(if ($c.outlier_redo) { ' (cell flagged)' })"
}
function Invoke-PendingOutliers([string]$stg, $st) {
    foreach ($c in @(Get-StageCells $stg $st)) { Invoke-OutlierCheck $c $st }
}

function Write-GateRow($c, $st) {
    $flag = ($c.outlier_redo -eq $true)
    $dll = $null
    if ($c.ll_S -and $c.ll_B) { $dll = (N $c.ll_B) - (N $c.ll_S) }
    $qa = $null; $ba = $null
    if ($c.dq_rel) { $qa = ((N $c.dq_rel) -le 1e-3) }
    if ($c.db_abs) { $ba = ((N $c.db_abs) -le 1e-5) }
    Add-Csv $gatesCsv $GATES_HEADER @($st.run_index, $c.id, $c.stage, $c.n1, $c.tobs, $c.harm, $c.seed_study, $c.seed_used, $c.qmult, $c.group, $c.rc_S, $c.rc_B, $c.it_S, $c.it_B, $c.nobj_S, $c.nobj_B,
        $c.ll_S, $c.ll_B, $dll, $c.ll_true, $c.tol, $c.best, $c.cat_S, $c.cat_B, $c.E1, $c.E2, $c.E3, $c.E4, $c.E4_note,
        $qa, $ba, $c.dq_rel, $c.db_abs, $c.outlier_first, $c.redone, $c.outlier_redo, $flag, $c.attempt_used)
}

# Gates of a finished dataset group (its three starts): best-found LL over the
# six repetition-1 fits (anchors: the larger of that and Phase C's recorded
# best), categories, E1-E4.
function Invoke-GroupGates([string]$group, $st) {
    $cs = @($st.cells.Values | Where-Object { $_.group -eq $group -and [int]$_.run_index -eq [int]$st.run_index } | Sort-Object { $_.id })
    $best = ($cs | ForEach-Object { N $_.ll_S; N $_.ll_B } | Measure-Object -Maximum).Maximum
    if ($cs[0].kind -eq "anchor" -and $mode -ne "smoke") { $best = [math]::Max($best, $PHASEC_ANCHOR_BEST[[int]$cs[0].n1]) }
    $bad = @()
    foreach ($c in $cs) {
        $c.best = (F $best)
        $c.cat_S = Get-Category $c.rc_S (N $c.ll_S) (N $c.ll_true) $best (N $c.tol)
        $c.cat_B = Get-Category $c.rc_B (N $c.ll_B) (N $c.ll_true) $best (N $c.tol)
        $c.E1 = ($c.rc_S -eq $c.rc_B) -and ($c.cat_S -eq $c.cat_B)
        $c.E2 = [bool]$c.e2
        if ($c.kind -eq "anchor") { $c.E3 = "n/a" } else { $c.E3 = [bool]$c.det }
        if ($c.kind -eq "anchor") { $c.E4 = "n/a"; $c.E4_note = "anchor" }
        elseif ($c.cat_S -eq "CONV-FAILC3") { $c.E4 = $c.E1; $c.E4_note = "SHIP CONV-FAILC3: E1 governs (reported)" }
        else { $c.E4 = [bool]$c.e4raw; $c.E4_note = "" }
        $c.gated = $true
        Write-GateRow $c $st
        $fail = @()
        if (-not $c.E1) { $fail += "E1" }; if (-not $c.E2) { $fail += "E2" }; if ($c.E3 -eq $false) { $fail += "E3" }; if ($c.E4 -eq $false) { $fail += "E4" }
        if ($c.cat_S -ne "CONV-GLOBAL") { Write-RunLog "[$($c.stage)] REPORT: $($c.id) SHIP category $($c.cat_S) (BFGS $($c.cat_B))" }
        Write-RunLog "[$($c.stage)] gates $($c.id): cat SHIP/BFGS=$($c.cat_S)/$($c.cat_B) rc=$($c.rc_S)/$($c.rc_B) E1=$($c.E1) E2=$($c.E2) E3=$($c.E3) E4=$($c.E4)"
        if ($fail.Count) { $bad += "$($c.id): $($fail -join ',')" }
    }
    Save-State $st
    if ($bad.Count -and $mode -ne "calibration") { Stop-Study $st "gate" "[$($cs[0].stage)] endpoint gate FAILED: $($bad -join '; ')" }
}
# EA (protocol section 6): all three BFGS anchor fits rc 0 and CONV-GLOBAL.
function Invoke-EA([string]$stg, $st) {
    $cs = @(Get-StageCells $stg $st)
    $ea = ($cs.Count -eq 3) -and (@($cs | Where-Object { $_.rc_B -eq 0 -and $_.cat_B -eq "CONV-GLOBAL" }).Count -eq 3)
    $st.("EA_" + $stg) = $ea
    Save-State $st
    Add-Csv (Join-Path $resultsDir "anchor_gates.csv") "run_index,stage,EA,cats_BFGS,rcs_BFGS" @($st.run_index, $stg, $ea, (($cs | ForEach-Object { $_.cat_B }) -join "/"), (($cs | ForEach-Object { $_.rc_B }) -join "/"))
    Write-RunLog "[$stg] EA=$ea (BFGS categories $(($cs | ForEach-Object { $_.cat_B }) -join '/'))"
    if (-not $ea -and $mode -ne "calibration") { Stop-Study $st "gate" "[$stg] EA anchor gate FAILED" }
}

# Runs one cell: skips it if done; a started-but-unfinished job is an integrity stop.
function Invoke-Cell($job, $st) {
    if (@($st.jobs_done) -contains "$($st.run_index)|$($job.id)") { return }
    Assert-NoInterruptedJob $st
    $attempt = 1; $kind = "first"
    $res = Invoke-CellAttempt $job $st $attempt $kind
    $c = New-CellRecord $job $res $attempt
    $c.run_index = $st.run_index
    $st.cells[$job.id] = $c
    if (-not $st.stage_jobs.ContainsKey($job.stage)) { $st.stage_jobs[$job.stage] = @() }
    if (-not (@($st.stage_jobs[$job.stage]) -contains $job.id)) { $st.stage_jobs[$job.stage] = @(@($st.stage_jobs[$job.stage]) + $job.id) }
    $st.job_in_progress = $null
    $st.jobs_done = @(@($st.jobs_done) + "$($st.run_index)|$($job.id)")
    Save-State $st
    Add-LoadRow "job" $job.id $attempt $kind $res.sample $res.waits $res.wait_s "" $res.ref $null $null ""
    Write-RunLog "[$($job.stage)] $($job.id) attempt $attempt ($kind) done: rc SHIP/BFGS $($c.rc_S)/$($c.rc_B); E2=$($c.e2) E3=$($c.det); budget used $([math]::Round((Get-UsedMin $st),1)) min"
    # Immediate per-cell gates (E2; E3 and E4 on DGP cells unless SHIP is
    # CONV-FAILC3; the rc half of E1). The category half of E1 needs the group.
    if ($mode -ne "calibration") {
        $f = @()
        if (-not $c.e2) { $f += "E2" }
        if ($job.kind -eq "dgp" -and -not $c.det) { $f += "E3" }
        if ($job.kind -eq "dgp" -and -not $c.ship_failc3 -and -not $c.e4raw) { $f += "E4" }
        if ($c.rc_S -ne $c.rc_B) { $f += "E1(rc)" }
        if ($f.Count) {
            $c.E1 = ($c.rc_S -eq $c.rc_B); $c.E2 = [bool]$c.e2; $c.E3 = $(if ($job.kind -eq "dgp") { [bool]$c.det } else { "n/a" }); $c.E4 = $(if ($job.kind -eq "dgp" -and -not $c.ship_failc3) { [bool]$c.e4raw } else { "n/a" })
            $c.E4_note = "immediate check; categories not computed"
            Write-GateRow $c $st
            Stop-Study $st "gate" "[$($job.stage)] endpoint gate FAILED in $($job.id): $($f -join ',')"
        }
    }
    if ($script:TestExitAfterJob -and $script:TestExitAfterJob -eq $job.id) { Write-RunLog "TEST HOOK: simulated crash after $($job.id)"; exit 9 }
}

# ---------------------------------------------------------------- N4 decision (protocol section 3, R2/S4)
function Get-N4Projection {
    $n4 = $PROJ_FACTOR * $N4_PHASEC_MEDIAN_WALL * 2 * 3 * $N4_JOBS
    $n4Job = $PROJ_FACTOR * $N4_PHASEC_MEDIAN_WALL * 2 * 3
    $a4Jobs = @($QMULTS | ForEach-Object { $PROJ_FACTOR * $A4_PHASEC_WALL[$_.ToString($inv)] * 2 })
    return [pscustomobject]@{ n4_s = $n4; n4_job_s = $n4Job; a4_s = ($a4Jobs | Measure-Object -Sum).Sum; a4_job_max_s = ($a4Jobs | Measure-Object -Maximum).Maximum }
}
function Invoke-N4Decision($st) {
    if ($st.n4_decision) { return }
    $free = Get-FreeGB   # the single reading; never retaken
    $p = Get-N4Projection
    $remaining = $BUDGET_MIN - (Get-UsedMin $st)
    $why = @()
    if ($free -lt $N4_MIN_FREE_GB) { $why += "free memory $free GB < $N4_MIN_FREE_GB GB" }
    if (($p.n4_s + $p.a4_s) / 60.0 -gt $remaining) { $why += "projection $([math]::Round(($p.n4_s + $p.a4_s)/60,1)) min > remaining $([math]::Round($remaining,1)) min" }
    if ($p.n4_job_s -gt 0.5 * $TIMEOUT_SEC["N4"]) { $why += "N4 job $([math]::Round($p.n4_job_s,0)) s > half its timeout" }
    if ($p.a4_job_max_s -gt 0.5 * $TIMEOUT_SEC["ANCHOR4"]) { $why += "ANCHOR4 job $([math]::Round($p.a4_job_max_s,0)) s > half its timeout" }
    $inc = ($why.Count -eq 0)
    $st.n4_decision = @{ included = $inc; free_gb = $free; n4_proj_min = [math]::Round($p.n4_s / 60, 2); a4_proj_min = [math]::Round($p.a4_s / 60, 2); n4_job_s = [math]::Round($p.n4_job_s, 1)
        a4_job_max_s = [math]::Round($p.a4_job_max_s, 1); remaining_min = [math]::Round($remaining, 2); reasons = ($why -join "; "); time = (Get-Date).ToString('s') }
    Save-State $st
    $note = "N4 decision: $(if ($inc) { 'INCLUDED' } else { 'EXCLUDED' }); free memory $free GB (single reading); N4 projection $($st.n4_decision.n4_proj_min) min; ANCHOR4 projection $($st.n4_decision.a4_proj_min) min; remaining budget $($st.n4_decision.remaining_min) min; N4 job $($st.n4_decision.n4_job_s) s vs $(0.5*$TIMEOUT_SEC['N4']) s; largest ANCHOR4 job $($st.n4_decision.a4_job_max_s) s vs $(0.5*$TIMEOUT_SEC['ANCHOR4']) s$(if (-not $inc) { '; ' + $st.n4_decision.reasons })"
    Add-LoadRow "n4_decision" "N4_DECISION" $null "" ([pscustomobject]@{ free_gb = $free; cpu_pct = $null; other_gauss = $null }) $null $null "" $null $null $null $note
    Write-RunLog $note
}

# ---------------------------------------------------------------- stages
function Test-StageNeedsGauss([string]$stg, $st) {
    if (-not (@($st.stages_started) -contains $stg)) { return $true }
    foreach ($j in @(Get-StageJobs $stg $st)) { if (-not (@($st.jobs_done) -contains "$($st.run_index)|$($j.id)")) { return $true } }
    # A cell whose outlier check has not run yet (crash right after its job)
    # needs GAUSS only if the check would call for a redo.
    $b = Get-Baseline $stg $st
    foreach ($c in @(Get-StageCells $stg $st)) {
        $out = $c.outlier_first
        if ($null -eq $out) { $out = ($null -ne $b -and (N $c.ref_first) -gt $OUTLIER_FACTOR * $b.value) }
        if ($out -eq $true -and -not $c.redone -and $mode -ne "calibration") { return $true }
    }
    return $false
}
function Invoke-Stage([string]$stg, $st) {
    if (@($st.stages_done) -contains $stg) { return }
    if (-not $st.stages_started) { $st.stages_started = @() }
    # A stage whose jobs have all finished (the driver died after its last job,
    # before closing it) is closed without P0 or any GAUSS job, so that after
    # ANCHOR3 the N4 decision really is the first action (review nit 2).
    if (Test-StageNeedsGauss $stg $st) { Invoke-P0 $stg $st } else { Write-RunLog "[$stg] all jobs already finished; closing the stage without P0 (no GAUSS job left)" }
    if (-not (@($st.stages_started) -contains $stg)) { $st.stages_started = @(@($st.stages_started) + $stg); Save-State $st }
    Initialize-SeedMaps $stg $st
    $jobs = @(Get-StageJobs $stg $st)
    foreach ($j in $jobs) { $script:jobIndex[$j.id] = $j }
    $groups = @($jobs | ForEach-Object { $_.group } | Select-Object -Unique)
    foreach ($g in $groups) {
        foreach ($j in @($jobs | Where-Object { $_.group -eq $g })) { Invoke-Cell $j $st; Invoke-PendingOutliers $stg $st }
        if (@($jobs | Where-Object { $_.group -eq $g } | Where-Object { -not $st.cells[$_.id].gated }).Count -gt 0) { Invoke-GroupGates $g $st }
    }
    if ($stg -like "ANCHOR*") { Invoke-EA $stg $st }
    $st.stages_done = @(@($st.stages_done) + $stg)
    Save-State $st
    Write-RunLog "[$stg] stage complete; budget used $([math]::Round((Get-UsedMin $st),1)) of $BUDGET_MIN min"
    if ($stg -eq "ANCHOR3") { Invoke-N4Decision $st }     # immediately, no operator pause (R2)
    if ($stg -eq "N2") { Write-InterimLook $st }
}
# The one interim look (protocol section 7): integrity, budget and the budget
# projection only. No timing column and no speed ratio is printed.
function Write-InterimLook($st) {
    $cs = @(Get-StageCells "N2" $st)
    $rem = 0.0
    foreach ($s in @("N3", "ANCHOR3")) {
        if ($s -eq "ANCHOR3") { foreach ($q in $QMULTS) { $rem += 2 * $PROJ_FACTOR * (Get-PhaseCWorstWall 3 $ANCHOR_TOBS 2 $q 2) } }
        else { foreach ($cfg in $STAGE_CONFIGS[$s]) { foreach ($q in $QMULTS) { $rem += $STAGE_SEEDS[$s].Count * 6 * $PROJ_FACTOR * (Get-PhaseCWorstWall $STAGE_N1[$s] $cfg[0] $cfg[1] $q 1) } } }
    }
    $lines = @("INTERIM LOOK after N2 (integrity, budget and budget projection only; protocol section 7)",
        "  cells run: $($cs.Count); gated: $(@($cs | Where-Object { $_.gated }).Count); all gates passed: $(@($cs | Where-Object { $_.E1 -and $_.E2 -and $_.E3 -eq $true -and $_.E4 -ne $false }).Count -eq $cs.Count)",
        "  load-outlier redos: $(@($cs | Where-Object { $_.redone }).Count); env stops so far: $(@($st.env_stops).Count)",
        "  budget used: $([math]::Round((Get-UsedMin $st),1)) of $BUDGET_MIN min; worst-case projection N3 + ANCHOR3: $([math]::Round($rem/60,1)) min")
    $lines | Out-File -Encoding utf8 (Join-Path $resultsDir "interim_look.txt")
    foreach ($l in $lines) { Write-RunLog $l }
}

# ---------------------------------------------------------------- calibration (protocol section 9 step 4)
# Calibration runs only on the independently reviewed harness (review C1): the
# committed harness review record names exactly one "Approved commit", that
# commit is an ancestor of HEAD, and nothing under the T2 directory changed
# between it and HEAD except the record itself and calibration/ (S2, as
# make_freeze_manifest.py --prerun-write applies it).
# Returns the approved SHA; refuses (throws) otherwise.
function Get-ApprovedHarness {
    $rel = "$T2REL/reviews/INDEPENDENT_HARNESS_REVIEW_T2.md"
    $p = Join-Path $repoRoot $rel
    if (-not (Test-Path $p)) { throw "calibration refused: $rel (the harness review record) does not exist" }
    Push-Location $repoRoot
    try {
        & git ls-files --error-unmatch -- $rel 2>&1 | Out-Null; $tracked = ($LASTEXITCODE -eq 0)
        & git diff --quiet HEAD -- $rel; $clean = ($LASTEXITCODE -eq 0)
        if (-not $tracked -or -not $clean) { throw "calibration refused: $rel must be committed and unmodified" }
        $m = @([regex]::Matches((Get-Content -Raw $p), '(?m)^Approved commit:\s*`?([0-9a-f]{40})`?\s*$'))
        if ($m.Count -ne 1) { throw "calibration refused: $rel must contain exactly one line 'Approved commit: <40-hex SHA>' (found $($m.Count))" }
        $sha = $m[0].Groups[1].Value
        & git cat-file -e "$sha^{commit}" 2>&1 | Out-Null
        if ($LASTEXITCODE -ne 0) { throw "calibration refused: approved commit $sha not found" }
        & git merge-base --is-ancestor $sha HEAD
        if ($LASTEXITCODE -ne 0) { throw "calibration refused: approved commit $sha is not an ancestor of HEAD" }
        $changed = @(& git diff --name-only $sha HEAD -- $T2REL | Where-Object { $_ -and $_ -ne $rel -and $_ -notlike "$T2REL/calibration/*" })
        # S2: only calibration/ and the record itself may change after the approved commit.
        if ($changed.Count -gt 0) { throw "calibration refused: changed under $T2REL since the approved commit $sha (re-review first): $($changed -join ', ')" }
        return $sha
    } finally { Pop-Location }
}
# The calibration record directory (a -ResultsDir test run writes it under that directory).
function Get-CalRecordDir { if ($ResultsDir) { return (Join-Path $resultsDir "calibration_record") } return (Join-Path $here "calibration") }
# Re-check nit 2: a REFERENCE_BASELINE.json from an earlier calibration (for
# example on an earlier approved commit) must never survive a new calibration.
# Refused at start-up, before any job; to recalibrate, remove the old record
# (git rm calibration/...) and commit, so the replacement is visible in history.
function Assert-NoStaleBaseline {
    $b = Join-Path (Get-CalRecordDir) "REFERENCE_BASELINE.json"
    if (Test-Path $b) {
        $old = try { (Get-Content -Raw $b | ConvertFrom-Json).approved_commit } catch { "?" }
        throw "calibration refused: $b already exists (approved commit $old). Remove the old calibration record (git rm) and commit before recalibrating; a baseline is never kept or overwritten silently."
    }
}
function Invoke-CalibrationRun($st) {
    Invoke-P0 "CAL" $st
    foreach ($c in $CAL_CELLS) {
        $key = "CAL|$($c[1])|$($c[2])|$($c[0])"
        if (-not $st.seedmaps.ContainsKey($key)) { $st.seedmaps[$key] = Get-SeedMap "CAL" $c[1] $c[2] @($c[0]) @() $QSCALE $st; Save-State $st }
    }
    $jobs = @(Get-CalibrationJobs)
    foreach ($j in $jobs) { $script:jobIndex[$j.id] = $j }
    foreach ($j in $jobs) {
        Invoke-Cell $j $st
        Invoke-PendingOutliers "CAL" $st
        if (-not $st.cells[$j.id].gated) { Invoke-GroupGates $j.group $st }
    }
    $refs = @($jobs | ForEach-Object { N $st.cells[$_.id].ref_first } | Sort-Object)
    $med = if ($refs.Count % 2) { $refs[($refs.Count - 1) / 2] } else { ($refs[$refs.Count / 2 - 1] + $refs[$refs.Count / 2]) / 2 }
    # The calibration record (protocol section 9): the baseline and the summary
    # files; per-job logs stay local (gitignored). A -ResultsDir test run writes
    # its record under that directory instead.
    $calDir = Get-CalRecordDir
    $out = Join-Path $calDir "REFERENCE_BASELINE.json"
    # Checked at start-up too (Assert-NoStaleBaseline); never keep an old baseline silently.
    if (Test-Path $out) { throw "calibration: $out appeared during the run; refusing to overwrite or keep it (median of this run: $med s)" }
    New-Item -ItemType Directory -Force $calDir | Out-Null
    [ordered]@{ median_ref_s = $med; n_jobs = $refs.Count; ref_s = $refs; seeds = @($CAL_SEEDS); n_eval = $REF_NEVAL; harness_head = $st.run_head; approved_commit = $st.approved_commit; note = "protocol section 5 item 3 baseline: median reference-probe time over the calibration jobs (first attempts)" } |
        ConvertTo-Json -Depth 4 | Out-File -Encoding ascii $out
    foreach ($f in @("runs.csv", "gates.csv", "load.csv", "run_log.txt")) {
        $src = Join-Path $resultsDir $f
        if (Test-Path $src) { Copy-Item $src (Join-Path $calDir ("calibration_" + $f)) }
    }
    Write-RunLog "calibration: wrote $out (median reference probe $med s over $($refs.Count) jobs) and the calibration_* record in $calDir"
}

# ================================================================ main
$script:jobIndex = @{}
if ($TestHooks) { . (Resolve-Path $TestHooks).Path }

if ($DryRun) {
    Write-Host "T2 plan (protocol FROZEN v0.2). Budget $BUDGET_MIN min; DGP caps $MAXITERS iterations x $MAXTIME min; anchor caps $($ANCHOR_MAXITERS[3]) (n1=3) / $($ANCHOR_MAXITERS[4]) (n1=4)."
    $tot = 0.0
    foreach ($s in $STAGE_ORDER) {
        $n = 0; $p = 0.0
        if ($s -like "ANCHOR*") { foreach ($q in $QMULTS) { $n++; $p += 2 * $PROJ_FACTOR * (Get-PhaseCWorstWall $STAGE_N1[$s] $ANCHOR_TOBS 2 $q 2) } }
        else { foreach ($cfg in $STAGE_CONFIGS[$s]) { foreach ($sd in $STAGE_SEEDS[$s]) { foreach ($q in $QMULTS) { $n++; $p += 6 * $PROJ_FACTOR * (Get-PhaseCWorstWall $STAGE_N1[$s] $cfg[0] $cfg[1] $q 1) } } } }
        if ($s -eq "N2" -or $s -eq "N3" -or $s -eq "ANCHOR3") { $tot += $p }
        Write-Host ("  {0,-8} n1={1} cells={2,3} timeout={3,5} s worst-case projection {4,6:N1} min" -f $s, $STAGE_N1[$s], $n, $TIMEOUT_SEC[$s], ($p / 60))
    }
    $pp = Get-N4Projection
    Write-Host ("  N2+N3+ANCHOR3 worst-case projection {0:N1} min; N4 rule projections: N4 {1:N1} min (job {2:N1} s), ANCHOR4 {3:N1} min (largest job {4:N1} s)" -f ($tot / 60), ($pp.n4_s / 60), $pp.n4_job_s, ($pp.a4_s / 60), $pp.a4_job_max_s)
    $sum = ($A4_PHASEC_WALL.Values | Measure-Object -Sum).Sum
    Write-Host "  Phase C n1=4 anchor walls from summary.csv: $(($QMULTS | ForEach-Object { Get-PhaseCWorstWall 4 500 2 $_ 2 }) -join ', ') (frozen constants sum $sum s)"
    exit 0
}

New-Item -ItemType Directory -Force $resultsDir, $logDir, $genDir | Out-Null
# Frozen-constant cross-check against the freeze-covered Phase C summary.
foreach ($q in $QMULTS) {
    $pc = Get-PhaseCWorstWall 4 500 2 $q 2
    if ($null -eq $pc -or [math]::Abs($pc - $A4_PHASEC_WALL[$q.ToString($inv)]) -gt 0.01) { throw "Phase C n1=4 anchor wall for q$q ($pc) does not match the frozen constant" }
}
$st = Get-State
if ($st.mode -ne $mode) { throw "results directory $resultsDir holds a '$($st.mode)' run; this is '$mode'" }

if ($IntegrityRerun) {
    if (-not $st.stopped -or $st.stop_kind -ne "integrity") { throw "-IntegrityRerun applies only after an integrity stop (state: stopped=$($st.stopped) kind=$($st.stop_kind))" }
    if (-not $Reason) { throw "-IntegrityRerun requires -Reason" }
    # Re-check R1: only the stage the stop recorded as affected (section 7: "the affected stage is rerun in full").
    if (-not $st.integrity_stage) { throw "-IntegrityRerun refused: the integrity stop recorded no affected stage" }
    if ($IntegrityRerun -ne $st.integrity_stage) { throw "-IntegrityRerun refused: the integrity stop recorded stage $($st.integrity_stage) as affected; section 7 reruns the affected stage in full, not a chosen one (got $IntegrityRerun)" }
}
if ($IntegrityRerun -and $mode -eq "calibration") {
    # Re-check nit 3: recovery for an interrupted or failed calibration. The
    # calibration restarts from its first job under a new run index (failed
    # outputs kept); the baseline uses only the new run's first attempts.
    $st.calibration_restarts = @(@($st.calibration_restarts | Where-Object { $_ }) + @{ time = (Get-Date).ToString('s'); reason = $Reason; stop_reason = $st.stop_reason; old_run_index = $st.run_index })
    Move-Item $stopFile (Join-Path $resultsDir "STOP_integrity_$($st.run_index).txt")
    $st.run_index = [int]$st.run_index + 1
    $st.stopped = $false; $st.stop_kind = $null; $st.stop_reason = $null; $st.integrity_stage = $null; $st.run_head = $null; $st.job_in_progress = $null
    Save-State $st
    Write-RunLog "CALIBRATION RESTART (run index $($st.run_index)): $Reason. Failed outputs kept (run index $($st.run_index - 1)). Calibration is never study evidence (section 9 step 4)."
} elseif ($IntegrityRerun) {
    if ($STAGE_ORDER -notcontains $IntegrityRerun) { throw "unknown stage $IntegrityRerun" }
    if ([int]$st.integrity_failures -ge 1) { Stop-Study $st "integrity-limit" "second integrity failure: the study stops and the protocol needs a revision (protocol section 7)" }
    $st.integrity_failures = [int]$st.integrity_failures + 1
    $st.integrity_reruns = @(@($st.integrity_reruns) + @{ time = (Get-Date).ToString('s'); stage = $IntegrityRerun; reason = $Reason; stop_reason = $st.stop_reason; old_run_index = $st.run_index })
    Move-Item $stopFile (Join-Path $resultsDir "STOP_integrity_$($st.run_index).txt")
    $st.run_index = [int]$st.run_index + 1
    $st.stopped = $false; $st.stop_kind = $null; $st.stop_reason = $null; $st.integrity_stage = $null; $st.run_head = $null; $st.job_in_progress = $null
    $st.stages_done = @($st.stages_done | Where-Object { $STAGE_ORDER.IndexOf($_) -lt $STAGE_ORDER.IndexOf($IntegrityRerun) })
    Save-State $st
    Write-RunLog "INTEGRITY RERUN of stage $IntegrityRerun (run index $($st.run_index)): $Reason. Failed outputs kept (run index $($st.run_index - 1)). The logged N4 decision, if any, stands (S4)."
}
if ($st.stopped) { Write-RunLog "study already halted ($($st.stop_kind)): $($st.stop_reason)"; exit 2 }
Assert-NoInterruptedJob $st
if ($st.env_stop) { Write-RunLog "resuming after the environmental stop of $($st.env_stop.started) (mandatory resumption)" }

if ($mode -eq "calibration") {
    Assert-NoStaleBaseline
    $st.approved_commit = Get-ApprovedHarness
    Save-State $st
    Write-RunLog "calibration on the approved harness commit $($st.approved_commit)"
    Invoke-CalibrationRun $st; Write-RunLog "calibration run finished"; exit 0
}

$stages = if ($mode -eq "smoke") { @($SmokeStages -split ',' | ForEach-Object { $_.Trim() }) } else { $STAGE_ORDER }
foreach ($s in $STAGE_ORDER) {
    if ($stages -notcontains $s -and $s -ne "N4" -and $s -ne "ANCHOR4") { continue }
    if ($s -eq "N4" -or $s -eq "ANCHOR4") {
        # The decision is taken immediately after ANCHOR3's last job, or as the first action on resume.
        if (@($st.stages_done) -contains "ANCHOR3") { Invoke-N4Decision $st }
        if (-not $st.n4_decision) { continue }
        if (-not $st.n4_decision.included) { continue }
        if ($mode -eq "smoke" -and $stages -notcontains $s) { continue }
    }
    Invoke-Stage $s $st
}
Write-RunLog "run finished: stages done = $(@($st.stages_done) -join ','); N4 $(if ($st.n4_decision) { if ($st.n4_decision.included) { 'included' } else { 'EXCLUDED' } } else { 'not decided' }); budget used $([math]::Round((Get-UsedMin $st),1)) min. Next: python -B analyze_t2.py"
exit 0
