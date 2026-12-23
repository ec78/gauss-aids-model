<#
.SYNOPSIS
  TVP-AIDS boundary-inference Phase B1 driver (bounded conditional
  parametric-bootstrap feasibility pilot). See PROTOCOL.md.
.DESCRIPTION
  Strictly sequential, one GAUSS process at a time. Preflight: frozen
  hashes (FREEZE.sha256), reused Q0/Phase C files unchanged against their
  own freezes, frozen Q0/D0/P6/B0 evidence and shipped files unchanged
  since the B0 commit, clean recorded HEAD (only results\ may differ),
  strict sslib pin, Stage 6 30/30, P5 12/12, b1_gates.e PASS, analyzer
  fixtures pass. Then, inside the 45-minute budget: the observed job, the
  analyzer's observed-stage stop check (start gaps, LR sign, floor
  sensitivity), 7 global then 7 gamma replicate jobs (analyzer check after
  each), the replay job and the final analysis. Every job waits for no
  other GAUSS computation and >= 1 GB free memory; the tgauss working set
  is capped at 6 GB; a job's outer timeout is min(its frozen timeout,
  remaining budget). Tagged GAUSS rows are extracted into results\*.csv.
  -DryRun prints the plan. -Freeze writes FREEZE.sha256 and prints the
  freeze hash. -Smoke runs the reserve data seed 1101 with seeds_smoke.csv
  (one replicate per hypothesis) into -ResultsDir outside the repository
  (pre-freeze harness check, not study evidence). -Resume continues after
  one documented host-memory kill (a second one ends the study).
#>
param(
    [switch]$DryRun,
    [switch]$Freeze,
    [switch]$Smoke,
    [switch]$Resume,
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
$stateFile = Join-Path $resultsDir "run_state.json"
$runLog = Join-Path $resultsDir "run_log.txt"
$Q0_DIR = Join-Path $here "..\tvp_q_identification"
$PHASEC_DIR = Join-Path $here "..\tvp_conv_study"

# ---------------------------------------------------------------- frozen design
$DATA_SEED = if ($Smoke) { 1101 } else { 1001 }
$SEED_FILE = if ($Smoke) { "seeds_smoke.csv" } else { "seeds.csv" }
$CAP_ITERS = 500                 # CMLMT iterations per start (Q0 stage A)
$CAP_TIME = 2                    # CMLMT minutes per start (rc 11 when it binds)
$BUDGET_MIN = 45.0               # measurement wall clock, observed job to final analysis
$MAX_OPT_FITS = 69
$FITS_PER_REP = @{ 1 = 3; 2 = 6 }
$TO_OBS = 900; $TO_REP = 900; $TO_REPLAY = 600   # outer job timeouts (s)
$MIN_FREE_GB = 1.0
$MEM_WAIT_SEC = 600
$PEAK_WS_CAP_MB = 6144
$B0_COMMIT = "50c9b63"
$FROZEN_FILES = @("PROTOCOL.md", "seeds.csv", "b1_lib.src", "b1_includes.inc", "b1_cell.inc", "b1_gates.e",
    "b1_obs.template.e", "b1_rep.template.e", "b1_replay.template.e", "run_b1.ps1", "analyze_b1.py", "test_analyze_b1.py")
$Q0_REUSED = @("q0_data.inc", "q0_design.inc")
$PHASEC_REUSED = @("conv_lib.src")
# Frozen evidence and shipped surface that must be byte-identical to the B0 commit.
$UNCHANGED_PATHS = @("dev/experiments/tvp_q_identification", "dev/experiments/tvp_reliability_diagnostics",
    "dev/experiments/tvp_p6_scale", "dev/experiments/tvp_boundary_inference_b0", "dev/experiments/tvp_conv_study",
    "dev/experiments/tvp_diagnostics_public_d5", "src", "docs", "examples", "tests", "scripts", "package.json", "sslib.pin.json")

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
if ($Smoke -and (-not $ResultsDir -or ([System.IO.Path]::GetFullPath($ResultsDir)).StartsWith($repoRoot))) {
    throw "-Smoke requires -ResultsDir outside the repository"
}

$seedRows = @(Import-Csv (Join-Path $here $SEED_FILE))
$plannedFits = 3 + 3
foreach ($s in $seedRows) { $plannedFits += $FITS_PER_REP[[int]$s.hyp] }
if ($plannedFits -gt $MAX_OPT_FITS) { throw "plan has $plannedFits optimized fits > $MAX_OPT_FITS" }

if ($DryRun) {
    Write-Host "B1 plan: data seed $DATA_SEED, caps $CAP_ITERS iters x $CAP_TIME min, budget $BUDGET_MIN min, planned optimized fits $plannedFits (ceiling $MAX_OPT_FITS)"
    Write-Host "  obs job: global-null eval (1e-12, 1e-10), gamma-null arm 3 starts, unrestricted arm 3 starts, floor evals, smoother"
    foreach ($s in $seedRows) { Write-Host ("  rep hyp {0} ({1}) b {2}: state seed {3}, obs seed {4}, {5} fits" -f $s.hyp, $s.hyp_name, $s.b, $s.state_seed, $s.obs_seed, $FITS_PER_REP[[int]$s.hyp]) }
    Write-Host "  replay job, final analysis"
    exit 0
}

foreach ($d in @($resultsDir, $logDir, $genDir, $workDir)) { if (-not (Test-Path $d)) { New-Item -ItemType Directory -Force $d | Out-Null } }

function Write-RunLog([string]$msg) {
    $line = "$((Get-Date).ToString('s')) $msg"
    Write-Host $line
    $line | Out-File -Encoding utf8 -Append $runLog
}
function Get-State {
    if (Test-Path $stateFile) {
        $s = Get-Content -Raw $stateFile | ConvertFrom-Json
        $h = @{}
        foreach ($p in $s.PSObject.Properties) { $h[$p.Name] = $p.Value }
        $h.jobs_done = @($h.jobs_done)
        return $h
    }
    return @{ jobs_done = @(); stopped = $false; restarts = 0 }
}
function Save-State($st) { ($st | ConvertTo-Json -Depth 5) | Out-File -Encoding utf8 $stateFile }
function Get-ElapsedMin($st) {
    if (-not $st.budget_start) { return 0.0 }
    return ((Get-Date) - [datetime]::Parse($st.budget_start, $inv)).TotalMinutes
}
# Native commands run with EAP Continue: PowerShell 5.1 turns their stderr into terminating errors under Stop.
function Invoke-Native([scriptblock]$cmd) {
    $old = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try { $out = & $cmd 2>&1 | ForEach-Object { "$_" } } finally { $ErrorActionPreference = $old }
    return [pscustomobject]@{ code = $LASTEXITCODE; text = ($out -join "`n") }
}
function Invoke-Analyzer([string[]]$argList) {
    return Invoke-Native { & $PythonExe -I (Join-Path $here "analyze_b1.py") --results $resultsDir @argList }
}
function Stop-Study($st, [string]$reason) {
    $st.stopped = $true
    $st.stop_reason = $reason
    Save-State $st
    Write-RunLog "STUDY HALTED: $reason"
    $reason | Out-File -Encoding utf8 (Join-Path $resultsDir "STOP.txt")
    if ($st.budget_start) {
        $a = Invoke-Analyzer @("--mode", "final", "--stop-reason", $reason)
        Write-RunLog "final analysis (partial): $($a.text)"
    }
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

# Run one tgauss job under an outer timeout and a working-set cap.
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
function Get-Tag([string]$text, [string]$tag) {
    $m = [regex]::Match($text, "(?m)^$tag[ \t]+(\S+)")
    if ($m.Success) { return $m.Groups[1].Value } else { return "" }
}
function Test-GaussError([string]$text) { return [regex]::IsMatch($text, '(?i)\bG\d{4}\b|error G|Undefined symbol') }

# Append every "TAG v1 v2 ..." row of $text to $csv.
function Export-Rows([string]$text, [string]$tag, [string]$csv, [string]$header) {
    $p = Join-Path $resultsDir $csv
    if (-not (Test-Path $p)) { $header | Out-File -Encoding ascii $p }
    $rows = foreach ($m in [regex]::Matches($text, "(?m)^$tag[ \t]+(.+?)\s*$")) { ($m.Groups[1].Value.Trim() -split '\s+') -join "," }
    if ($rows) { $rows | Out-File -Encoding ascii -Append $p }
}
$QCOLS = (1..7 | ForEach-Object { "q$_" }) -join ","
$ACOLS = (1..7 | ForEach-Object { "a1_$_" }) -join ","
function Export-AllRows([string]$text) {
    Export-Rows $text "B1_FITSTART" "fitstarts.csv" "hyp,b,arm,start,qmult"
    Export-Rows $text "B1_FIT" "fits.csv" "hyp,b,arm,start,qmult,rc,iters,fct,llfit,valid,nfree,minfreeq,maxfixdiff,sec"
    Export-Rows $text "B1_Q" "fitq.csv" "hyp,b,arm,start,$QCOLS"
    Export-Rows $text "B1_EVAL" "evals.csv" "hyp,b,floorexp,ll"
    Export-Rows $text "B1_FLOOR" "floor.csv" "hyp,ll12,ll10,bestidx"
    Export-Rows $text "B1_INIT" "init.csv" "hyp,bestidx,llsmooth,rtsdiff,$ACOLS"
    Export-Rows $text "B1_NULLQ" "nullq.csv" "hyp,$QCOLS"
    Export-Rows $text "B1_SIM" "sims.csv" "hyp,b,sseed,oseed,sumy,sumabsy,sumstates"
    Export-Rows $text "B1_REPLAY" "replay.csv" "hyp,b,maxdiff"
    Export-Rows $text "B1_CONFIG" "config.csv" "n1,tobs,seed,harm,qscale,qsc,fl12,fl10,capiters,captime"
}

$jobsHeader = "job_id,kind,hyp,b,started,wall_s,outer_timeout_s,timed_out,budget_killed,mem_killed,peak_ws_mb,free_gb,gauss_error,done,log"
function Invoke-Job([string]$id, [string]$kind, [int]$hyp, [int]$b, [string]$src, [int]$timeout, [string]$doneTag, $st) {
    $remain = [int][math]::Floor(($BUDGET_MIN - (Get-ElapsedMin $st)) * 60)
    if ($remain -le 0) { Stop-Study $st "45-minute budget exhausted before $id" }
    $free = Wait-JobGate $st $id
    $remain = [int][math]::Floor(($BUDGET_MIN - (Get-ElapsedMin $st)) * 60)
    if ($remain -le 0) { Stop-Study $st "45-minute budget exhausted before $id" }
    $to = [math]::Min($timeout, $remain)
    $genPath = Join-Path $genDir "$id.e"
    [System.IO.File]::WriteAllText($genPath, $src)
    $r = Invoke-GaussJob $genPath $here $to
    $budgetKill = $r.timedOut -and ($to -lt $timeout)
    $pin = (Get-Content -Raw (Join-Path $repoRoot 'sslib.pin.json') | ConvertFrom-Json).pinnedCommit
    $logRel = "logs/$id.log"
    ("# job=$id head=$($st.freeze_head) outer_timeout_s=$to timed_out=$($r.timedOut) budget_killed=$budgetKill mem_killed=$($r.memKill) peak_ws_mb=$($r.peakMB) wall_s=$($r.wall) sslib_pin=$pin started=$($r.started)`n" + $r.text) |
        Out-File -Encoding utf8 (Join-Path $resultsDir $logRel)
    $done = $r.text -match "(?m)^$doneTag"
    $gerr = (Test-GaussError $r.text) -or (-not $done -and -not $r.timedOut -and -not $r.memKill)
    # Rows are extracted for every job, including killed ones (fit starts already printed count).
    Export-AllRows $r.text
    $p = Join-Path $resultsDir "jobs.csv"
    if (-not (Test-Path $p)) { $jobsHeader | Out-File -Encoding ascii $p }
    (@($id, $kind, $hyp, $b, $r.started, $r.wall.ToString($inv), $to, $r.timedOut, $budgetKill, $r.memKill, $r.peakMB, $free.ToString($inv), $gerr, $done, $logRel) -join ",") | Out-File -Encoding ascii -Append $p
    $st.jobs_done = @($st.jobs_done) + $id
    Save-State $st
    Write-RunLog "$id wall=$($r.wall)s peak=$($r.peakMB)MB free@start=${free}GB done=$done gerr=$gerr timeout=$($r.timedOut) budgetkill=$budgetKill memkill=$($r.memKill) elapsed=$([math]::Round((Get-ElapsedMin $st),2))min"
    if ($budgetKill) { Stop-Study $st "45-minute budget reached during $id" }
    if ($r.memKill) { Stop-Study $st "memory cap ($PEAK_WS_CAP_MB MB) exceeded in $id" }
    return $r
}
function Expand-Common([string]$tmpl) {
    return $tmpl -replace '__DATASEED__', $DATA_SEED -replace '__CAPITERS__', $CAP_ITERS -replace '__CAPTIME__', $CAP_TIME `
        -replace '__WORK__', (($workDir -replace '\\', '/'))
}

# ---------------------------------------------------------------- preflight
function Invoke-Preflight($st) {
    Write-RunLog "preflight start"
    $manifest = Get-Content (Join-Path $here "FREEZE.sha256")
    foreach ($f in $FROZEN_FILES) {
        $line = $manifest | Where-Object { $_ -match "^([0-9a-f]{64})\s+$([regex]::Escape($f))$" }
        if (-not $line) { Stop-Study $st "preflight: $f missing from FREEZE.sha256" }
        if ((Get-NormHash (Join-Path $here $f)) -ne ($line -split '\s+')[0]) { Stop-Study $st "preflight: frozen file $f changed" }
    }
    foreach ($pair in @(@($Q0_DIR, $Q0_REUSED), @($PHASEC_DIR, $PHASEC_REUSED))) {
        $m = Get-Content (Join-Path $pair[0] "FREEZE.sha256")
        foreach ($f in $pair[1]) {
            $line = $m | Where-Object { $_ -match "\s$([regex]::Escape($f))$" }
            if (-not $line -or ($line -split '\s+')[0] -ne (Get-NormHash (Join-Path $pair[0] $f))) { Stop-Study $st "preflight: reused file $f differs from its study's frozen hash" }
        }
    }
    Push-Location $repoRoot
    try {
        $head = (& git rev-parse HEAD).Trim()
        $rel = if ($resultsDir.StartsWith($repoRoot)) { ($resultsDir.Substring($repoRoot.Length + 1) -replace '\\', '/') + '/' } else { "::outside::" }
        $dirty = @(& git status --porcelain --untracked-files=all | Where-Object { -not $_.Substring(3).StartsWith($rel) })
        $gd = Invoke-Native { & git diff --quiet $B0_COMMIT HEAD -- @UNCHANGED_PATHS }
        $evidenceChanged = $gd.code -ne 0
    } finally { Pop-Location }
    if ($evidenceChanged) { Stop-Study $st "preflight: frozen evidence or shipped files differ from B0 commit $B0_COMMIT" }
    if (-not $st.freeze_head) { $st.freeze_head = $head; Save-State $st }
    if ($head -ne $st.freeze_head) { Stop-Study $st "preflight: HEAD $head differs from recorded $($st.freeze_head)" }
    if (-not $Smoke -and $dirty.Count -gt 0) { Stop-Study $st "preflight: working tree not clean outside results/: $($dirty -join '; ')" }
    [void](Wait-JobGate $st "preflight")
    $pv = Invoke-Native { & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $repoRoot "scripts\verify_sslib_pin.ps1") -Strict }
    $pv.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_sslib_pin.log")
    if ($pv.code -ne 0) { Stop-Study $st "preflight: verify_sslib_pin.ps1 -Strict failed" }
    $fx = Invoke-Native { & $PythonExe -I (Join-Path $here "test_analyze_b1.py") }
    $fx.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_analyzer_fixtures.log")
    if ($fx.code -ne 0 -or $fx.text -notmatch "ALL \d+ CHECKS PASSED") { Stop-Study $st "preflight: analyzer fixtures failed" }
    $tests = Join-Path $repoRoot "tests"
    foreach ($t in @(@("quaidstvpfit_test.e", 30), @("quaidstvp_loglik_xcheck_test.e", 12))) {
        $r = Invoke-GaussJob $t[0] $tests 900
        $r.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_$($t[0]).log")
        if ($r.timedOut -or $r.text -notmatch "ALL $($t[1]) CHECKS PASSED") { Stop-Study $st "preflight: $($t[0]) did not report ALL $($t[1]) CHECKS PASSED" }
    }
    $r = Invoke-GaussJob "b1_gates.e" $here 900
    $r.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_b1_gates.log")
    $ok = (Get-Tag $r.text "B1G_PASS") -ne "" -and [double]::Parse((Get-Tag $r.text "B1G_PASS"), $inv) -eq 1
    if ($r.timedOut -or -not $ok -or (Test-GaussError $r.text)) { Stop-Study $st "preflight: b1_gates.e failed" }
    $gl = foreach ($m in [regex]::Matches($r.text, "(?m)^(B1G_[A-Z0-9_]+)[ \t]+(.+?)\s*$")) { "$($m.Groups[1].Value)," + (($m.Groups[2].Value.Trim() -split '\s+') -join ";") }
    (@("gate,values") + $gl) | Out-File -Encoding ascii (Join-Path $resultsDir "gates.csv")
    Remove-Item -ErrorAction SilentlyContinue (Join-Path $here "b1gatey.fmt")
    Write-RunLog "preflight PASS (HEAD $head, frozen hashes, reused Q0/Phase C files, evidence unchanged since $B0_COMMIT, no other GAUSS, pin strict, analyzer fixtures, Stage6 30/30, P5 12/12, b1_gates G1-G6)"
}

# ---------------------------------------------------------------- main
$st = Get-State
if ($st.stopped) { Write-Host "study already stopped: $($st.stop_reason)"; exit 2 }
if (@($st.jobs_done).Count -gt 0 -or $st.budget_start) {
    if (-not $Resume) { throw "results already contain a started run; use -Resume only after a documented host-memory kill" }
    if ([int]$st.restarts -ge 1) { Stop-Study $st "second host-memory kill after one documented restart" }
    $st.restarts = [int]$st.restarts + 1
    Save-State $st
    Write-RunLog "RESUME after documented host kill (restart $($st.restarts)); budget clock unchanged from $($st.budget_start)"
}
Invoke-Preflight $st
if (-not $st.budget_start) { $st.budget_start = (Get-Date).ToString('o', $inv); Save-State $st }
Write-RunLog "measurement start: data seed $DATA_SEED, seed table $SEED_FILE, planned optimized fits $plannedFits, budget $BUDGET_MIN min from $($st.budget_start)"

if (-not (@($st.jobs_done) -contains "obs")) {
    $src = Expand-Common (Get-Content -Raw (Join-Path $here "b1_obs.template.e"))
    [void](Invoke-Job "obs" "obs" 0 0 $src $TO_OBS "B1_OBS_DONE" $st)
}
$a = Invoke-Analyzer @("--mode", "check", "--stage", "obs")
Write-RunLog "analyzer obs: $($a.text)"
if ($a.code -ne 0) { Stop-Study $st "analyzer (observed stage): $($a.text)" }

$repTmpl = Get-Content -Raw (Join-Path $here "b1_rep.template.e")
foreach ($s in $seedRows) {
    $id = "rep-h$($s.hyp)-b$($s.b)"
    if (@($st.jobs_done) -contains $id) { continue }
    $nStarted = @(Import-Csv (Join-Path $resultsDir "fitstarts.csv")).Count
    if ($nStarted + $FITS_PER_REP[[int]$s.hyp] -gt $MAX_OPT_FITS) { Stop-Study $st "optimized-fit ceiling: $nStarted started + $($FITS_PER_REP[[int]$s.hyp]) > $MAX_OPT_FITS" }
    $src = (Expand-Common $repTmpl) -replace '__HYP__', $s.hyp -replace '__B__', $s.b -replace '__SSEED__', $s.state_seed -replace '__OSEED__', $s.obs_seed
    [void](Invoke-Job $id "rep" ([int]$s.hyp) ([int]$s.b) $src $TO_REP "B1_REP_DONE" $st)
    $a = Invoke-Analyzer @("--mode", "check", "--stage", "rep")
    Write-RunLog "analyzer ${id}: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "analyzer after ${id}: $($a.text)" }
}

$sims = @(Import-Csv (Join-Path $resultsDir "sims.csv"))
$lst = ($sims | ForEach-Object {
        $k = $_.hyp; $bb = $_.b
        $sr = $seedRows | Where-Object { [int]$_.hyp -eq [int][double]::Parse($k, $inv) -and [int]$_.b -eq [int][double]::Parse($bb, $inv) }
        "($($sr.hyp)~$($sr.b)~$($sr.state_seed)~$($sr.obs_seed))"
    }) -join "|"
$src = (Expand-Common (Get-Content -Raw (Join-Path $here "b1_replay.template.e"))) -replace '__LIST__', $lst
[void](Invoke-Job "replay" "replay" 0 0 $src $TO_REPLAY "B1_REPLAY_DONE" $st)
$a = Invoke-Analyzer @("--mode", "check", "--stage", "replay")
Write-RunLog "analyzer replay: $($a.text)"
if ($a.code -ne 0) { Stop-Study $st "analyzer (replay): $($a.text)" }

$a = Invoke-Analyzer @("--mode", "final")
Write-RunLog "final analysis: $($a.text); elapsed $([math]::Round((Get-ElapsedMin $st),2)) min"
$st.completed = $true
Save-State $st
exit 0
