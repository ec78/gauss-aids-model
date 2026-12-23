<#
.SYNOPSIS
  TVP-AIDS boundary-inference Phase B2 driver (calibration/size study, plan
  B, M = 1). See PROTOCOL.md.
.DESCRIPTION
  One stage per invocation: -Stage S0 | S1 | S2 | K. Strictly sequential,
  one GAUSS process at a time, one replicate (or one K arm) per GAUSS job.
  Every session runs the preflight: frozen hashes (FREEZE.sha256), reused
  Q0/Phase C/B1 files unchanged against their own freezes, seeds.csv equal
  to a fresh `b2_budget.py --plan B --write-seeds`, every path changed
  since the B2 design commit inside the B2 directory or PROJECT_STATUS.md,
  clean tree outside results\, strict sslib pin, analyzer and budget
  fixtures, Stage 6 30/30, P5 12/12 and b2_gates.e (G1-G8).

  Scope locks (refusal to exceed scope): S1, S2 and K refuse to start unless
  AUTHORIZATION.txt in this directory holds the line "AUTHORIZE B2 <stage>"
  and the tree is clean (so the authorization is committed); S1 needs a
  passed S0, S2 and K need a passed S1 checkpoint; a stopped E track
  refuses every E stage; no job id already in jobs.csv is ever rerun (S1
  reuses the S0 reference jobs); a job that could pass the frozen fit
  ceiling (E 6,390, K 18) is refused; the accumulated wall clock (E 360
  min, K 300 min, summed over sessions, job walls plus driver time) bounds
  every job's outer timeout.

  -DryRun prints the plan (and still applies the scope locks). -Freeze
  writes FREEZE.sha256 and prints the freeze hash. -Smoke runs the reserve
  design seed 1101 (slot 9) with seeds_smoke.csv and plan "smoke" into
  -ResultsDir outside the repository (pre-freeze harness check, not study
  evidence; no authorization needed). -Resume continues after one
  documented host-memory kill.
#>
param(
    [ValidateSet("S0", "S1", "S2", "K")][string]$Stage = "S0",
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
$B1_DIR = Join-Path $here "..\tvp_boundary_inference_b1"

# ---------------------------------------------------------------- frozen design (plan B, D1-D10)
$PLAN = if ($Smoke) { "smoke" } else { "B" }
$SEED_FILE = if ($Smoke) { "seeds_smoke.csv" } else { "seeds.csv" }
$E_SLOTS = if ($Smoke) { @(9) } else { @(1, 2, 3, 4) }
$E_DESIGN = if ($Smoke) { @{ 9 = 1101 } } else { @{ 1 = 1001; 2 = 1002; 3 = 1003; 4 = 1004 } }
$R_PER = if ($Smoke) { 3 } else { 100 }
$S1_R = if ($Smoke) { 2 } else { 25 }
$NCRN = if ($Smoke) { 2 } else { 10 }
$NINV = if ($Smoke) { 2 } else { 10 }
$K_SLOT = if ($Smoke) { 9 } else { 1 }
$K_SEED = if ($Smoke) { 1101 } else { 204 }
$K_CELLINC = if ($Smoke) { "b2_cell.inc" } else { "b2_kcell.inc" }
$KR = 1
$E_CAP_ITERS = 500; $E_CAP_TIME = 2         # CMLMT per start (B1)
$K_CAP_ITERS = 2000; $K_CAP_TIME = 15       # D7
$E_FIT_CEIL = if ($Smoke) { 69 } else { 6390 }
$K_FIT_CEIL = 18
$E_WALL_MIN = if ($Smoke) { 60.0 } else { 360.0 }   # D9
$K_WALL_MIN = if ($Smoke) { 60.0 } else { 300.0 }   # D9
$TO_E = 900; $TO_REPLAY = 600; $TO_K = 3300         # outer job timeouts (s)
$MIN_FREE_GB = 1.0
$MEM_WAIT_SEC = 600
$PEAK_WS_CAP_MB = 6144
$DESIGN_COMMIT = "16acfa0"
$FROZEN_FILES = @("PROTOCOL.md", "DESIGN.md", "seeds.csv", "seeds_smoke.csv", "b2_budget.py", "test_b2_budget.py",
    "b2_lib.src", "b2_includes.inc", "b2_cell.inc", "b2_kcell.inc", "b2_head.inc", "b2_gates.e",
    "b2_inve.template.e", "b2_gout.template.e", "b2_mout.template.e", "b2_mwarp.template.e", "b2_crn.template.e",
    "b2_replay.template.e", "b2_kobs.template.e", "b2_karm.template.e", "b2_ksim.template.e",
    "run_b2.ps1", "analyze_b2.py", "test_analyze_b2.py", "test_run_b2_guards.ps1", "verify_b2_freeze.py")
$REUSED = @(@($Q0_DIR, @("q0_data.inc", "q0_design.inc")), @($PHASEC_DIR, @("conv_lib.src")), @($B1_DIR, @("b1_lib.src")))
$ALLOWED_PREFIXES = @("dev/experiments/tvp_boundary_inference_b2/", "PROJECT_STATUS.md")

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

# ---------------------------------------------------------------- scope locks (before anything runs)
function Exit-Refused([string]$msg) { Write-Host "B2_REFUSED $msg"; exit 4 }
if ($Stage -ne "S0" -and -not $Smoke) {
    $authFile = Join-Path $here "AUTHORIZATION.txt"
    $ok = (Test-Path $authFile) -and (@(Get-Content $authFile | Where-Object { $_.Trim() -eq "AUTHORIZE B2 $Stage" }).Count -eq 1)
    if (-not $ok) { Exit-Refused "stage $Stage requires the line 'AUTHORIZE B2 $Stage' in a committed AUTHORIZATION.txt (later explicit owner authorization)" }
}
$prior = if (Test-Path $stateFile) { Get-Content -Raw $stateFile | ConvertFrom-Json } else { $null }
$priorJobs = @()
$jobsCsv = Join-Path $resultsDir "jobs.csv"
if (Test-Path $jobsCsv) { $priorJobs = @(Import-Csv $jobsCsv | ForEach-Object { $_.job_id }) }
$isE = $Stage -ne "K"
if ($prior) {
    if ($isE -and $prior.e_stopped) { Exit-Refused "the E track stopped ($($prior.e_stop_reason)); no further E stage may run" }
    if (-not $isE -and $prior.k_stopped) { Exit-Refused "cell K stopped ($($prior.k_stop_reason))" }
}
$s0Passed = $prior -and $prior.s0_passed
$s1Passed = $prior -and $prior.s1_checkpoint_passed
if ($Stage -eq "S1" -and -not $s0Passed) { Exit-Refused "S1 requires a passed S0" }
if ($Stage -in @("S2", "K") -and -not $s1Passed) { Exit-Refused "$Stage requires a passed S1 checkpoint" }
$stageDone = $prior -and ($prior.stages_done -contains $Stage)
if ($stageDone) { Exit-Refused "stage $Stage already completed in $resultsDir" }

# ---------------------------------------------------------------- job plan
$seedRows = @(Import-Csv (Join-Path $here $SEED_FILE))
$seedIdx = @{}
foreach ($s in $seedRows) { $seedIdx["$($s.cell)-$($s.slot)-$($s.hyp)-$($s.r)"] = $s }
function Get-Seed([string]$cell, [int]$slot, [int]$hyp, [int]$r) {
    $k = "$cell-$slot-$hyp-$r"
    if (-not $seedIdx.ContainsKey($k)) { throw "no frozen seed row for $k" }
    return $seedIdx[$k]
}
function New-Job([string]$id, [string]$jtype, [string]$stg, [int]$cell, [int]$slot, [int]$hyp, [int]$r, [int]$fits, [string]$tmpl, [hashtable]$subs, [int]$timeout, [string[]]$needs) {
    return [pscustomobject]@{ id = $id; jtype = $jtype; stage = $stg; cell = $cell; slot = $slot; hyp = $hyp; r = $r; fits = $fits; tmpl = $tmpl; subs = $subs; timeout = $timeout; needs = $needs }
}
function Get-EJobsFor([string]$stg, [int]$slot, [int]$r, [bool]$withCrn) {
    $ds = $E_DESIGN[$slot]
    $common = @{ "__CELLINC__" = "b2_cell.inc"; "__DATASEED__" = $ds; "__CELL__" = 1; "__SLOT__" = $slot; "__R__" = $r;
        "__CAPITERS__" = $E_CAP_ITERS; "__CAPTIME__" = $E_CAP_TIME }
    $g = Get-Seed "E" $slot 1 $r
    $m = Get-Seed "E" $slot 2 $r
    $crn = [int]($withCrn -and $slot -eq $E_SLOTS[0] -and $r -le $NCRN)
    $fr = [int]($r -le $S1_R)
    $out = @()
    $out += New-Job "gout-s$slot-r$r" "gout" $stg 1 $slot 1 $r 3 "b2_gout.template.e" ($common + @{ "__SSEED__" = $g.outer_state; "__OSEED__" = $g.outer_obs; "__CRN__" = $crn }) $TO_E @()
    $out += New-Job "mout-s$slot-r$r" "mout" $stg 1 $slot 2 $r (6 + 3 * $fr) "b2_mout.template.e" ($common + @{ "__SSEED__" = $m.outer_state; "__OSEED__" = $m.outer_obs; "__FLOORREOPT__" = $fr }) $TO_E @()
    $out += New-Job "mwarp-s$slot-r$r" "mwarp" $stg 1 $slot 2 $r 6 "b2_mwarp.template.e" ($common + @{ "__SSEED__" = $m.boot_state; "__OSEED__" = $m.boot_obs }) $TO_E @("nq_1_${slot}_2_${r}_1", "a1_1_${slot}_2_${r}_1")
    if ($crn) {
        $out += New-Job "gcrn-s$slot-r$r" "gcrn" $stg 1 $slot 1 $r 3 "b2_crn.template.e" ($common + @{ "__HYP__" = 1; "__SSEED__" = $g.outer_state; "__OSEED__" = $g.outer_obs; "__ISEED__" = $g.init_draw }) $TO_E @("a1_1_${slot}_1_${r}_1", "p1_1_${slot}_1_${r}_1")
        $out += New-Job "mcrn-s$slot-r$r" "mcrn" $stg 1 $slot 2 $r 6 "b2_crn.template.e" ($common + @{ "__HYP__" = 2; "__SSEED__" = $m.boot_state; "__OSEED__" = $m.boot_obs; "__ISEED__" = $m.init_draw }) $TO_E @("nq_1_${slot}_2_${r}_1", "a1_1_${slot}_2_${r}_1", "p1_1_${slot}_2_${r}_1")
    }
    return $out
}
function Get-StageJobs([string]$stg) {
    $jobs = @()
    if ($stg -eq "S0") {
        $slot = $E_SLOTS[0]
        $lst = @()
        foreach ($h in 1, 2) { foreach ($r in 1..$NINV) { $s = Get-Seed "E" $slot $h $r; $lst += "($h~$r~$($s.outer_state)~$($s.outer_obs)~$($s.init_draw))" } }
        $jobs += New-Job "inve-s$slot" "inve" "S0" 1 $slot 0 0 0 "b2_inve.template.e" @{ "__CELLINC__" = "b2_cell.inc"; "__DATASEED__" = $E_DESIGN[$slot]; "__CELL__" = 1; "__SLOT__" = $slot; "__LIST__" = ($lst -join "|") } $TO_E @()
        foreach ($r in 1..$NCRN) { $jobs += Get-EJobsFor "S0" $slot $r $true }
    } elseif ($stg -in @("S1", "S2")) {
        $rr = if ($stg -eq "S1") { 1..$S1_R } else { ($S1_R + 1)..$R_PER }
        foreach ($slot in $E_SLOTS) { foreach ($r in $rr) { $jobs += Get-EJobsFor $stg $slot $r $true | Where-Object { $_.jtype -in @("gout", "mout", "mwarp") } } }
    } else {
        $kc = @{ "__CELLINC__" = $K_CELLINC; "__DATASEED__" = $K_SEED; "__CELL__" = 2; "__SLOT__" = $K_SLOT; "__CAPITERS__" = $K_CAP_ITERS; "__CAPTIME__" = $K_CAP_TIME }
        $jobs += New-Job "k-obs" "kobs" "K" 2 $K_SLOT 0 0 0 "b2_kobs.template.e" $kc $TO_K @()
        foreach ($a in @(@(2, 1), @(0, 2), @(2, 3))) {
            $jobs += New-Job "k-obs-h$($a[0])-a$($a[1])" "karm" "K" 2 $K_SLOT $a[0] 0 3 "b2_karm.template.e" ($kc + @{ "__HYP__" = $a[0]; "__R__" = 0; "__KIND__" = 4; "__ARM__" = $a[1] }) $TO_K @("astar_2_${K_SLOT}_0_0_4")
        }
        foreach ($h in 1, 2) {
            foreach ($r in 1..$KR) {
                $s = Get-Seed "K" $K_SLOT $h $r
                $need = if ($h -eq 2) { @("astar_2_${K_SLOT}_0_0_4", "kngq_2_${K_SLOT}_2_0_4") } else { @("astar_2_${K_SLOT}_0_0_4") }
                $jobs += New-Job "k-sim-h$h-r$r" "ksim" "K" 2 $K_SLOT $h $r 0 "b2_ksim.template.e" ($kc + @{ "__HYP__" = $h; "__R__" = $r; "__SSEED__" = $s.outer_state; "__OSEED__" = $s.outer_obs }) $TO_K $need
                $arms = if ($h -eq 1) { @(2) } else { @(1, 2) }
                foreach ($a in $arms) {
                    $jobs += New-Job "k-rep-h$h-r$r-a$a" "karm" "K" 2 $K_SLOT $h $r 3 "b2_karm.template.e" ($kc + @{ "__HYP__" = $h; "__R__" = $r; "__KIND__" = 1; "__ARM__" = $a }) $TO_K @("y_2_${K_SLOT}_${h}_${r}_1")
                }
            }
        }
    }
    return $jobs
}
# Whole-plan fit count must equal the frozen ceilings exactly (no job outside the design).
$allE = @{}
foreach ($stg in "S0", "S1", "S2") { foreach ($j in Get-StageJobs $stg) { if (-not $allE.ContainsKey($j.id)) { $allE[$j.id] = $j } } }
$planE = ($allE.Values | Measure-Object -Property fits -Sum).Sum
$planK = (Get-StageJobs "K" | Measure-Object -Property fits -Sum).Sum
if ($planE -ne $E_FIT_CEIL -or $planK -ne $K_FIT_CEIL) { throw "plan fit count E $planE / K $planK differs from the frozen ceilings $E_FIT_CEIL / $K_FIT_CEIL" }
$stageJobs = @(Get-StageJobs $Stage | Where-Object { $priorJobs -notcontains $_.id })

if ($DryRun) {
    $nf = [int]($stageJobs | Measure-Object -Property fits -Sum).Sum
    Write-Host "B2 plan $PLAN stage ${Stage}: $($stageJobs.Count) GAUSS jobs to run, $nf optimized fit starts; plan totals E $planE (ceiling $E_FIT_CEIL), K $planK (ceiling $K_FIT_CEIL); reused rows $(@(Get-StageJobs $Stage).Count - $stageJobs.Count)"
    foreach ($j in $stageJobs) { Write-Host ("  {0,-18} {1,-6} cell {2} slot {3} hyp {4} r {5,3} fits {6}" -f $j.id, $j.jtype, $j.cell, $j.slot, $j.hyp, $j.r, $j.fits) }
    Write-Host "  + replay job(s) per design, analyzer checks after every job"
    exit 0
}

foreach ($d in @($resultsDir, $logDir, $genDir, $workDir)) { if (-not (Test-Path $d)) { New-Item -ItemType Directory -Force $d | Out-Null } }

function Write-RunLog([string]$msg) {
    $line = "$((Get-Date).ToString('s')) [$Stage] $msg"
    Write-Host $line
    $line | Out-File -Encoding utf8 -Append $runLog
}
function Get-State {
    $h = @{ stages_done = @(); stopped_stages = @(); restarts = 0; e_elapsed_min = 0.0; k_elapsed_min = 0.0; sessions = @() }
    if (Test-Path $stateFile) {
        $s = Get-Content -Raw $stateFile | ConvertFrom-Json
        foreach ($p in $s.PSObject.Properties) { $h[$p.Name] = $p.Value }
        $h.stages_done = @($h.stages_done)
        $h.sessions = @($h.sessions)
    }
    return $h
}
function Save-State($st) { ($st | ConvertTo-Json -Depth 6) | Out-File -Encoding utf8 $stateFile }
$sessionStart = Get-Date
$clockKey = if ($isE) { "e_elapsed_min" } else { "k_elapsed_min" }
$wallCeil = if ($isE) { $E_WALL_MIN } else { $K_WALL_MIN }
$script:clockPrior = $null
function Get-ElapsedMin($st) {
    if ($null -eq $script:clockPrior) { return [double]$st[$clockKey] }
    return $script:clockPrior + ((Get-Date) - $script:clockStart).TotalMinutes
}
function Update-Clock($st) { if ($null -ne $script:clockPrior) { $st[$clockKey] = Get-ElapsedMin $st; Save-State $st } }
function Invoke-Native([scriptblock]$cmd) {
    $old = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try { $out = & $cmd 2>&1 | ForEach-Object { "$_" } } finally { $ErrorActionPreference = $old }
    return [pscustomobject]@{ code = $LASTEXITCODE; text = ($out -join "`n") }
}
function Invoke-Analyzer([string[]]$argList) {
    return Invoke-Native { & $PythonExe -I (Join-Path $here "analyze_b2.py") --results $resultsDir --plan $PLAN --seeds (Join-Path $here $SEED_FILE) --stage $Stage @argList }
}
function Stop-Study($st, [string]$reason) {
    Update-Clock $st
    if ($isE) { $st.e_stopped = $true; $st.e_stop_reason = $reason } else { $st.k_stopped = $true; $st.k_stop_reason = $reason }
    $st.stopped_stages = @($st.stopped_stages) + $Stage
    Save-State $st
    Write-RunLog "STAGE $Stage HALTED: $reason"
    "[$Stage] $reason" | Out-File -Encoding utf8 -Append (Join-Path $resultsDir "STOP.txt")
    $a = Invoke-Analyzer @("--mode", "final", "--stop-reason", $reason)
    Write-RunLog "final analysis (partial): $($a.text)"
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
function Get-Tag([string]$text, [string]$tag) {
    $m = [regex]::Match($text, "(?m)^$tag[ \t]+(\S+)")
    if ($m.Success) { return $m.Groups[1].Value } else { return "" }
}
function Test-GaussError([string]$text) { return [regex]::IsMatch($text, '(?i)\bG\d{4}\b|error G|Undefined symbol') }
function Export-Rows([string]$text, [string]$tag, [string]$csv, [string]$header) {
    $p = Join-Path $resultsDir $csv
    if (-not (Test-Path $p)) { $header | Out-File -Encoding ascii $p }
    $rows = foreach ($m in [regex]::Matches($text, "(?m)^$tag[ \t]+(.+?)\s*$")) { ($m.Groups[1].Value.Trim() -split '\s+') -join "," }
    if ($rows) { $rows | Out-File -Encoding ascii -Append $p }
}
$T5 = "cell,slot,hyp,r,kind"
$QCOLS = (1..12 | ForEach-Object { "q$_" }) -join ","
$ACOLS = (1..12 | ForEach-Object { "a1_$_" }) -join ","
$DCOLS = (1..12 | ForEach-Object { "d$_" }) -join ","
function Export-AllRows([string]$text) {
    Export-Rows $text "B2_FITSTART" "fitstarts.csv" "$T5,arm,start,qmult"
    Export-Rows $text "B2_FIT" "fits.csv" "$T5,arm,start,qmult,rc,iters,fct,llfit,valid,nfree,minfreeq,maxfixdiff,sec"
    Export-Rows $text "B2_Q" "fitq.csv" "$T5,arm,start,$QCOLS"
    Export-Rows $text "B2_EVAL" "evals.csv" "$T5,floorexp,ll"
    Export-Rows $text "B2_SIM" "sims.csv" "$T5,sseed,oseed,sumy,sumabsy,sumstates"
    Export-Rows $text "B2_INIT" "init.csv" "$T5,bestidx,llsmooth,rtsdiff,$ACOLS"
    Export-Rows $text "B2_NULLQ" "nullq.csv" "$T5,$QCOLS"
    Export-Rows $text "B2_DRAW" "draws.csv" "$T5,iseed,ok,evmin,evmax,evrank,$DCOLS"
    Export-Rows $text "B2_INVSIM" "invsim.csv" "cell,slot,hyp,r,sseed,oseed,sumy,sumabsy,sumstates"
    Export-Rows $text "B2_INVDRAW" "invdraw.csv" "cell,slot,hyp,r,iseed,ok,evmin,evmax,evrank,$DCOLS"
    Export-Rows $text "B2_INVE" "inve.csv" "cell,slot,hyp,r,qid,cid,ll0,ll1,dll"
    Export-Rows $text "B2_REPLAY" "replay.csv" "$T5,maxdiff"
    Export-Rows $text "B2_DESIGN" "design.csv" "cell,slot,dataseed,tobs,k,sumy,sumlx,sumh,qsc"
}
$jobsHeader = "job_id,jtype,stage,cell,slot,hyp,r,started,wall_s,outer_timeout_s,timed_out,budget_killed,mem_killed,peak_ws_mb,free_gb,gauss_error,done,log"
function Get-StartedFits([int]$cell) {
    $p = Join-Path $resultsDir "fitstarts.csv"
    if (-not (Test-Path $p)) { return 0 }
    return @(Import-Csv $p | Where-Object { [int][double]::Parse($_.cell, $inv) -eq $cell }).Count
}
function Invoke-Job($j, $st) {
    $existing = if (Test-Path $jobsCsv) { @(Import-Csv $jobsCsv | ForEach-Object { $_.job_id }) } else { @() }
    if ($existing -contains $j.id) { Stop-Study $st "refused to rerun job $($j.id) (already in jobs.csv)" }
    $ceil = if ($j.cell -eq 1) { $E_FIT_CEIL } else { $K_FIT_CEIL }
    $nStarted = Get-StartedFits $j.cell
    if ($nStarted + $j.fits -gt $ceil) { Stop-Study $st "fit ceiling: $nStarted started + $($j.fits) > $ceil" }
    $remain = [int][math]::Floor(($wallCeil - (Get-ElapsedMin $st)) * 60)
    if ($remain -le 0) { Stop-Study $st "wall ceiling ($wallCeil min) exhausted before $($j.id)" }
    $free = Wait-JobGate $st $j.id
    $remain = [int][math]::Floor(($wallCeil - (Get-ElapsedMin $st)) * 60)
    if ($remain -le 0) { Stop-Study $st "wall ceiling ($wallCeil min) exhausted before $($j.id)" }
    $to = [math]::Min($j.timeout, $remain)
    $src = Get-Content -Raw (Join-Path $here $j.tmpl)
    $subs = $j.subs + @{ "__WORK__" = ($workDir -replace '\\', '/') }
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
    Export-AllRows $r.text
    if (-not (Test-Path $jobsCsv)) { $jobsHeader | Out-File -Encoding ascii $jobsCsv }
    (@($j.id, $j.jtype, $j.stage, $j.cell, $j.slot, $j.hyp, $j.r, $r.started, $r.wall.ToString($inv), $to, $r.timedOut, $budgetKill, $r.memKill, $r.peakMB, $free.ToString($inv), $gerr, $done, $logRel) -join ",") | Out-File -Encoding ascii -Append $jobsCsv
    $script:sessionJobs += 1
    $script:sessionJobWall += $r.wall
    Update-Clock $st
    Write-RunLog "$($j.id) wall=$($r.wall)s peak=$($r.peakMB)MB free@start=${free}GB done=$done gerr=$gerr timeout=$($r.timedOut) budgetkill=$budgetKill memkill=$($r.memKill) elapsed=$([math]::Round((Get-ElapsedMin $st),2))min"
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
function Get-Line([string]$text, [string]$pat) { $m = [regex]::Match($text, $pat); if ($m.Success) { return $m.Value } else { return "" } }
function Invoke-Preflight($st) {
    Write-RunLog "preflight start"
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
    Add-Pre "reused_files" "Q0 q0_data.inc q0_design.inc; Phase C conv_lib.src; B1 b1_lib.src equal their freezes"
    $vf = Invoke-Native { & $PythonExe -I (Join-Path $here "verify_b2_freeze.py") }
    $vf.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_verify_b2_freeze.log")
    if ($vf.code -ne 0 -or $vf.text -notmatch "B2_FREEZE_OK") { Stop-Study $st "preflight: verify_b2_freeze.py failed: $($vf.text)" }
    Add-Pre "verify_b2_freeze.py" (Get-Line $vf.text "B2_FREEZE_OK.*")
    $tmpSeeds = Join-Path $resultsDir "_seeds_regen.csv"
    $sg = Invoke-Native { & $PythonExe -I (Join-Path $here "b2_budget.py") --plan B --write-seeds $tmpSeeds }
    if ($sg.code -ne 0 -or (Get-NormHash $tmpSeeds) -ne (Get-NormHash (Join-Path $here "seeds.csv"))) { Stop-Study $st "preflight: seeds.csv differs from b2_budget.py --plan B --write-seeds" }
    Remove-Item -ErrorAction SilentlyContinue $tmpSeeds
    Add-Pre "seeds_regenerated" "seeds.csv equals b2_budget.py --plan B --write-seeds"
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
    if (-not $Smoke -and $dirty.Count -gt 0) { Stop-Study $st "preflight: working tree not clean outside results/: $($dirty -join '; ')" }
    $st.session_head = $head
    Save-State $st
    Add-Pre "protected_paths" "changes since $DESIGN_COMMIT only under $($ALLOWED_PREFIXES -join ' or '); clean outside results: $($dirty.Count -eq 0); HEAD $head"
    [void](Wait-JobGate $st "preflight")
    $pv = Invoke-Native { & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $repoRoot "scripts\verify_sslib_pin.ps1") -Strict }
    $pv.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_sslib_pin.log")
    if ($pv.code -ne 0) { Stop-Study $st "preflight: verify_sslib_pin.ps1 -Strict failed" }
    Add-Pre "sslib_pin_strict" (Get-Line $pv.text "verify_sslib_pin.ps1: PASS.*")
    foreach ($t in @("test_analyze_b2.py", "test_b2_budget.py")) {
        $fx = Invoke-Native { & $PythonExe -I (Join-Path $here $t) }
        $fx.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_$t.log")
        if ($fx.code -ne 0 -or $fx.text -notmatch "ALL \d+ CHECKS PASSED") { Stop-Study $st "preflight: $t failed" }
        Add-Pre $t (Get-Line $fx.text "ALL \d+ CHECKS PASSED")
    }
    $gt = Invoke-Native { & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $here "test_run_b2_guards.ps1") }
    $gt.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_test_run_b2_guards.log")
    if ($gt.code -ne 0 -or $gt.text -notmatch "ALL \d+ CHECKS PASSED") { Stop-Study $st "preflight: test_run_b2_guards.ps1 failed" }
    Add-Pre "test_run_b2_guards.ps1" (Get-Line $gt.text "ALL \d+ CHECKS PASSED")
    $tests = Join-Path $repoRoot "tests"
    foreach ($t in @(@("quaidstvpfit_test.e", 30), @("quaidstvp_loglik_xcheck_test.e", 12))) {
        $r = Invoke-GaussJob $t[0] $tests 900
        $r.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_$($t[0]).log")
        if ($r.timedOut -or $r.text -notmatch "ALL $($t[1]) CHECKS PASSED") { Stop-Study $st "preflight: $($t[0]) did not report ALL $($t[1]) CHECKS PASSED" }
        Add-Pre $t[0] "ALL $($t[1]) CHECKS PASSED wall $($r.wall) s"
    }
    $r = Invoke-GaussJob "b2_gates.e" $here 900
    $r.text | Out-File -Encoding utf8 (Join-Path $logDir "preflight_${Stage}_b2_gates.log")
    $ok = (Get-Tag $r.text "B2G_PASS") -ne "" -and [double]::Parse((Get-Tag $r.text "B2G_PASS"), $inv) -eq 1
    if ($r.timedOut -or -not $ok -or (Test-GaussError $r.text)) { Stop-Study $st "preflight: b2_gates.e failed" }
    Add-Pre "b2_gates.e" "B2G_PASS 1 (G1-G8; values in gates.csv) wall $($r.wall) s"
    $gp = Join-Path $resultsDir "gates.csv"
    if (-not (Test-Path $gp)) { "stage,gate,values" | Out-File -Encoding ascii $gp }
    $gl = foreach ($m in [regex]::Matches($r.text, "(?m)^(B2G_[A-Z0-9_]+)[ \t]+(.+?)\s*$")) { "$Stage,$($m.Groups[1].Value)," + (($m.Groups[2].Value.Trim() -split '\s+') -join ";") }
    $gl | Out-File -Encoding ascii -Append $gp
    Remove-Item -ErrorAction SilentlyContinue (Join-Path $here "b2gatey.fmt")
    Write-RunLog "preflight PASS (HEAD $head, frozen hashes, reused Q0/Phase C/B1 files, seeds regenerated identical, protected paths unchanged since $DESIGN_COMMIT, clean tree, no other GAUSS, pin strict, analyzer + budget fixtures, Stage6 30/30, P5 12/12, b2_gates G1-G8)"
}

function Get-ReplayList([int]$cell, [int]$slot) {
    $sims = @()
    if (Test-Path (Join-Path $resultsDir "sims.csv")) { $sims = @(Import-Csv (Join-Path $resultsDir "sims.csv")) }
    $done = @{}
    if (Test-Path (Join-Path $resultsDir "replay.csv")) { foreach ($x in Import-Csv (Join-Path $resultsDir "replay.csv")) { $done["$([int][double]::Parse($x.cell,$inv))-$([int][double]::Parse($x.slot,$inv))-$([int][double]::Parse($x.hyp,$inv))-$([int][double]::Parse($x.r,$inv))-$([int][double]::Parse($x.kind,$inv))"] = 1 } }
    $lst = @()
    foreach ($s in $sims) {
        $c = [int][double]::Parse($s.cell, $inv); $sl = [int][double]::Parse($s.slot, $inv); $h = [int][double]::Parse($s.hyp, $inv)
        $rr = [int][double]::Parse($s.r, $inv); $k = [int][double]::Parse($s.kind, $inv)
        if ($c -ne $cell -or $sl -ne $slot -or $done.ContainsKey("$c-$sl-$h-$rr-$k")) { continue }
        $sd = Get-Seed $(if ($c -eq 1) { "E" } else { "K" }) $sl $h $rr
        $boot = ($k -eq 2) -or ($k -eq 3 -and $h -eq 2)
        $ss = if ($boot) { $sd.boot_state } else { $sd.outer_state }
        $os = if ($boot) { $sd.boot_obs } else { $sd.outer_obs }
        $lst += "($c~$sl~$h~$rr~$k~$ss~$os~$($sd.init_draw))"
    }
    return $lst
}
function Invoke-Replay($st, [int]$cell, [int]$slot) {
    $lst = Get-ReplayList $cell $slot
    if ($lst.Count -eq 0) { return }
    $ds = if ($cell -eq 1) { $E_DESIGN[$slot] } else { $K_SEED }
    $ci = if ($cell -eq 1) { "b2_cell.inc" } else { $K_CELLINC }
    $j = New-Job "replay-$Stage-c$cell-s$slot" "replay" $Stage $cell $slot 0 0 0 "b2_replay.template.e" @{ "__CELLINC__" = $ci; "__DATASEED__" = $ds; "__CELL__" = $cell; "__SLOT__" = $slot; "__LIST__" = ($lst -join "|") } $TO_REPLAY @()
    [void](Invoke-Job $j $st)
}

# ---------------------------------------------------------------- main
$st = Get-State
if (@($st.sessions | Where-Object { $_.stage -eq $Stage }).Count -gt 0) {
    if (-not $Resume) { throw "results already contain a started $Stage session; use -Resume only after a documented host-memory kill" }
    if ([int]$st.restarts -ge 1) { Stop-Study $st "second host-memory kill after one documented restart" }
    $st.restarts = [int]$st.restarts + 1
    Save-State $st
    Write-RunLog "RESUME after documented host kill (restart $($st.restarts)); accumulated clock unchanged"
}
$script:sessionJobs = 0
$script:sessionJobWall = 0.0
Invoke-Preflight $st
$st.sessions = @($st.sessions) + @{ stage = $Stage; started = (Get-Date).ToString('o', $inv); plan = $PLAN; head = $st.session_head }
Save-State $st
$script:clockStart = Get-Date
$script:clockPrior = [double]$st[$clockKey]
Write-RunLog "measurement start: plan $PLAN, seeds $SEED_FILE, $($stageJobs.Count) jobs, accumulated $clockKey $($script:clockPrior) of $wallCeil min"

foreach ($j in $stageJobs) {
    $missing = @($j.needs | Where-Object { -not (Test-Path (Join-Path $workDir "$_.fmt")) })
    if ($missing.Count -gt 0) {
        Write-RunLog "$($j.id) not run: input $($missing -join ', ') was not saved by its source job (analyzer records the status)"
        $a = Invoke-Analyzer @("--mode", "check")
        if ($a.code -ne 0) { Stop-Study $st "analyzer after skipping $($j.id): $($a.text)" }
        continue
    }
    [void](Invoke-Job $j $st)
    $a = Invoke-Analyzer @("--mode", "check")
    Write-RunLog "analyzer $($j.id): $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "analyzer after $($j.id): $($a.text)" }
}

if ($isE) {
    $slots = if ($Stage -eq "S0") { @($E_SLOTS[0]) } else { $E_SLOTS }
    foreach ($s in $slots) { Invoke-Replay $st 1 $s }
} else {
    Invoke-Replay $st 2 $K_SLOT
}
if ($Stage -eq "S0") {
    $a = Invoke-Analyzer @("--mode", "gate")
    Write-RunLog "analyzer S0 gates: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "S0 gate: $($a.text)" }
    $st.s0_passed = $true
} else {
    $a = Invoke-Analyzer @("--mode", "check", "--replay-done")
    Write-RunLog "analyzer $Stage after replay: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "analyzer after $Stage replay: $($a.text)" }
}
if ($Stage -eq "S1") {
    $overhead = if ($script:sessionJobs -gt 0) { (((Get-Date) - $script:clockStart).TotalSeconds - $script:sessionJobWall) / $script:sessionJobs } else { 0 }
    $remainMin = $wallCeil - (Get-ElapsedMin $st)
    $a = Invoke-Analyzer @("--mode", "checkpoint", "--remaining-min", $remainMin.ToString($inv), "--overhead-s", $overhead.ToString($inv))
    Write-RunLog "S1 checkpoint: $($a.text)"
    if ($a.code -ne 0) { Stop-Study $st "S1 checkpoint: $($a.text)" }
    $st.s1_checkpoint_passed = $true
}
Update-Clock $st
$a = Invoke-Analyzer @("--mode", "final")
Write-RunLog "final analysis: $($a.text); $clockKey $([math]::Round((Get-ElapsedMin $st),2)) of $wallCeil min"
$st.stages_done = @($st.stages_done) + $Stage
Save-State $st
exit 0
