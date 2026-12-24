<#
run_dc2.ps1 -- D-C2.4 runner for the D-C2.2 endogeneity-test size and power
study (protocol dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1, sections
8.2, 9.3, 10.2 and 11.3).

One fresh tgauss process per cell (dc2_harness.e), one at a time, at
below-normal priority. Cells run in ascending cell number (101-136,
141-143, 201-380), replications in ascending r. Each cell is written to
cNNN.csv.tmp and renamed to cNNN.csv only when the harness printed its
DONE line and the file holds exactly the requested rows (atomic cell
files, section 9.3).

  -Mode smoke   seeds 1-5 (r = 1..5) of the cells in -Cells (default: one
                of every cell type and model, see $SmokeCells), output to
                out_smoke/. Never scored; dc2_analyze.py refuses it.
  -Mode study   block P. Needs -StudyRun and the pre-run conditions below.
  -Mode det     the G-DET rerun (section 8.2): cells 101, 136, 143, 201,
                380 at r = 1 and r = R, each in a fresh process, into
                out/determinism/, then dc2_analyze.py --mode det-check.
                Needs -StudyRun and every study cell complete.
  -GuardCheck   prerequisite 5, seed-guard part: dc2_guard_check.e must be
                refused and must create no output file.

Study pre-run conditions (section 11.3), checked on every study/det
invocation: no other tgauss.exe process is running (one study at a time on
the shared machine, section 10.2); G-COMPAT (git diff against the freeze
commit outside this directory is empty, and the working tree outside it is
clean); the D-C2.2 freeze manifest verifies (MANIFEST OK); the pre-run
manifest PRERUN_MANIFEST.json exists and verifies (make_prerun_manifest.py
--verify prints PRERUN MANIFEST OK; written in the run phase, not before).

Stop rules implemented here (section 9.3):
  - an incomplete cNNN.csv.tmp found at start (external interruption) is
    moved to out/aborted/ and the cell rerun from r = 1; logged as
    INTERRUPTION;
  - a harness that ends without its DONE line, a wrong row count, a
    G-ID INTEGRITY line, or a per-cell timeout is an INTEGRITY failure:
    the runner stops (the .tmp is kept for diagnosis);
  - interim look: the study stops after cell 101 until
    python -I dc2_analyze.py --mode interim has written out/interim.txt;
  - projection (section 10.2) written at every cell boundary; if it
    exceeds 6 h before cell 201 with power R = 1000, the runner stops and
    must be restarted with -PowerR 500 (recorded once; size R never drops);
    if it still exceeds 6 h with R = 500 it stops for a revision;
  - 6 h of logged cell time: the run pauses after the current cell;
    -ContinueAfterCap (the owner's "when", recorded) continues.

  powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode smoke
  powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -GuardCheck
#>
param(
    [ValidateSet("smoke", "study", "det")][string]$Mode = "smoke",
    [int[]]$Cells = @(),
    [ValidateSet(1000, 500)][int]$PowerR = 1000,
    [switch]$StudyRun,
    [switch]$GuardCheck,
    [switch]$ContinueAfterCap,
    [int]$CellTimeoutSeconds = 7200
)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
$tgauss = "C:\gauss26\tgauss.exe"
$FreezeCommit = "f0769dff6ba3d0d53314679aaa1dd9ed984125f4"
$CapSeconds = 6 * 3600
$SmokeCells = @(101, 104, 113, 125, 136, 141, 142, 143, 201, 205, 261, 321, 380)

# ------------------------------------------------------------ cells --
function Get-AllCells { return @(101..136) + @(141..143) + @(201..380) }
function Get-CellInfo([int]$c) {
    if ($c -ge 101 -and $c -le 136) { $x = $c - 101; return @{ blk = 1; m = [math]::Floor($x / 12) + 1; t = [math]::Floor(($x % 12) / 4) + 1 } }
    if ($c -ge 141 -and $c -le 143) { return @{ blk = 2; m = $c - 140; t = 0 } }
    if ($c -ge 201 -and $c -le 380) { $x = $c - 201; return @{ blk = 3; m = [math]::Floor($x / 60) + 1; t = [math]::Floor(($x % 60) / 20) + 1 } }
    throw "invalid cell $c"
}
function Get-CellR([int]$c, [int]$pr) { if ((Get-CellInfo $c).blk -eq 3) { return $pr } return 2000 }
# Section 10.2 prediction: p(m, T) = probe time at T = 3000 x T/3000,
# floor 0.003 s, x 2.5 harness; cell time R_c x p.
function Get-Predicted([int]$c, [int]$pr) {
    $i = Get-CellInfo $c
    $tv = @(0, 250, 1000, 3000)
    $tobs = if ($i.blk -eq 2) { 100 } else { $tv[$i.t] }
    $p3 = @(0, 0.008, 0.016, 0.023)[$i.m]
    $p = [math]::Max($p3 * $tobs / 3000, 0.003) * 2.5
    return (Get-CellR $c $pr) * $p
}

# ---------------------------------------------------------- helpers --
function Invoke-Gauss([string]$script, [string]$stdout, [int]$timeout) {
    $err = "$stdout.err"
    $p = Start-Process -FilePath $tgauss -ArgumentList '-b', '-x', $script -NoNewWindow -PassThru `
        -RedirectStandardOutput $stdout -RedirectStandardError $err
    try { $p.PriorityClass = 'BelowNormal' } catch {}
    if (-not $p.WaitForExit($timeout * 1000)) {
        & taskkill /PID $p.Id /T /F | Out-Null
        return "TIMEOUT"
    }
    return "EXITED"
}
function Write-Log([string]$root, [string]$text) {
    $ts = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ss")
    Add-Content -Path (Join-Path $root "run_log.txt") -Value "$ts $text" -Encoding ascii
}
function Write-Job([int]$modeCode, [int]$c, [int[]]$rs) {
    $lines = @("$modeCode", "$c", "$($rs.Count)") + ($rs | ForEach-Object { "$_" })
    Set-Content -Path (Join-Path $here "dc2_job.txt") -Value $lines -Encoding ascii
}
function Get-OtherGauss { return @(Get-Process -Name tgauss -ErrorAction SilentlyContinue) }

# ------------------------------------------------------- guard check --
if ($GuardCheck) {
    $before = @(Get-ChildItem -Recurse -File -ErrorAction SilentlyContinue out, out_smoke | ForEach-Object FullName)
    $log = Join-Path $env:TEMP "dc2_guard_check_$PID.txt"
    $r = Invoke-Gauss "dc2_guard_check.e" $log 600
    $txt = Get-Content $log -Raw
    $after = @(Get-ChildItem -Recurse -File -ErrorAction SilentlyContinue out, out_smoke | ForEach-Object FullName)
    $newFiles = @($after | Where-Object { $before -notcontains $_ })
    Write-Output ($txt -split "`r?`n" | Where-Object { $_ -match 'DC2|GUARD' })
    $ok = ($r -eq "EXITED") -and ($txt -match 'DC2 SEED GUARD: REFUSED') -and ($txt -notmatch 'GUARD NOT TRIGGERED') -and ($newFiles.Count -eq 0)
    if ($ok) { Write-Output "GUARD CHECK PASSED: study-mode call with seed 1 refused before any output"; exit 0 }
    Write-Output "GUARD CHECK FAILED (result $r, new files: $($newFiles -join ', '))"; exit 1
}

# ------------------------------------------------------------ modes --
$modeCode = @{ smoke = 0; study = 1; det = 2 }[$Mode]
$root = if ($Mode -eq "smoke") { "out_smoke" } else { "out" }
if ($Mode -ne "smoke") {
    if (-not $StudyRun) { throw "DC2 GUARD: -Mode $Mode needs -StudyRun (and the section 11.3 prerequisites)." }
    $others = Get-OtherGauss
    if ($others.Count -gt 0) { throw "DC2 GUARD: another tgauss.exe is running (PID $($others.Id -join ', ')); one study at a time (section 10.2)." }
    & git diff --quiet $FreezeCommit HEAD -- . ':(exclude)dev/experiments/dc2_size_power_d4/' 2>$null
    if ($LASTEXITCODE -ne 0) { throw "DC2 GUARD: G-COMPAT fails: HEAD differs from the freeze commit outside dev/experiments/dc2_size_power_d4/." }
    $dirty = & git status --porcelain -- ':/' ':(exclude,top)dev/experiments/dc2_size_power_d4/'
    if ($dirty) { throw "DC2 GUARD: G-COMPAT fails: uncommitted changes outside dev/experiments/dc2_size_power_d4/." }
    $fz = & python -I ..\dc2_size_power_d2\make_freeze_manifest.py --verify 2>&1 | Out-String
    if ($fz -notmatch 'MANIFEST OK') { throw "DC2 GUARD: the D-C2.2 freeze manifest does not verify.`n$fz" }
    if (-not (Test-Path PRERUN_MANIFEST.json) -or -not (Test-Path make_prerun_manifest.py)) { throw "DC2 GUARD: PRERUN_MANIFEST.json is not written yet (section 11.3 step 2)." }
    $pm = & python -I make_prerun_manifest.py --verify 2>&1 | Out-String
    if ($pm -notmatch 'PRERUN MANIFEST OK') { throw "DC2 GUARD: the pre-run manifest does not verify.`n$pm" }
    if ($Cells.Count -gt 0 -and $Mode -eq "study") { throw "DC2 GUARD: a study run takes every cell in order; -Cells is for smoke only." }
}
foreach ($d in @($root, "$root\cells", "$root\logs", "$root\aborted", "$root\determinism")) { New-Item -ItemType Directory -Force $d | Out-Null }
$runLog = Join-Path $root "run_log.txt"
$logText = if (Test-Path $runLog) { Get-Content $runLog -Raw } else { "" }

# Recorded one-off decisions (study).
if ($Mode -eq "study") {
    if ($logText -match 'DECISION power R=500') { if ($PowerR -ne 500) { throw "DC2 GUARD: power R = 500 was recorded; pass -PowerR 500." } }
    elseif ($PowerR -eq 500) {
        if ((Test-Path "$root\cells\c201.csv") -or (Test-Path "$root\cells\c201.csv.tmp")) { throw "DC2 GUARD: the R reduction happens only before cell 201 starts." }
        Write-Log $root "DECISION power R=500 (section 9.3 projection over the 6 h cap; size R unchanged; r = 1..500 of the same seeds)"
    }
    if ($ContinueAfterCap) { Write-Log $root "DECISION continue after the 6 h cap (owner decides when, section 9.3 N1)" }
}

function Get-LoggedCellSeconds {
    $s = 0.0; $done = @{}
    if (Test-Path $runLog) {
        foreach ($l in Get-Content $runLog) {
            if ($l -match 'CELL-COMPLETE c=(\d+) sec=([0-9.eE+-]+)') { $s += [double]$matches[2]; $done[[int]$matches[1]] = 1 }
        }
    }
    return @{ sec = $s; done = $done }
}
function Get-Projection([int]$pr) {
    $g = Get-LoggedCellSeconds
    $predDone = 0.0; $predRest = 0.0
    foreach ($c in Get-AllCells) { if ($g.done.ContainsKey($c)) { $predDone += Get-Predicted $c $pr } else { $predRest += Get-Predicted $c $pr } }
    if ($predDone -le 0) { return @{ elapsed = 0; projected = $predRest } }
    return @{ elapsed = $g.sec; projected = $g.sec + $predRest * ($g.sec / $predDone) }
}

# ------------------------------------------------------------- jobs --
if ($Mode -eq "det") {
    foreach ($c in Get-AllCells) { if (-not (Test-Path "$root\cells\c$('{0:d3}' -f $c).csv")) { throw "DC2 GUARD: G-DET runs after all cells complete; c$c is missing." } }
    $jobs = foreach ($c in @(101, 136, 143, 201, 380)) {
        $n = (Get-Content "$root\cells\c$('{0:d3}' -f $c).csv" | Measure-Object -Line).Lines - 1
        @{ c = $c; rs = @(1, $n) }
    }
} else {
    $list = if ($Mode -eq "smoke") { if ($Cells.Count -gt 0) { $Cells } else { $SmokeCells } } else { Get-AllCells }
    $jobs = foreach ($c in ($list | Sort-Object)) {
        $null = Get-CellInfo $c
        $rs = if ($Mode -eq "smoke") { 1..5 } else { 1..(Get-CellR $c $PowerR) }
        @{ c = $c; rs = $rs }
    }
}

$sub = if ($Mode -eq "det") { "determinism" } else { "cells" }
foreach ($j in $jobs) {
    $c = $j.c; $rs = [int[]]$j.rs
    $name = "c$('{0:d3}' -f $c)"
    $final = Join-Path $root "$sub\$name.csv"
    $tmp = "$final.tmp"
    if (Test-Path $final) { continue }
    if ($Mode -eq "study" -and $c -gt 101 -and -not (Test-Path "$root\interim.txt")) {
        Write-Output "Interim look pending: run python -I dc2_analyze.py --mode interim, then rerun this command."; exit 3
    }
    if (Test-Path $tmp) {
        $dest = Join-Path $root ("aborted\$name.{0}.csv.tmp" -f (Get-Date).ToString("yyyyMMddTHHmmss"))
        Move-Item $tmp $dest
        Write-Log $root "INTERRUPTION c=$c incomplete cell file moved to $dest; cell rerun from r = 1 with the same seeds"
    }
    Write-Job $modeCode $c $rs
    $stdout = Join-Path $root "logs\$name.$Mode.txt"
    $t0 = Get-Date
    $res = Invoke-Gauss "dc2_harness.e" $stdout $CellTimeoutSeconds
    $sec = ((Get-Date) - $t0).TotalSeconds
    $txt = if (Test-Path $stdout) { Get-Content $stdout -Raw } else { "" }
    $rows = if (Test-Path $tmp) { (Get-Content $tmp | Measure-Object -Line).Lines - 1 } else { -1 }
    $lastR = if ($rows -gt 0) { [int]((Get-Content $tmp -Tail 1) -split ',')[2] } else { -1 }
    $ok = ($res -eq "EXITED") -and ($txt -match "HARNESS mode=$modeCode cell=$c rows=$($rs.Count) gidViolations=0 .* DONE") -and ($rows -eq $rs.Count) -and ($lastR -eq $rs[-1])
    if (-not $ok) {
        $why = if ($res -eq "TIMEOUT") { "per-cell timeout $CellTimeoutSeconds s" } elseif ($txt -match 'DC2 INTEGRITY') { "G-ID violation" } elseif ($txt -match 'DC2 SEED GUARD') { "seed-guard trip" } else { "harness ended without DONE or with a wrong row count (rows $rows, last r $lastR)" }
        Write-Log $root "INTEGRITY c=$c mode=$Mode $why; log $stdout; .tmp kept for diagnosis (section 9.3)"
        Write-Output "STOPPED: integrity failure at cell $c ($why). See $runLog."
        exit 2
    }
    Move-Item $tmp $final
    Write-Log $root ("CELL-COMPLETE c=$c sec={0:F3} rows=$rows mode=$Mode" -f $sec)
    Write-Output ("cell {0} done: {1} rows, {2:F1} s" -f $c, $rows, $sec)
    if ($Mode -eq "study") {
        $pj = Get-Projection $PowerR
        Write-Log $root ("PROJECTION after c=$c elapsed={0:F1}s projected_total={1:F1}s cap={2}s powerR=$PowerR" -f $pj.elapsed, $pj.projected, $CapSeconds)
        if ($c -eq 101) { Write-Output "Interim look: run python -I dc2_analyze.py --mode interim (counts, runtime, integrity only), then rerun."; exit 3 }
        if ($c -lt 201 -and $pj.projected -gt $CapSeconds) {
            if ($PowerR -eq 1000) { Write-Log $root "STOP projection over the 6 h cap before cell 201: restart with -PowerR 500"; Write-Output "Projection over the cap: restart with -PowerR 500."; exit 4 }
            Write-Log $root "STOP projection over the 6 h cap with power R = 500: protocol revision needed"; Write-Output "Projection over the cap even with R = 500: stop for a revision."; exit 5
        }
        if ($pj.elapsed -gt $CapSeconds -and -not $ContinueAfterCap) {
            Write-Log $root "PAUSE 6 h of cell time reached after c=$c; continuing is the default, the owner decides when (-ContinueAfterCap)"
            Write-Output "6 h cap reached: paused. Rerun with -ContinueAfterCap when the owner says so."; exit 6
        }
    }
}
Remove-Item (Join-Path $here "dc2_job.txt") -ErrorAction SilentlyContinue
if ($Mode -eq "det") {
    $dc = & python -I dc2_analyze.py --mode det-check 2>&1 | Out-String
    Write-Output $dc
}
Write-Output "run_dc2.ps1 -Mode $Mode finished."
