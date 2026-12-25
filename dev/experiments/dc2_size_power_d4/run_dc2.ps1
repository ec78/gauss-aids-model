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

Stop rules implemented here (section 9.3); the decision logic is in
dc2_runner_lib.ps1 and tested by test_run_dc2.ps1:
  - a harness that ends without its DONE line, a wrong row count, a
    G-ID INTEGRITY line, a seed-guard trip or a per-cell timeout is an
    INTEGRITY failure: logged with the pre-run manifest's git_head, the
    runner stops (the .tmp is kept for diagnosis);
  - a cell whose last event is INTEGRITY is rerun (from r = 1, logged as
    INTEGRITY-RERUN, its .tmp moved to out/aborted/) only after the fix
    produced a new committed pre-run manifest (different git_head), or
    with -AfterIntegrityFix -Reason "<text>" (logged; needs a
    "<timestamp> DIAGNOSIS c=N <text>" line in run_log.txt after the
    failure, review N3-1); otherwise refused;
  - two INTEGRITY failures (G-DET FAIL counts) stop the run for a
    protocol revision (STOPPED-REVISION); the runner then refuses to start;
  - an incomplete cNNN.csv.tmp whose cell did not fail (an external
    interruption) is moved to out/aborted/ and the cell rerun from r = 1;
    logged as INTERRUPTION;
  - projection (section 10.2) written at every cell boundary and acted on
    first, so also at the interim look: over 6 h before cell 201 with power
    R = 1000 the runner stops and must be restarted with -PowerR 500
    (accepted only after that logged trigger, recorded once; size R never
    drops); still over 6 h with R = 500 it stops for a revision;
  - interim look: the study then stops after cell 101 until
    python -I dc2_analyze.py --mode interim has written out/interim.txt;
  - 6 h of logged cell time: the run pauses after the current cell;
    -ContinueAfterCap (the owner's "when", recorded) continues;
    -DeclareRemainderNotRun (after a PAUSE only, before G-DET, recorded)
    closes the run with the remaining cells never run;
  - a closed run (STOPPED-REVISION, DECISION remaining cells never run, or
    a latest G-DET PASS) is terminal: every study and det invocation is
    refused, including -ContinueAfterCap (review R2-1); dc2_analyze.py
    --mode final needs a closed run;
  - G-DET FAIL (an integrity failure, not a close; review R2-2): rerun
    exactly the cells it names with -Mode study -StudyRun -RerunCells
    <cells> -Reason "<diagnosis>" (their cells/ and determinism/ files go
    to out/aborted/, INTEGRITY-RERUN logged, cells rerun from r = 1), then
    -Mode det -StudyRun; a second FAIL stops the run (STOPPED-REVISION).
    These run-log refusals are checked before any GAUSS, git or manifest
    step.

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
    [switch]$AfterIntegrityFix,
    [switch]$DeclareRemainderNotRun,
    [int[]]$RerunCells = @(),
    [string]$Reason = "",
    [int]$CellTimeoutSeconds = 7200
)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
. (Join-Path $here "dc2_runner_lib.ps1")
$tgauss = "C:\gauss26\tgauss.exe"
$FreezeCommit = "f0769dff6ba3d0d53314679aaa1dd9ed984125f4"
$CapSeconds = $Dc2CapSeconds
$SmokeCells = @(101, 104, 113, 125, 136, 141, 142, 143, 201, 205, 261, 321, 380)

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
function Get-LogLines([string]$path) { if (Test-Path $path) { return [string[]](Get-Content $path) } return [string[]]@() }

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
if ($RerunCells.Count -gt 0 -and $Mode -ne "study") { throw "DC2 GUARD: -RerunCells is a study-mode option (the G-DET rerun)." }
$root = if ($Mode -eq "smoke") { "out_smoke" } else { "out" }
$manifestHead = "none"
if ($Mode -ne "smoke") {
    if (-not $StudyRun) { throw "DC2 GUARD: -Mode $Mode needs -StudyRun (and the section 11.3 prerequisites)." }
    # Run-log state checks first (they need no GAUSS, git or manifest; review
    # R2-1/R2-2). A closed run is terminal: no study or det invocation of any
    # kind, including -ContinueAfterCap.
    $lines0 = Get-LogLines (Join-Path $root "run_log.txt")
    $closedWhy = Test-RunClosed $lines0
    if ($closedWhy -ne "") { throw "DC2 GUARD: the run is closed: $closedWhy. No further study or det invocation is allowed." }
    $gdet0 = Get-GdetState $lines0
    if ($Mode -eq "det") {
        $why = Test-DetStart $lines0
        if ($why -ne "") { throw "DC2 GUARD: -Mode det refused: $why." }
    }
    if ($Mode -eq "study") {
        if ($DeclareRemainderNotRun -and $gdet0.latest -ne "") { throw "DC2 GUARD: -DeclareRemainderNotRun refused: G-DET has run, so no cell remains (a G-DET FAIL is handled by -RerunCells)." }
        if ($RerunCells.Count -gt 0) {
            if ($Reason.Trim() -eq "") { throw "DC2 GUARD: -RerunCells needs -Reason (the diagnosis, logged)." }
            $why = Test-RerunCells $lines0 $RerunCells
            if ($why -ne "") { throw "DC2 GUARD: -RerunCells refused: $why." }
        } elseif ($gdet0.latest -eq "FAIL" -and -not $gdet0.rerunDone) {
            throw "DC2 GUARD: a G-DET FAIL is pending; rerun only its cells: -RerunCells $($gdet0.failCells -join ',') -Reason ""<diagnosis>""."
        }
    }
    $others = Get-OtherGauss
    if ($others.Count -gt 0) { throw "DC2 GUARD: another tgauss.exe is running (PID $($others.Id -join ', ')); one study at a time (section 10.2)." }
    & git diff --quiet $FreezeCommit HEAD -- . ':(exclude)dev/experiments/dc2_size_power_d4/' 2>$null
    if ($LASTEXITCODE -ne 0) { throw "DC2 GUARD: G-COMPAT fails: HEAD differs from the freeze commit outside dev/experiments/dc2_size_power_d4/." }
    $dirty = & git status --porcelain -- ':/' ':(exclude,top)dev/experiments/dc2_size_power_d4/'
    if ($dirty) { throw "DC2 GUARD: G-COMPAT fails: uncommitted changes outside dev/experiments/dc2_size_power_d4/." }
    $fz = & python -I ..\dc2_size_power_d2\make_freeze_manifest.py --verify 2>&1 | Out-String
    if ($fz -notmatch 'MANIFEST OK') { throw "DC2 GUARD: the D-C2.2 freeze manifest does not verify.`n$fz" }
    if (-not (Test-Path PRERUN_MANIFEST.json) -or -not (Test-Path make_prerun_manifest.py)) { throw "DC2 GUARD: PRERUN_MANIFEST.json is not written yet (section 11.3 step 2)." }
    # --verify also requires the manifest to be committed and unmodified
    $pm = & python -I make_prerun_manifest.py --verify 2>&1 | Out-String
    if ($pm -notmatch 'PRERUN MANIFEST OK') { throw "DC2 GUARD: the pre-run manifest does not verify.`n$pm" }
    $manifestHead = (Get-Content PRERUN_MANIFEST.json -Raw | ConvertFrom-Json).git_head
    if ($Cells.Count -gt 0 -and $Mode -eq "study") { throw "DC2 GUARD: a study run takes every cell in order; -Cells is for smoke only." }
}
foreach ($d in @($root, "$root\cells", "$root\logs", "$root\aborted", "$root\determinism")) { New-Item -ItemType Directory -Force $d | Out-Null }
$runLog = Join-Path $root "run_log.txt"
$lines = Get-LogLines $runLog

if ($Mode -ne "smoke") {
    if ((Get-IntegrityCount $lines) -ge 2) {
        if (@($lines | Where-Object { $_ -match 'STOPPED-REVISION' }).Count -eq 0) { Write-Log $root "STOPPED-REVISION two integrity failures logged (section 9.3): the protocol needs a revision; block P is not rerun" }
        throw "DC2 GUARD: two integrity failures are logged; the run is stopped for a protocol revision (section 9.3)."
    }
    if (@($lines | Where-Object { $_ -match 'STOPPED-REVISION' }).Count -gt 0) { throw "DC2 GUARD: the run is stopped for a protocol revision (STOPPED-REVISION in run_log.txt)." }
    if ($AfterIntegrityFix -and $Reason.Trim() -eq "") { throw "DC2 GUARD: -AfterIntegrityFix needs -Reason (logged)." }
}

# Recorded one-off decisions (study).
if ($Mode -eq "study") {
    if ($DeclareRemainderNotRun) {
        if (-not (Test-DeclareRemainder $lines)) { throw "DC2 GUARD: -DeclareRemainderNotRun is allowed only after a logged 6 h PAUSE." }
        Write-Log $root "DECISION remaining cells never run (owner, section 9.3 N1): unfinished gated cells are not assessable, unfinished power cells not run. $Reason"
        Write-Output "Recorded: the remaining cells are never run."; exit 0
    }
    if (@($lines | Where-Object { $_ -match 'DECISION power R=500' }).Count -gt 0) { if ($PowerR -ne 500) { throw "DC2 GUARD: power R = 500 was recorded; pass -PowerR 500." } }
    elseif ($PowerR -eq 500) {
        $why = Test-PowerRDrop $lines
        if ($why -ne "") { throw "DC2 GUARD: -PowerR 500 refused: $why." }
        if ((Test-Path "$root\cells\c201.csv") -or (Test-Path "$root\cells\c201.csv.tmp")) { throw "DC2 GUARD: the R reduction happens only before cell 201 starts." }
        Write-Log $root "DECISION power R=500 (section 9.3 projection over the 6 h cap; size R unchanged; r = 1..500 of the same seeds)"
    }
    if ($ContinueAfterCap) { Write-Log $root "DECISION continue after the 6 h cap (owner decides when, section 9.3 N1)" }
}

# G-DET rerun (sections 8.2, 9.3; review R2-2): after a G-DET FAIL only the
# cells whose determinism rows differ are rerun, from r = 1 with the same
# seeds, then -Mode det reruns their determinism seeds and det-check logs a
# new G-DET line (a second FAIL is the second integrity failure).
$gdetRerun = $false; $gdet = Get-GdetState $lines
if ($Mode -eq "study") {
    if ($RerunCells.Count -gt 0) {
        $why = Test-RerunCells $lines $RerunCells   # checked again on the current log
        if ($why -ne "") { throw "DC2 GUARD: -RerunCells refused: $why." }
        Start-GdetRerun $root $RerunCells $manifestHead $Reason
        $gdetRerun = $true
    } elseif ($gdet.latest -eq "FAIL") {
        $gdetRerun = $true   # resume an interrupted G-DET rerun (pending FAIL refused above)
    }
}

# ------------------------------------------------------------- jobs --
if ($Mode -eq "det") {
    foreach ($c in Get-AllCells) { if (-not (Test-Path "$root\cells\c$('{0:d3}' -f $c).csv")) { throw "DC2 GUARD: G-DET runs after all cells complete; c$c is missing." } }
    $jobs = foreach ($c in @(101, 136, 143, 201, 380)) {
        $n = (Get-Content "$root\cells\c$('{0:d3}' -f $c).csv" | Measure-Object -Line).Lines - 1
        @{ c = $c; rs = @(1, $n) }
    }
} else {
    $list = if ($Mode -eq "smoke") { if ($Cells.Count -gt 0) { $Cells } else { $SmokeCells } } elseif ($gdetRerun) { $gdet.failCells } else { Get-AllCells }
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
    $lines = Get-LogLines $runLog
    $act = Get-RestartAction (Get-CellLastEvent $lines $c $Mode) (Test-Path $tmp) $manifestHead ([bool]$AfterIntegrityFix)
    if ($act -like "refuse:*") { throw "DC2 GUARD: cell $c refused: $($act.Substring(7))." }
    if ($act -ne "run") {
        $dest = Join-Path $root ("aborted\$name.{0}.csv.tmp" -f (Get-Date).ToString("yyyyMMddTHHmmss"))
        if (Test-Path $tmp) { Move-Item $tmp $dest } else { $dest = "(no .tmp)" }
        if ($act -eq "integrity-rerun") {
            $how = if ($AfterIntegrityFix) { "-AfterIntegrityFix: $Reason" } else { "new pre-run manifest" }
            Write-Log $root "INTEGRITY-RERUN c=$c mode=$Mode manifest=$manifestHead ($how); failed file moved to $dest; cell rerun from r = 1 with the same seeds"
        } else {
            Write-Log $root "INTERRUPTION c=$c mode=$Mode incomplete cell file moved to $dest; cell rerun from r = 1 with the same seeds"
        }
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
        Write-Log $root ("INTEGRITY c=$c mode=$Mode sec={0:F3} manifest=$manifestHead $why; log $stdout; .tmp kept for diagnosis (section 9.3)" -f $sec)
        if ($Mode -ne "smoke" -and (Get-IntegrityCount (Get-LogLines $runLog)) -ge 2) {
            Write-Log $root "STOPPED-REVISION two integrity failures logged (section 9.3): the protocol needs a revision; block P is not rerun"
            Write-Output "STOPPED: second integrity failure (cell $c, $why): protocol revision needed. See $runLog."
            exit 7
        }
        Write-Output "STOPPED: integrity failure at cell $c ($why). See $runLog."
        exit 2
    }
    Move-Item $tmp $final
    Write-Log $root ("CELL-COMPLETE c=$c sec={0:F3} rows=$rows mode=$Mode" -f $sec)
    Write-Output ("cell {0} done: {1} rows, {2:F1} s" -f $c, $rows, $sec)
    if ($Mode -eq "study" -and -not $gdetRerun) {
        $pj = Get-Projection (Get-LogLines $runLog) $PowerR
        Write-Log $root ("PROJECTION after c=$c elapsed={0:F1}s projected_total={1:F1}s cap={2}s powerR=$PowerR" -f $pj.elapsed, $pj.projected, $CapSeconds)
        switch (Get-AfterCellAction $c $pj $PowerR ([bool]$ContinueAfterCap)) {
            "stop-r500" { Write-Log $root "STOP projection over the 6 h cap before cell 201 (after c=$c): restart with -PowerR 500"; Write-Output "Projection over the cap: restart with -PowerR 500 (the interim look, if pending, is still required)."; exit 4 }
            "stop-revision" { Write-Log $root "STOP projection over the 6 h cap with power R = 500 (after c=$c): protocol revision needed"; Write-Log $root "STOPPED-REVISION projection over the 6 h cap with power R = 500 (section 9.3)"; Write-Output "Projection over the cap even with R = 500: stop for a revision."; exit 5 }
            "interim" { Write-Output "Interim look: run python -I dc2_analyze.py --mode interim (counts, runtime, integrity only), then rerun."; exit 3 }
            "pause" { Write-Log $root "PAUSE 6 h of cell time reached after c=$c; continuing is the default, the owner decides when (-ContinueAfterCap)"; Write-Output "6 h cap reached: paused. Rerun with -ContinueAfterCap when the owner says so."; exit 6 }
        }
    }
}
Remove-Item (Join-Path $here "dc2_job.txt") -ErrorAction SilentlyContinue
if ($Mode -eq "det") {
    $dc = & python -I dc2_analyze.py --mode det-check 2>&1 | Out-String
    Write-Output $dc
    if ($dc -match 'G-DET FAIL' -and (Get-IntegrityCount (Get-LogLines $runLog)) -ge 2) {
        Write-Log $root "STOPPED-REVISION two integrity failures logged (section 9.3): the protocol needs a revision; block P is not rerun"
    }
}
if ($gdetRerun) { Write-Output "G-DET rerun cells complete: run -Mode det -StudyRun next." }
Write-Output "run_dc2.ps1 -Mode $Mode finished."
