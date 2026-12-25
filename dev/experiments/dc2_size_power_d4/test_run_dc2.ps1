<#
test_run_dc2.ps1 -- tests of the runner's decision logic
(dc2_runner_lib.ps1): projection, the -PowerR 500 trigger, the order of the
after-cell checks (cap projection at the interim look), integrity reruns
and the two-failure stop, and the remainder declaration. No GAUSS, no file
written.

  powershell -ExecutionPolicy Bypass -File test_run_dc2.ps1
#>
$ErrorActionPreference = "Stop"
. (Join-Path (Split-Path -Parent $MyInvocation.MyCommand.Path) "dc2_runner_lib.ps1")
$script:n = 0; $script:fail = 0
function Check([bool]$cond, [string]$label) {
    $script:n++
    if ($cond) { Write-Output "PASS  $label" } else { Write-Output "FAIL  $label"; $script:fail++ }
}
$ts = "2026-12-25T10:00:00"

# ---------------------------------------------------------- cells, prediction
$all = Get-AllCells
Check ($all.Count -eq 219) "219 cells"
$tot = 0; foreach ($c in $all) { $tot += Get-CellR $c 1000 }
Check ($tot -eq 258000) "258,000 replications at power R 1000"
$pred = 0.0; foreach ($c in $all) { $pred += Get-Predicted $c 1000 }
Check ([math]::Abs($pred / 3600 - 1.4) -lt 0.1) ("s10.2 prediction about 1.4 h (got {0:F2} h)" -f ($pred / 3600))
Check ([math]::Abs((Get-Predicted 101 1000) - 15) -lt 0.01) "cell 101 predicted 15 s"

# ---------------------------------------------------------- projection
$l = @("$ts CELL-COMPLETE c=101 sec=30.000 rows=2000 mode=study")
$pj = Get-Projection $l 1000
Check ([math]::Abs($pj.elapsed - 30) -lt 1e-9) "elapsed = logged study cell time"
Check ([math]::Abs($pj.projected - ($pred * 2)) -lt 1e-6) "projection scales the prediction by elapsed/predicted (x2)"
$l2 = $l + @("$ts CELL-COMPLETE c=101 sec=999.000 rows=2 mode=det", "$ts CELL-COMPLETE c=101 sec=999.000 rows=5 mode=smoke")
Check ((Get-Projection $l2 1000).elapsed -eq 30) "det and smoke CELL-COMPLETE lines are not study time"
$l3 = $l + @("$ts INTEGRITY c=102 mode=study sec=12.500 manifest=abc harness ended without DONE")
Check ([math]::Abs((Get-Projection $l3 1000).elapsed - 42.5) -lt 1e-9) "failed study attempts count toward elapsed time"
$l4 = $l + @("$ts INTERRUPTION c=102 mode=study incomplete cell file moved")
Check ((Get-Projection $l4 1000).elapsed -eq 30) "interruptions are not timed"

# ---------------------------------------------------------- after-cell order
$over = @{ elapsed = 100; projected = 7 * 3600 }
$under = @{ elapsed = 100; projected = 2 * 3600 }
Check ((Get-AfterCellAction 101 $over 1000 $false) -eq "stop-r500") "projection over the cap is acted on at the interim look (cell 101)"
Check ((Get-AfterCellAction 101 $under 1000 $false) -eq "interim") "cell 101 under the cap: interim stop"
Check ((Get-AfterCellAction 150 $over 500 $false) -eq "stop-revision") "over the cap with R = 500: revision"
Check ((Get-AfterCellAction 201 $over 1000 $false) -eq "continue") "no R decision from cell 201 on"
$capd = @{ elapsed = 6 * 3600 + 1; projected = 7 * 3600 }
Check ((Get-AfterCellAction 250 $capd 1000 $false) -eq "pause") "6 h of cell time: pause"
Check ((Get-AfterCellAction 250 $capd 1000 $true) -eq "continue") "-ContinueAfterCap continues"

# ---------------------------------------------------------- -PowerR 500
Check ((Test-PowerRDrop @()) -ne "") "-PowerR 500 refused without a logged trigger"
Check ((Test-PowerRDrop @("$ts PROJECTION after c=101 elapsed=1s projected_total=99999s")) -ne "") "a PROJECTION line alone is not the trigger"
Check ((Test-PowerRDrop @("$ts STOP projection over the 6 h cap before cell 201 (after c=101): restart with -PowerR 500")) -eq "") "-PowerR 500 allowed after the logged trigger"

# ---------------------------------------------------------- integrity reruns
$li = @("$ts CELL-COMPLETE c=101 sec=30.000 rows=2000 mode=study",
        "$ts INTEGRITY c=102 mode=study sec=5.000 manifest=aaa G-ID violation")
$ev = Get-CellLastEvent $li 102 "study"
Check ($ev.event -eq "INTEGRITY" -and $ev.manifest -eq "aaa") "last event of the failed cell is INTEGRITY with its manifest head"
Check ((Get-CellLastEvent $li 102 "det").event -eq "") "events are per mode"
Check ((Get-CellLastEvent $li 10 "study").event -eq "") "cell numbers match exactly (c=10 is not c=101/102)"
Check ((Get-RestartAction $ev $true "aaa" $false) -like "refuse:*") "restart after INTEGRITY with an unchanged manifest is refused"
Check ((Get-RestartAction $ev $false "aaa" $false) -like "refuse:*") "refused even without a .tmp"
Check ((Get-RestartAction $ev $true "bbb" $false) -eq "integrity-rerun") "new pre-run manifest: integrity rerun"
Check ((Get-RestartAction $ev $true "aaa" $true) -like "refuse:*DIAGNOSIS*") "-AfterIntegrityFix without a DIAGNOSIS line is refused (review N3-1)"
$ldg = $li + @("$ts DIAGNOSIS c=102 timeout from memory pressure on the shared machine; no harness file changed")
$evd = Get-CellLastEvent $ldg 102 "study"
Check ($evd.diagnosed -and (Get-RestartAction $evd $true "aaa" $true) -eq "integrity-rerun") "-AfterIntegrityFix after a DIAGNOSIS c=N line: integrity rerun"
Check (-not (Get-CellLastEvent ($li + @("$ts DIAGNOSIS c=10 other cell")) 102 "study").diagnosed) "a DIAGNOSIS line for another cell does not count"
Check (-not (Get-CellLastEvent ($li + @("$ts DIAGNOSIS c=102")) 102 "study").diagnosed) "an empty DIAGNOSIS line does not count"
Check (-not (Get-CellLastEvent (@("$ts DIAGNOSIS c=102 early note") + $li) 102 "study").diagnosed) "a DIAGNOSIS line before the failure does not count"
$ldg2 = $ldg + @("$ts INTEGRITY-RERUN c=102 mode=study manifest=aaa (-AfterIntegrityFix: x)", "$ts INTEGRITY c=102 mode=study sec=1.000 manifest=aaa timeout")
Check ((Get-RestartAction (Get-CellLastEvent $ldg2 102 "study") $true "aaa" $true) -like "refuse:*") "a new INTEGRITY failure needs a new DIAGNOSIS line"
$lr = $li + @("$ts INTEGRITY-RERUN c=102 mode=study manifest=bbb (new pre-run manifest)")
Check ((Get-CellLastEvent $lr 102 "study").event -eq "INTEGRITY-RERUN") "INTEGRITY-RERUN supersedes INTEGRITY"
Check ((Get-RestartAction (Get-CellLastEvent $lr 102 "study") $true "bbb" $false) -eq "interruption") "a .tmp after the rerun started is an interruption"
Check ((Get-RestartAction (Get-CellLastEvent $li 103 "study") $true "aaa" $false) -eq "interruption") "a .tmp with no failure logged is an interruption"
Check ((Get-RestartAction (Get-CellLastEvent $li 103 "study") $false "aaa" $false) -eq "run") "nothing pending: run"

# ---------------------------------------------------------- two-failure stop
Check ((Get-IntegrityCount $li) -eq 1) "one integrity failure counted"
$l2f = $lr + @("$ts INTEGRITY G-ID cell=110 r=5 seed=31100005 v1HandRel=1",
               "$ts INTEGRITY c=110 mode=study sec=1.000 manifest=bbb G-ID violation")
Check ((Get-IntegrityCount $l2f) -eq 2) "harness G-ID detail lines and INTEGRITY-RERUN lines are not double-counted; two failures"
Check ((Get-IntegrityCount ($li + @("G-DET FAIL c=136: r=1 ivPartialF"))) -eq 2) "a G-DET FAIL counts as an integrity failure"

# ---------------------------------------------------------- remainder
Check (-not (Test-DeclareRemainder @())) "-DeclareRemainderNotRun refused without a PAUSE"
Check (Test-DeclareRemainder @("$ts PAUSE 6 h of cell time reached after c=250; continuing is the default")) "-DeclareRemainderNotRun allowed after a PAUSE"


# ---------------------------------------------------------- closed run is terminal (review R2-1)
$pause = @("$ts CELL-COMPLETE c=250 sec=30.000 rows=1000 mode=study", "$ts PAUSE 6 h of cell time reached after c=250; continuing is the default")
Check ((Test-RunClosed $pause) -eq "") "a PAUSE alone does not close the run (continuing stays possible)"
$decl = $pause + @("$ts DECISION remaining cells never run (owner, section 9.3 N1): unfinished gated cells are not assessable")
Check ((Test-RunClosed $decl) -ne "") "DECISION remaining cells never run closes the run (study, det and -ContinueAfterCap refused)"
Check ((Test-RunClosed ($decl + @("$ts DECISION continue after the 6 h cap (owner decides when, section 9.3 N1)"))) -ne "") "a later continue decision does not reopen it"
Check ((Test-RunClosed @("$ts STOPPED-REVISION two integrity failures logged")) -ne "") "STOPPED-REVISION closes the run"
Check ((Test-RunClosed @("G-DET PASS cells=101,136,143,201,380")) -ne "") "a latest G-DET PASS closes the run"
Check ((Test-RunClosed @("$ts INTEGRITY-RERUN c=110 mode=study manifest=b (-AfterIntegrityFix: no STOPPED-REVISION, no DECISION remaining cells never run, no G-DET PASS)")) -eq "") "closing words inside a reason text do not close the run"

# ---------------------------------------------------------- G-DET FAIL and its rerun (review R2-2)
$gf = @("$ts CELL-COMPLETE c=380 sec=30.000 rows=1000 mode=study", "G-DET FAIL c=136: r=1 ivPartialF: 1 != 2; c=201: r=1000 v1Stat: 3 != 4")
Check ((Test-RunClosed $gf) -eq "") "a first G-DET FAIL does not close the run"
$g = Get-GdetState $gf
Check ($g.latest -eq "FAIL" -and (($g.failCells -join ',') -eq "136,201") -and -not $g.rerunDone) "G-DET FAIL cells parsed (136, 201)"
Check ((Test-RerunCells $gf @(136, 201)) -eq "") "-RerunCells allowed for exactly the failed cells"
Check ((Test-RerunCells $gf @(136)) -ne "") "-RerunCells refused for a subset"
Check ((Test-RerunCells $gf @(136, 201, 101)) -ne "") "-RerunCells refused for a cell G-DET did not name"
Check ((Test-RerunCells @("G-DET PASS cells=101,136,143,201,380") @(136)) -ne "") "-RerunCells refused without a G-DET FAIL"
Check ((Test-DetStart $gf) -ne "") "-Mode det refused while the G-DET FAIL cells are not rerun"
$gr = $gf + @("$ts INTEGRITY-RERUN c=136 mode=study manifest=aaa (gdet-rerun after the last G-DET FAIL: diagnosis); moved x",
              "$ts INTEGRITY-RERUN c=201 mode=study manifest=aaa (gdet-rerun after the last G-DET FAIL: diagnosis); moved y")
Check ((Get-GdetState $gr).rerunDone) "the logged rerun is recognised"
Check ((Get-IntegrityCount $gr) -eq 1) "the rerun lines are not counted as further integrity failures"
Check ((Test-RerunCells $gr @(136, 201)) -ne "") "-RerunCells refused a second time for the same G-DET FAIL"
Check ((Test-DetStart $gr) -eq "") "-Mode det allowed after the rerun"
Check ((Test-RunClosed ($gr + @("G-DET PASS cells=101,136,143,201,380"))) -ne "") "G-DET PASS after the rerun closes the run"
$g2 = $gr + @("G-DET FAIL c=136: r=1 ivPartialF: 1 != 3")
Check ((Get-IntegrityCount $g2) -ge 2) "a second G-DET FAIL is the second integrity failure (two-failure stop)"

# ---------------------------------------------------------- G-COMPAT from this directory (run-start defect)
Push-Location (Split-Path -Parent $MyInvocation.MyCommand.Path)
try {
    Check (Test-GCompat "f0769dff6ba3d0d53314679aaa1dd9ed984125f4" "HEAD") "G-COMPAT holds for HEAD when run from this directory (additions only under it)"
    Check (-not (Test-GCompat "f0769dff6ba3d0d53314679aaa1dd9ed984125f4" "f0769dff6ba3d0d53314679aaa1dd9ed984125f4~1")) "G-COMPAT detects a difference outside this directory (freeze commit vs its parent)"
} finally { Pop-Location }

# ---------------------------------------------------------- run_dc2.ps1 end to end (review R2-1, R2-2)
# The run-log refusals come before any GAUSS, git or manifest check, so the
# real runner is run here on a scratch copy with a prepared out/run_log.txt.
# Every case must be refused and must leave the log unchanged.
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$scratch = Join-Path ([IO.Path]::GetTempPath()) ("dc2_runner_e2e_" + [guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Force (Join-Path $scratch "out") | Out-Null
Copy-Item (Join-Path $here "run_dc2.ps1"), (Join-Path $here "dc2_runner_lib.ps1") $scratch
function Invoke-Runner([string[]]$log, [string[]]$runnerArgs) {
    $p = Join-Path $scratch "out\run_log.txt"
    Set-Content -Path $p -Value $log -Encoding ascii
    $ErrorActionPreference = "Continue"   # the runner's refusal is a stderr throw
    $o = & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $scratch "run_dc2.ps1") @runnerArgs 2>&1 | Out-String
    $after = [string[]](Get-Content $p)
    return @{ out = $o; same = ((Compare-Object $log $after) -eq $null) }
}
try {
    $r = Invoke-Runner $decl @("-Mode", "study", "-StudyRun", "-ContinueAfterCap")
    Check ($r.out -match 'the run is closed' -and $r.same) "runner: -ContinueAfterCap refused after DECISION remaining cells never run (log unchanged)"
    $r = Invoke-Runner $decl @("-Mode", "study", "-StudyRun")
    Check ($r.out -match 'the run is closed' -and $r.same) "runner: plain study run refused after the remainder decision"
    $r = Invoke-Runner $decl @("-Mode", "det", "-StudyRun")
    Check ($r.out -match 'the run is closed' -and $r.same) "runner: det run refused after the remainder decision"
    $r = Invoke-Runner $gf @("-Mode", "det", "-StudyRun")
    Check ($r.out -match '-Mode det refused' -and $r.same) "runner: det refused after a first G-DET FAIL whose cells are not rerun"
    $r = Invoke-Runner $gf @("-Mode", "study", "-StudyRun")
    Check ($r.out -match 'G-DET FAIL is pending' -and $r.same) "runner: study run without -RerunCells refused while a G-DET FAIL is pending"
    $r = Invoke-Runner $gf @("-Mode", "study", "-StudyRun", "-RerunCells", "136", "-Reason", "x")
    Check ($r.out -match 'RerunCells refused' -and $r.same) "runner: -RerunCells refused for a subset of the failed cells"
    $r = Invoke-Runner $gf @("-Mode", "study", "-StudyRun", "-RerunCells", "136,201")
    Check ($r.out -match 'needs -Reason' -and $r.same) "runner: -RerunCells needs -Reason"
    $r = Invoke-Runner ($pause + $gf) @("-Mode", "study", "-StudyRun", "-DeclareRemainderNotRun", "-Reason", "x")
    Check ($r.out -match 'DeclareRemainderNotRun refused' -and $r.same) "runner: -DeclareRemainderNotRun cannot close a run with a pending G-DET FAIL"
    $r = Invoke-Runner @("G-DET PASS cells=101,136,143,201,380") @("-Mode", "study", "-StudyRun", "-RerunCells", "136", "-Reason", "x")
    Check ($r.out -match 'the run is closed' -and $r.same) "runner: nothing reruns after G-DET PASS"

    # Start-GdetRerun: the files of exactly the failed cells move to aborted/
    # and the log then allows -Mode det and not a second rerun
    $o = Join-Path $scratch "out"
    foreach ($sd in @("cells", "determinism", "aborted")) { New-Item -ItemType Directory -Force (Join-Path $o $sd) | Out-Null }
    foreach ($c in @(101, 136, 201)) { foreach ($sd in @("cells", "determinism")) { Set-Content (Join-Path $o "$sd\c$c.csv") "x" } }
    Set-Content -Path (Join-Path $o "run_log.txt") -Value $gf -Encoding ascii
    $mv = Start-GdetRerun $o @(201, 136) "aaa" "diagnosis note"
    Check ($mv.Count -eq 4 -and -not (Test-Path "$o\cells\c136.csv") -and -not (Test-Path "$o\determinism\c201.csv") -and (Test-Path "$o\cells\c101.csv") -and (Test-Path "$o\determinism\c101.csv")) "Start-GdetRerun moves the cell and determinism files of exactly the failed cells"
    Check (@(Get-ChildItem "$o\aborted").Count -eq 4) "the moved files are kept in aborted/"
    $after = [string[]](Get-Content "$o\run_log.txt")
    Check ((Get-GdetState $after).rerunDone -and (Test-DetStart $after) -eq "" -and (Test-RerunCells $after @(136, 201)) -ne "") "after Start-GdetRerun: det allowed, a second rerun refused"
    Check ((Get-IntegrityCount $after) -eq 1 -and @($after | Where-Object { $_ -match 'INTEGRITY-RERUN c=(136|201) .*diagnosis note' }).Count -eq 2) "one INTEGRITY-RERUN line per cell with the reason; integrity count unchanged"
} finally {
    Remove-Item -Recurse -Force $scratch -ErrorAction SilentlyContinue
}

Write-Output ""
if ($script:fail -eq 0) { Write-Output "RUNNER TESTS: ALL $($script:n) CHECKS PASSED"; exit 0 }
Write-Output "RUNNER TESTS: $($script:fail) CHECKS FAILED (of $($script:n))"; exit 1
