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
Check ((Get-RestartAction $ev $true "aaa" $true) -eq "integrity-rerun") "-AfterIntegrityFix: integrity rerun"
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

Write-Output ""
if ($script:fail -eq 0) { Write-Output "RUNNER TESTS: ALL $($script:n) CHECKS PASSED"; exit 0 }
Write-Output "RUNNER TESTS: $($script:fail) CHECKS FAILED (of $($script:n))"; exit 1
