<#
.SYNOPSIS
  Synthetic control-flow tests of run_t2.ps1 (no GAUSS, no study data).
.DESCRIPTION
  Runs the driver in -Smoke mode with selftest\fake_tgauss.cmd as the GAUSS
  executable and a -TestHooks file that replaces load sampling, sleeping and
  the memory reading, in fresh directories under %TEMP%. Each scenario
  asserts on the driver's exit code, run_state.json, the CSV outputs and
  analyze_t2.py's outcomes. Prints PASS/FAIL per check and a final
  "ALL N CHECKS PASSED" or "N CHECKS FAILED" line.

  powershell -ExecutionPolicy Bypass -File selftest\test_run_t2.ps1
#>
$ErrorActionPreference = "Continue"
$self = Split-Path -Parent $MyInvocation.MyCommand.Path
$t2 = Split-Path -Parent $self
$driver = Join-Path $t2 "run_t2.ps1"
$fake = Join-Path $self "fake_tgauss.cmd"
$root = Join-Path $env:TEMP ("t2_selftest_" + [guid]::NewGuid().ToString("N").Substring(0, 8))
New-Item -ItemType Directory -Force $root | Out-Null
$script:nPass = 0; $script:nFail = 0
$ALL = "N2,N3,ANCHOR3,N4,ANCHOR4"

function Check([bool]$ok, [string]$msg) {
    if ($ok) { $script:nPass++; Write-Host "PASS  $msg" } else { $script:nFail++; Write-Host "FAIL  $msg" }
}
function New-Scenario([string]$name, $spec, [double]$freeGb = 16, [string]$extraHooks = "") {
    $d = Join-Path $root $name
    New-Item -ItemType Directory -Force $d | Out-Null
    $specPath = Join-Path $d "spec.json"
    ($spec | ConvertTo-Json -Depth 5) | Out-File -Encoding ascii $specPath
    $hooks = Join-Path $d "hooks.ps1"
    @"
`$script:GaussPriority = "BelowNormal"
`$script:BaselineFile = Join-Path `$resultsDir "no_calibration_baseline.json"
`$env:T2_DRIVER_PID = "`$PID"
`$env:T2_FAKE_SPEC = "$specPath"
`$env:T2_FAKE_LOAD_FLAG = "$(Join-Path $d 'load.flag')"
function Get-LoadSample {
    if (Test-Path `$env:T2_FAKE_LOAD_FLAG) { return [pscustomobject]@{ other_gauss = `$false; cpu_pct = 90.0; free_gb = 16.0 } }
    return [pscustomobject]@{ other_gauss = `$false; cpu_pct = 5.0; free_gb = 16.0 }
}
function Invoke-Sleep([int]`$sec) { }
function Get-FreeGB { return [double]$freeGb }
$extraHooks
"@ | Out-File -Encoding ascii $hooks
    return [pscustomobject]@{ dir = $d; rd = (Join-Path $d "results"); hooks = $hooks; flag = (Join-Path $d "load.flag") }
}
function Invoke-Driver($sc, [string]$stages = $ALL, [string[]]$extra = @()) {
    $a = @("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", $driver, "-Smoke", "-SmokeStages", $stages, "-ResultsDir", $sc.rd, "-GaussExe", $fake, "-TestHooks", $sc.hooks) + $extra
    $out = & powershell @a 2>&1 | Out-String
    $code = $LASTEXITCODE
    $out | Out-File -Append -Encoding utf8 (Join-Path $sc.dir "driver_console.txt")
    return [pscustomobject]@{ code = $code; out = $out }
}
function Get-St($sc) { return (Get-Content -Raw (Join-Path $sc.rd "run_state.json") | ConvertFrom-Json) }
function Invoke-Analyze($sc) {
    $o = & python -B -I (Join-Path $t2 "analyze_t2.py") --results $sc.rd --smoke 2>&1 | Out-String
    return [pscustomobject]@{ code = $LASTEXITCODE; out = $o }
}

# ---------------------------------------------------------------- 1. happy path, N4 included
$sc = New-Scenario "s1_happy" @{}
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 0) "s1 driver exit 0 (got $($r.code))"
Check ((@($st.stages_done) -join ",") -eq $ALL) "s1 stage order N2,N3,ANCHOR3,N4,ANCHOR4 (got $(@($st.stages_done) -join ','))"
Check ($st.n4_decision.included -eq $true -and $st.n4_decision.free_gb -eq 16) "s1 N4 included on one 16 GB reading"
$runs = @(Import-Csv (Join-Path $sc.rd "runs.csv"))
Check ($runs.Count -eq (3 * 6 * 3 + 3 * 2 * 2)) "s1 runs.csv rows = 3 DGP stages x 3 cells x 6 fits + 2 anchor stages x 3 x 2 (got $($runs.Count))"
$n2 = @($runs | Where-Object { $_.cell_id -like "N2-*q1" } | ForEach-Object { "$($_.arm)$($_.rep)" }) -join ","
Check ($n2 -eq "SHIP1,BFGS1,BFGS2,SHIP2,SHIP3,BFGS3") "s1 fit order SHIP BFGS | BFGS SHIP | SHIP BFGS (got $n2)"
$ld = @(Import-Csv (Join-Path $sc.rd "load.csv"))
Check (@($ld | Where-Object { $_.event -eq "n4_decision" }).Count -eq 1) "s1 load.csv has exactly one n4_decision row"
$log = Get-Content -Raw (Join-Path $sc.rd "run_log.txt")
Check ($log -match "N4 decision: INCLUDED; free memory 16 GB \(single reading\)") "s1 run_log records the N4 decision with its memory reading"
Check ([regex]::Matches($log, "\[ANCHOR3\] stage complete[^\n]*\n[^\n]*N4 decision").Count -eq 1) "s1 N4 decision logged immediately after ANCHOR3 completes"
Check ($log -match "INTERIM LOOK after N2") "s1 interim look after N2"
Check (-not ($log -match "(?i)ratio|speed")) "s1 run_log prints no speed ratio"
Check (-not ($log -match "wall \d")) "s1 run_log prints no wall times (review nit 9)"
$an = Invoke-Analyze $sc
Check ($an.code -eq 0 -and ([regex]::Matches($an.out, "MATERIAL GAIN").Count -eq 3)) "s1 analysis: MATERIAL GAIN for n1 = 2, 3, 4 (fake r = 2)"
$r2 = Invoke-Driver $sc "$ALL"
Check ($r2.code -eq 0) "s1 rerun of a finished study exits 0"
Check (@(Import-Csv (Join-Path $sc.rd "runs.csv")).Count -eq $runs.Count) "s1 rerun adds no runs"

# ---------------------------------------------------------------- 2. N4 excluded on memory
$sc = New-Scenario "s2_n4_excluded" @{} 2.5
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 0) "s2 driver exit 0"
Check ($st.n4_decision.included -eq $false -and $st.n4_decision.reasons -match "free memory 2.5 GB < 4 GB") "s2 N4 excluded: free memory 2.5 GB < 4 GB"
Check ((@($st.stages_done) -join ",") -eq "N2,N3,ANCHOR3") "s2 N4 and ANCHOR4 not run"
$an = Invoke-Analyze $sc
Check ($an.out -match "n1=4: EXCLUDED") "s2 analysis: n1 = 4 EXCLUDED"
# The decision is never retaken: rerun with plenty of memory changes nothing.
$sc.hooks | Out-Null
(Get-Content -Raw $sc.hooks) -replace 'return \[double\]2\.5', 'return [double]64' | Out-File -Encoding ascii $sc.hooks
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($st.n4_decision.included -eq $false -and $st.n4_decision.free_gb -eq 2.5 -and -not (@($st.stages_done) -contains "N4")) "s2 logged N4 decision stands on a later run (never retaken)"

# ---------------------------------------------------------------- 3. load outlier redo (fallback baseline = min of first three jobs)
$idOut = "N2-n12-t120-s7-Horacle-q10"
$sc = New-Scenario "s3_outlier" @{ ref = @{ $idOut = @(2.0, 1.0) }; slow_first = @($idOut) }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -eq 0) "s3 driver exit 0"
$c = $st.cells.$idOut
Check ($c.outlier_first -eq $true -and $c.redone -eq $true -and $c.outlier_redo -eq $false -and $c.attempt_used -eq 2) "s3 outlier (2.0 s > 1.5 x 1.0 s) redone once as attempt 2, redo not an outlier"
$runs = @(Import-Csv (Join-Path $sc.rd "runs.csv"))
Check (@($runs | Where-Object { $_.cell_id -eq $idOut -and $_.kind -eq "redo" }).Count -eq 6) "s3 runs.csv holds the redo's 6 fits (kind redo)"
$an = Invoke-Analyze $sc
$cells = @(Import-Csv (Join-Path $sc.rd "cells.csv"))
$cc = $cells | Where-Object { $_.cell_id -eq $idOut }
Check ([double]$cc.r -eq 2.0 -and $cc.attempt -eq "2") "s3 the redo's timing enters r (first attempt r would be 6.0; got $($cc.r))"
Check ($an.out -match "n1=2: MATERIAL GAIN" -and $an.code -eq 0) "s3 analysis consistent with the driver (no gate mismatch)"
# Redo that is itself an outlier: flagged.
$sc = New-Scenario "s3b_outlier_flag" @{ ref = @{ $idOut = @(2.0, 2.0) } }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($st.cells.$idOut.outlier_redo -eq $true) "s3b redo also an outlier: cell flagged, no second redo"
Check (@(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.cell_id -eq $idOut }).Count -eq 12) "s3b exactly one redo"

# ---------------------------------------------------------------- 4. environmental stop and mandatory resume
$sc = New-Scenario "s4_env_stop" @{ load_flag_after = "N2-n12-t120-s7-Horacle-q10" }
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 3) "s4 environmental stop exits 3 (got $($r.code))"
Check ($st.env_stop.job_id -eq "N2-n12-t120-s7-Horacle-q0.1" -and -not $st.stopped) "s4 env stop before the next unstarted job; not a gate stop"
Check (@(Import-Csv (Join-Path $sc.rd "load.csv") | Where-Object { $_.event -eq "load_wait" }).Count -eq 10) "s4 waited 10 x 60 s steps before the stop"
$an = Invoke-Analyze $sc
Check ($an.code -eq 4 -and -not (Test-Path (Join-Path $sc.rd "cells.csv"))) "s4 analysis refuses while the stop is unresumed (exit 4, no cells.csv)"
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 3 -and @($st.env_stop.attempts).Count -eq 1) "s4 resume attempt while the condition holds: logged as a failed attempt"
Remove-Item $sc.flag
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 0 -and $null -eq $st.env_stop -and @($st.env_stops).Count -eq 1) "s4 resume after the condition clears completes; stop recorded with its cleared time"
Check (@(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.cell_id -eq "N2-n12-t120-s7-Horacle-q10" }).Count -eq 6) "s4 no finished job is rerun on resume"
$an = Invoke-Analyze $sc
Check ($an.code -eq 0) "s4 analysis runs after the resume"

# ---------------------------------------------------------------- 5. crash mid-job: integrity stop, never a silent rerun (review B1)
$idK = "N2-n12-t120-s7-Horacle-q10"
$sc = New-Scenario "s5_crash" @{ kill_driver = @{ $idK = 3 } }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -ne 0 -and $st.job_in_progress.id -eq $idK) "s5 driver killed mid-job; job_in_progress recorded"
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stopped -eq $true -and $st.stop_kind -eq "integrity" -and $st.stop_reason -match "was started and did not finish") "s5 next run: a started job that died is an integrity stop (section 7), not rerun"
Check (@(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.cell_id -eq $idK }).Count -eq 0 -and -not $st.cells.$idK) "s5 no timing of the interrupted job is recorded"
Check (@(Import-Csv (Join-Path $sc.rd "load.csv") | Where-Object { $_.event -eq "interrupted_job" -and $_.job_id -eq $idK }).Count -eq 1) "s5 load.csv records the interrupted job"
$r = Invoke-Driver $sc "N2"
Check ($r.code -eq 2 -and (Get-St $sc).stop_kind -eq "integrity") "s5 a plain rerun stays stopped"
$r = Invoke-Driver $sc "N2" @("-IntegrityRerun", "N2", "-Reason", "selftest crash recovery")
$st = Get-St $sc
Check ($r.code -eq 0 -and $st.run_index -eq 2 -and $st.integrity_failures -eq 1 -and (Test-Path (Join-Path $sc.rd "STOP_integrity_1.txt"))) "s5 recovery only through -IntegrityRerun: stage N2 rerun in full as run index 2"
Check (@(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.run_index -eq "2" }).Count -eq 18) "s5 run index 2 holds the whole stage"
# A second interruption after the integrity rerun reaches the integrity limit.
$sc = New-Scenario "s5b_crash_twice" @{ kill_driver = @{ $idK = 3 }; kill_calls = @{ $idK = @(1, 2) } }
$r = Invoke-Driver $sc "N2"
$r = Invoke-Driver $sc "N2"
$r = Invoke-Driver $sc "N2" @("-IntegrityRerun", "N2", "-Reason", "selftest first recovery")
$st = Get-St $sc
Check ($r.code -ne 0 -and $st.job_in_progress.id -eq $idK -and $st.run_index -eq 2) "s5b killed again during the integrity rerun"
$r = Invoke-Driver $sc "N2"
Check ($r.code -eq 2 -and (Get-St $sc).stop_kind -eq "integrity") "s5b second interruption: integrity stop"
$r = Invoke-Driver $sc "N2" @("-IntegrityRerun", "N2", "-Reason", "selftest second recovery")
Check ($r.code -eq 2 -and (Get-St $sc).stop_kind -eq "integrity-limit") "s5b a second integrity rerun is refused: integrity-limit stop"
# Driver killed during an outlier redo: also an integrity stop, the first attempt is not reused.
$sc = New-Scenario "s5c_crash_in_redo" @{ ref = @{ $idOut = @(2.0, 1.0) }; slow_first = @($idOut); kill_driver = @{ $idOut = 3 }; kill_calls = @{ $idOut = @(2) } }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -ne 0 -and $st.job_in_progress.id -eq $idOut) "s5c driver killed during the outlier redo"
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_kind -eq "integrity" -and $st.stop_reason -match "was started and did not finish") "s5c interrupted redo: integrity stop"

# Re-check R1: -IntegrityRerun accepts only the stage the stop recorded as affected.
$idN3 = "N3-n13-t200-s1001-Horacle-q1"
$sc = New-Scenario "s5d_rerun_affected_only" @{ kill_driver = @{ $idN3 = 3 } }
$r = Invoke-Driver $sc
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_kind -eq "integrity" -and $st.integrity_stage -eq "N3") "s5d interruption during N3: integrity stop records N3 as the affected stage"
$r = Invoke-Driver $sc $ALL @("-IntegrityRerun", "N2", "-Reason", "selftest re-draw attempt")
$st = Get-St $sc
Check ($r.code -ne 0 -and $r.out -match "recorded stage N3 as affected" -and $st.stopped -eq $true -and $st.run_index -eq 1 -and [int]$st.integrity_failures -eq 0) "s5d -IntegrityRerun N2 after an N3 stop is refused, state unchanged (re-check R1)"
$r = Invoke-Driver $sc $ALL @("-IntegrityRerun", "N3", "-Reason", "selftest recovery")
$st = Get-St $sc
Check ($r.code -eq 0 -and $st.run_index -eq 2 -and (@($st.stages_done) -join ",") -eq $ALL -and @(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.stage -eq "N2" -and $_.run_index -eq "2" }).Count -eq 0) "s5d -IntegrityRerun N3 accepted; N2 is not re-drawn"

# ---------------------------------------------------------------- 6. gate stop (E2)
$idG = "N3-n13-t200-s1001-Horacle-q1"
$sc = New-Scenario "s6_gate" @{ dll = @{ $idG = 1e-3 } }
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_kind -eq "gate" -and $st.stop_reason -match "E2") "s6 E2 failure halts the study (gate stop)"
Check ((Get-Content -Raw (Join-Path $sc.rd "STOP.txt")) -match "kind=gate") "s6 STOP.txt written"
Check (-not (@($st.stages_done) -contains "N3") -and @(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.stage -eq "N3" }).Count -eq 6) "s6 no later job ran"
$r = Invoke-Driver $sc
Check ($r.code -eq 2) "s6 a halted study does not restart"
$an = Invoke-Analyze $sc
Check ($an.out -match "n1=2: MATERIAL GAIN" -and $an.out -match "n1=3: NOT EQUIVALENT" -and $an.out -match "n1=4: INCOMPLETE") "s6 analysis: n1=2 MATERIAL, n1=3 NOT EQUIVALENT, n1=4 INCOMPLETE"

# ---------------------------------------------------------------- 7. crash between ANCHOR3's last job and the N4 decision
$sc = New-Scenario "s7_decision_resume" @{} 16 '$script:TestExitAfterJob = "ANCHOR3-n13-t500-s204-Hstatic-q0.1"'
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 9 -and -not $st.n4_decision) "s7 simulated crash after ANCHOR3's last job, before the decision"
(Get-Content -Raw $sc.hooks) -replace '\$script:TestExitAfterJob = .*', '' | Out-File -Encoding ascii $sc.hooks
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 0 -and $st.n4_decision.included -eq $true -and (@($st.stages_done) -join ",") -eq $ALL) "s7 on resume ANCHOR3 is closed (gates, EA), the decision taken automatically, N4 and ANCHOR4 run"
$log = Get-Content -Raw (Join-Path $sc.rd "run_log.txt")
Check (-not ($log -match "ANCHOR3-n13-t500-s204-Hstatic-q0.1 attempt 2")) "s7 no ANCHOR3 job rerun"
Check ([regex]::Matches($log, "\[ANCHOR3\] P0 preflight start").Count -eq 1 -and $log -match "\[ANCHOR3\] all jobs already finished; closing the stage without P0") "s7 ANCHOR3 closed without a second P0 (no GAUSS job left; review nit 2)"

# ---------------------------------------------------------------- 8. budget stop
$sc = New-Scenario "s8_budget" @{} 16 'function Get-JobProjectionSec($job) { if ($job.stage -eq "N3") { return 400 * 60.0 } return 0.0 }'
$r = Invoke-Driver $sc
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_kind -eq "budget") "s8 job projected past 300 min: budget stop"
$an = Invoke-Analyze $sc
Check ($an.out -match "n1=2: MATERIAL GAIN" -and $an.out -match "n1=3: INCOMPLETE") "s8 analysis: n1=3 INCOMPLETE after a budget stop"

# ---------------------------------------------------------------- 9. inadmissible seed replaced by the next reserve
$sc = New-Scenario "s9_reserve" @{ inadmissible = @("2:120:7", "2:120:1101") }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -eq 0 -and $st.seedmaps."N2|2|120"."7" -eq 1102) "s9 seed 7 inadmissible, reserve 1101 inadmissible, mapped to reserve 1102"
$runs = @(Import-Csv (Join-Path $sc.rd "runs.csv"))
Check ($runs[0].seed_study -eq "7" -and $runs[0].seed_used -eq "1102" -and $runs[0].cell_id -like "*-s1102-*") "s9 runs carry seed_study 7 and seed_used 1102"
$sc = New-Scenario "s9b_exhausted" @{ inadmissible = @("2:120:7", "2:120:1101", "2:120:1102") }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_reason -match "reserve seeds exhausted") "s9b exhausted reserves halt the study"

# ---------------------------------------------------------------- 10. GAUSS error is an integrity stop
$sc = New-Scenario "s10_error" @{ error = @("N2-n12-t120-s7-Horacle-q1") }
$r = Invoke-Driver $sc "N2"
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_kind -eq "integrity") "s10 GAUSS error (no T2_DONE): integrity stop"

# ---------------------------------------------------------------- 12. calibration mode (record and baseline)
$sc = New-Scenario "s12_calibration" @{ ref = @{ "CAL-n12-t200-s7901-Horacle-q1" = @(3.0) } } 16 ('function Test-CleanTree([string]$p) { return @() }' + "`n" + 'function Get-ApprovedHarness { return "0123456789abcdef0123456789abcdef01234567" }')
$a = @("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", $driver, "-Calibration", "-ResultsDir", $sc.rd, "-GaussExe", $fake, "-TestHooks", $sc.hooks)
$o = & powershell @a 2>&1 | Out-String
$code = $LASTEXITCODE
$o | Out-File -Encoding utf8 (Join-Path $sc.dir "driver_console.txt")
$rec = Join-Path $sc.rd "calibration_record"
$bl = if (Test-Path (Join-Path $rec "REFERENCE_BASELINE.json")) { Get-Content -Raw (Join-Path $rec "REFERENCE_BASELINE.json") | ConvertFrom-Json } else { $null }
Check ($code -eq 0 -and $bl -and $bl.n_jobs -eq 10 -and [double]$bl.median_ref_s -eq 1.0) "s12 calibration: 10 jobs (7901-7910), baseline = median reference probe (1.0 s)"
Check ((Test-Path (Join-Path $rec "calibration_runs.csv")) -and (Test-Path (Join-Path $rec "calibration_load.csv")) -and (Test-Path (Join-Path $rec "calibration_run_log.txt"))) "s12 calibration record files written"
$cr = @(Import-Csv (Join-Path $sc.rd "runs.csv"))
Check (@($cr | ForEach-Object { [int]$_.seed_used } | Sort-Object -Unique) -join "," -eq "7901,7902,7903,7904,7905,7906,7907,7908,7909,7910") "s12 calibration used seeds 7901-7910 only"
Check (@($cr | Where-Object { $_.kind -eq "redo" }).Count -eq 0) "s12 calibration never redoes (3.0 s probe is reported only)"
Check ($bl.approved_commit -eq "0123456789abcdef0123456789abcdef01234567" -and (Get-St $sc).approved_commit -eq $bl.approved_commit) "s12 calibration records the approved harness commit (review C1)"
# Without an approved review record calibration is refused before any job.
$sc = New-Scenario "s12b_calibration_unapproved" @{} 16 'function Test-CleanTree([string]$p) { return @() }'
$a = @("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", $driver, "-Calibration", "-ResultsDir", $sc.rd, "-GaussExe", $fake, "-TestHooks", $sc.hooks)
$o = & powershell @a 2>&1 | Out-String
$code = $LASTEXITCODE
$o | Out-File -Encoding utf8 (Join-Path $sc.dir "driver_console.txt")
Check ($code -ne 0 -and $o -match "calibration refused" -and -not (Test-Path (Join-Path $sc.rd "runs.csv"))) "s12b calibration without an approved harness review record is refused, no job run (review C1)"

# Re-check nit 2: an existing baseline is never kept or overwritten silently; refused before any job.
$calHooks = 'function Test-CleanTree([string]$p) { return @() }' + "`n" + 'function Get-ApprovedHarness { return "0123456789abcdef0123456789abcdef01234567" }'
function Invoke-Cal($sc, [string[]]$extra = @()) {
    $a = @("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", $driver, "-Calibration", "-ResultsDir", $sc.rd, "-GaussExe", $fake, "-TestHooks", $sc.hooks) + $extra
    $o = & powershell @a 2>&1 | Out-String
    $code = $LASTEXITCODE
    $o | Out-File -Append -Encoding utf8 (Join-Path $sc.dir "driver_console.txt")
    return [pscustomobject]@{ code = $code; out = $o }
}
$sc = New-Scenario "s12c_stale_baseline" @{} 16 $calHooks
New-Item -ItemType Directory -Force (Join-Path $sc.rd "calibration_record") | Out-Null
'{ "median_ref_s": 9.9, "approved_commit": "fedcba9876543210fedcba9876543210fedcba98" }' | Out-File -Encoding ascii (Join-Path $sc.rd "calibration_record\REFERENCE_BASELINE.json")
$r = Invoke-Cal $sc
$bl = Get-Content -Raw (Join-Path $sc.rd "calibration_record\REFERENCE_BASELINE.json") | ConvertFrom-Json
Check ($r.code -ne 0 -and $r.out -match "already exists" -and -not (Test-Path (Join-Path $sc.rd "runs.csv")) -and [double]$bl.median_ref_s -eq 9.9) "s12c calibration with an existing baseline is refused before any job (re-check nit 2)"
# Re-check nit 3: an interrupted calibration recovers with -IntegrityRerun CAL (restart, failed outputs kept).
$idCal = "CAL-n12-t200-s7901-Horacle-q1"
$sc = New-Scenario "s12d_calibration_recovery" @{ kill_driver = @{ $idCal = 3 } } 16 $calHooks
$r = Invoke-Cal $sc
$r = Invoke-Cal $sc
$st = Get-St $sc
Check ($r.code -eq 2 -and $st.stop_kind -eq "integrity" -and $st.integrity_stage -eq "CAL") "s12d interrupted calibration job: integrity stop, affected stage CAL"
$r = Invoke-Cal $sc @("-IntegrityRerun", "CAL", "-Reason", "selftest calibration restart")
$st = Get-St $sc
$bl = if (Test-Path (Join-Path $sc.rd "calibration_record\REFERENCE_BASELINE.json")) { Get-Content -Raw (Join-Path $sc.rd "calibration_record\REFERENCE_BASELINE.json") | ConvertFrom-Json } else { $null }
Check ($r.code -eq 0 -and $st.run_index -eq 2 -and @($st.calibration_restarts).Count -eq 1 -and $bl -and $bl.n_jobs -eq 10 -and (Test-Path (Join-Path $sc.rd "STOP_integrity_1.txt"))) "s12d -IntegrityRerun CAL restarts the calibration and writes the baseline (re-check nit 3)"
Check (@(Import-Csv (Join-Path $sc.rd "runs.csv") | Where-Object { $_.run_index -eq "2" } | ForEach-Object { $_.cell_id } | Sort-Object -Unique).Count -eq 10) "s12d the restart reruns all ten calibration jobs"

# ---------------------------------------------------------------- 13. clean-tree check sees renames and ignored files (review nit 10)
$sc = New-Scenario "s13_cleantree" @{} 16 ('$out = Join-Path $env:T2_SELFTEST_DIR "clean.txt"' + "`n" +
    '$a = Test-CleanTree "dev/experiments/tvp_speed_t2/results/" ("R  other/y" + [char]0 + "dev/experiments/tvp_speed_t2/results/x" + [char]0 + "!! dev/experiments/tvp_speed_t2/results/ok.csv" + [char]0 + "!! build/junk.obj" + [char]0)' + "`n" +
    '@($a) -join "|" | Out-File -Encoding ascii $out; exit 0')
$env:T2_SELFTEST_DIR = $sc.dir
$r = Invoke-Driver $sc "N2"
$cl = if (Test-Path (Join-Path $sc.dir "clean.txt")) { (Get-Content -Raw (Join-Path $sc.dir "clean.txt")).Trim() } else { "" }
Check ($cl -match "other/y" -and $cl -match "build/junk.obj" -and -not ($cl -match "ok\.csv")) "s13 a rename out of the results area and an ignored file outside it are flagged; ignored results files are not (got '$cl')"

# ---------------------------------------------------------------- 14. budget counts the load check, excludes only waits (review nit 1)
$cnt14 = Join-Path $root "s14_count.txt"
$sc = New-Scenario "s14_budget_check" @{} 16 ('function Get-LoadSample { Add-Content "' + $cnt14 + '" "1"; Start-Sleep -Seconds 3; return [pscustomobject]@{ other_gauss = $false; cpu_pct = 5.0; free_gb = 16.0 } }')
$r = Invoke-Driver $sc "N2"
$nChk = @(Get-Content $cnt14).Count
$st = Get-St $sc
# One invocation, so the budget should equal the wall span since the budget
# clock started (no waits here); excluding the checks would leave it short by 3 s x nChk.
$span = ((Get-Item (Join-Path $sc.rd "run_state.json")).LastWriteTime - [datetime]::Parse($st.budget_start)).TotalSeconds
$short = $span - [double]$st.budget_used_s
Check ($r.code -eq 0 -and $nChk -ge 3 -and $short -lt 0.5 * 3 * $nChk) "s14 $nChk clean load checks of 3 s each are counted in the budget (span $([math]::Round($span,1)) s, budget short by $([math]::Round($short,1)) s)"

# ---------------------------------------------------------------- 11. mode refusals
$o = & powershell -NoProfile -ExecutionPolicy Bypass -File $driver -TestHooks (Join-Path $root "s1_happy\hooks.ps1") 2>&1 | Out-String
Check ($LASTEXITCODE -ne 0 -and $o -match "TestHooks is allowed only with -Smoke") "s11 -TestHooks refused in study mode"
$o = & powershell -NoProfile -ExecutionPolicy Bypass -File $driver -Smoke 2>&1 | Out-String
Check ($LASTEXITCODE -ne 0 -and $o -match "requires -ResultsDir") "s11 -Smoke without -ResultsDir refused"
$o = & powershell -NoProfile -ExecutionPolicy Bypass -File $driver -Smoke -ResultsDir (Join-Path $t2 "results_smoke") 2>&1 | Out-String
Check ($LASTEXITCODE -ne 0 -and $o -match "must be outside") "s11 -Smoke -ResultsDir inside the T2 directory refused"

Write-Host ""
Write-Host "scenario directories: $root"
if ($script:nFail -eq 0) { Write-Host "ALL $($script:nPass) CHECKS PASSED"; exit 0 }
Write-Host "$($script:nFail) CHECKS FAILED"; exit 1
