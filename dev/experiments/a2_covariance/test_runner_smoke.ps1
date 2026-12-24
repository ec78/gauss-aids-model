<#
test_runner_smoke.ps1 -- end-to-end harness test of run_a2.ps1 on the smoke
block only (97,000,000 / 97,500,000 + 10,000k + r; never a study seed).
Each scenario writes to its own directory outtest_<name>/ (git-ignored);
check_runner_smoke.py then asserts the outcomes and prints one PASS/FAIL
line per check and ALL N CHECKS PASSED.

GAUSS load: one tgauss process at a time; about 10 minutes in total
(design k = 2 is T = 100; one k = 8 block of 5 replications at T = 3000 is
run twice for the resume test).

  powershell -ExecutionPolicy Bypass -File test_runner_smoke.ps1
  python -I check_runner_smoke.py
#>
param([string[]]$Only = @())
$ErrorActionPreference = "Continue"
$Only = @($Only | ForEach-Object { $_.Split(",") } | Where-Object { $_ -ne "" })
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
$run = Join-Path $here "run_a2.ps1"
$summary = Join-Path $here "outtest_summary.csv"
function Want([string]$s) { return ($Only.Count -eq 0 -or $Only -contains $s) }
if ($Only.Count -eq 0) {
    Get-ChildItem $here -Directory -Filter "outtest_*" | Remove-Item -Recurse -Force
    Set-Content $summary "scenario,step,exitCode"
}
else {
    foreach ($s in $Only) { if (Test-Path (Join-Path $here "outtest_$s")) { Remove-Item -Recurse -Force (Join-Path $here "outtest_$s") } }
    if (-not (Test-Path $summary)) { Set-Content $summary "scenario,step,exitCode" }
    $keep = @(Import-Csv $summary | Where-Object { $Only -notcontains $_.scenario })
    Set-Content $summary "scenario,step,exitCode"
    foreach ($row in $keep) { Add-Content $summary "$($row.scenario),$($row.step),$($row.exitCode)" }
}

New-Item -ItemType Directory -Force (Join-Path $here "outtest_logs") | Out-Null
function StepQ([string]$scen, [string]$step, [string[]]$a) {
    & powershell -ExecutionPolicy Bypass -File $run @a *> (Join-Path $here "outtest_logs\$scen.$step.console.txt")
    Add-Content $summary "$scen,$step,$LASTEXITCODE"
    Write-Host "$scen $step exit $LASTEXITCODE"
}


# 1. clean reference: k = 2 main, k = 2 PB (B = 20), k = 8 main
if (Want "clean") {
    StepQ "clean" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_clean")
    StepQ "clean" "pb" @("-Mode", "smoke", "-Part", "pb", "-K", "2", "-B", "20", "-OutRoot", "outtest_clean", "-SkipPreflight")
    StepQ "clean" "k8" @("-Mode", "smoke", "-K", "8", "-OutRoot", "outtest_clean", "-SkipPreflight")
}

# 2. reproduced abort in the MVP fit of r = 3 -> ABORT, continuation
if (Want "abortmvp") {
    StepQ "abortmvp" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_abortmvp", "-SkipPreflight", "-Hook", "3,1,1")
}

# 3. reproduced abort in the WB fit of r = 2
if (Want "abortwb") {
    StepQ "abortwb" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_abortwb", "-SkipPreflight", "-Hook", "2,2,1")
}

# 4. hang in the MVP fit of r = 4 -> per-fit watchdog (15 s here) -> TIMEOUT
if (Want "hang") {
    StepQ "hang" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_hang", "-SkipPreflight", "-Hook", "4,1,2", "-PerFitSeconds", "15")
}

# 5. PB: reproduced abort at replicate b = 5 of r = 1 (isolated replay of the stream)
if (Want "pbabort") {
    StepQ "pbabort" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_pbabort", "-SkipPreflight")
    StepQ "pbabort" "pb" @("-Mode", "smoke", "-Part", "pb", "-K", "2", "-B", "20", "-OutRoot", "outtest_pbabort", "-SkipPreflight", "-Hook", "5,1,1")
}

# 6. resume: the runner itself is killed during the k = 8 block after two
#    whole replications, then restarted
if (Want "resume") {
    $con = Join-Path $here "outtest_logs\resume.first.console.txt"
    $p = Start-Process -FilePath "powershell" -ArgumentList @("-ExecutionPolicy", "Bypass", "-File", "`"$run`"", "-Mode", "smoke", "-K", "8", "-OutRoot", "outtest_resume", "-SkipPreflight") `
        -WorkingDirectory $here -RedirectStandardOutput $con -RedirectStandardError "$con.err" -NoNewWindow -PassThru
    $seg = Join-Path $here "outtest_resume\smoke\segments\k8_main_b1.s0.txt"
    $t0 = Get-Date
    while (((Get-Date) - $t0).TotalSeconds -lt 600) {
        Start-Sleep -Seconds 2
        if (Test-Path $seg) {
            $fs = [System.IO.File]::Open($seg, "Open", "Read", "ReadWrite"); $txt = (New-Object System.IO.StreamReader($fs)).ReadToEnd(); $fs.Close()
            if (([regex]::Matches($txt, "(?m)^ENDREP,")).Count -ge 2) { break }
        }
    }
    & taskkill /T /F /PID $p.Id | Out-Null
    Add-Content $summary "resume,killed,0"
    Write-Host "resume: runner killed after 2 whole replications"
    StepQ "resume" "restart" @("-Mode", "smoke", "-K", "8", "-OutRoot", "outtest_resume", "-SkipPreflight")
}

# 7. integrity: a non-reproducing abort (hook kind 3) -> integrity failure 1;
#    retire; clean rerun; a second one -> failure 2; then STOPPED-INTEGRITY
if (Want "integ") {
    StepQ "integ" "fail1" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_integ", "-SkipPreflight", "-Hook", "2,1,3")
    StepQ "integ" "blocked" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_integ", "-SkipPreflight")
    StepQ "integ" "retire" @("-Mode", "smoke", "-OutRoot", "outtest_integ", "-Retire", "2", "-Reason", "harness test: hook kind 3 removed")
    StepQ "integ" "rerun" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_integ", "-SkipPreflight")
    StepQ "integ" "fail2" @("-Mode", "smoke", "-K", "8", "-OutRoot", "outtest_integ", "-SkipPreflight", "-Hook", "1,2,3")
    StepQ "integ" "retire2" @("-Mode", "smoke", "-OutRoot", "outtest_integ", "-Retire", "8", "-Reason", "harness test")
    StepQ "integ" "stopped" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_integ", "-SkipPreflight")
}

# 8. seed guards: runner level (block 2 does not exist in smoke) and job level
if (Want "guard") {
    StepQ "guard" "runner" @("-Mode", "smoke", "-K", "2", "-FirstBlock", "2", "-OutRoot", "outtest_guard", "-SkipPreflight")
    New-Item -ItemType Directory -Force (Join-Path $here "jobs"), (Join-Path $here "outtest_guard\smoke") | Out-Null
    $t = (Get-Content -Raw (Join-Path $here "a2_block.template.e")).Replace("__MODE__", "smoke").Replace("__K__", "2").Replace("__RFIRST__", "6").Replace("__RLAST__", "10").Replace("__OUTFILE__", "outtest_guard/smoke/k2_bad.txt").Replace("__CONT__", "0").Replace("__ISO__", "0").Replace("__FORCE__", "{0 0 0}").Replace("__HOOK__", "{0 0 0}")
    [System.IO.File]::WriteAllText((Join-Path $here "jobs\guard_job.e"), $t)
    & C:\gauss26\tgauss.exe -b -x jobs\guard_job.e *> (Join-Path $here "outtest_logs\guard.job.console.txt")
    Remove-Item (Join-Path $here "jobs\guard_job.e")
    Add-Content $summary "guard,job,0"
}

# 9. study modes are refused here (no -StudyRun; conf without a verifying
#    pre-run manifest; test options). No study seed is ever reached.
if (Want "study") {
    StepQ "study" "nostudyrun" @("-Mode", "dev", "-K", "2")
    StepQ "study" "noprerun" @("-Mode", "conf", "-K", "1", "-StudyRun")
    StepQ "study" "testopt" @("-Mode", "dev", "-K", "2", "-StudyRun", "-PerFitSeconds", "10")
}

# 10. stale isolated-rerun file on resume (review P3 finding 2): hang at r 4,
#     per-fit watchdog 15 s; the runner is killed while the isolated rerun
#     runs, then restarted with the same hook: the restarted isolated rerun
#     must run again and time out (92), not read the old file (91)
if (Want "isostale") {
    $con = Join-Path $here "outtest_logs\isostale.first.console.txt"
    $p = Start-Process -FilePath "powershell" -ArgumentList @("-ExecutionPolicy", "Bypass", "-File", "`"$run`"", "-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_isostale", "-SkipPreflight", "-Hook", "4,1,2", "-PerFitSeconds", "15") `
        -WorkingDirectory $here -RedirectStandardOutput $con -RedirectStandardError "$con.err" -NoNewWindow -PassThru
    $isoD = Join-Path $here "outtest_isostale\smoke\iso"
    $t0 = Get-Date
    while (((Get-Date) - $t0).TotalSeconds -lt 600) {
        Start-Sleep -Seconds 1
        if ((Test-Path $isoD) -and @(Get-ChildItem $isoD -File).Count -gt 0) { Start-Sleep -Seconds 3; break }
    }
    & taskkill /T /F /PID $p.Id | Out-Null
    Add-Content $summary "isostale,killed,0"
    StepQ "isostale" "restart" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_isostale", "-SkipPreflight", "-Hook", "4,1,2", "-PerFitSeconds", "15")
}

# 11. abort in the original job but a timeout in the isolated rerun (review
#     finding 12): hook rows "3,1,2;3,1,3" -- the job sees kind 3 (abort),
#     the isolated rerun (kind 3 removed) sees kind 2 (hang) -> different
#     kind = non-reproducing = integrity failure
if (Want "kindmix") {
    StepQ "kindmix" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_kindmix", "-SkipPreflight", "-Hook", "3,1,2;3,1,3", "-PerFitSeconds", "15")
}

# 12. retire several designs tied to one open failure (review finding 4):
#     k 3 clean, k 2 integrity failure, -Retire 2,3, then k 3 is rerun
if (Want "retmulti") {
    StepQ "retmulti" "k3" @("-Mode", "smoke", "-K", "3", "-OutRoot", "outtest_retmulti", "-SkipPreflight")
    StepQ "retmulti" "fail" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_retmulti", "-SkipPreflight", "-Hook", "2,1,3")
    StepQ "retmulti" "retire" @("-Mode", "smoke", "-OutRoot", "outtest_retmulti", "-Retire", "2,3", "-Reason", "harness test: fix touches every design")
    StepQ "retmulti" "rerun3" @("-Mode", "smoke", "-K", "3", "-OutRoot", "outtest_retmulti", "-SkipPreflight")
}

# 13. reproduced abort inside the covariance of r = 3 (review nit 18): the
#     aborts log names the covariance, the row is MVP status 91, ok = 0
if (Want "abortcov") {
    StepQ "abortcov" "k2" @("-Mode", "smoke", "-K", "2", "-OutRoot", "outtest_abortcov", "-SkipPreflight", "-Hook", "3,3,1")
}

# 14. stand-in job guard (review finding 3): the real block template, with
#     a2_interfaces.src replaced by a copy whose _a2CovImpl() returns 0, as a
#     dev job. It must stop at the stand-in guard before the seed guard and
#     before any data. r 6..10 is not a dev block start, so even a broken
#     stand-in guard could not reach a study seed (the seed guard stops it).
if (Want "implguard") {
    New-Item -ItemType Directory -Force (Join-Path $here "jobs"), (Join-Path $here "outtest_implguard\dev") | Out-Null
    $fake = (Get-Content -Raw (Join-Path $here "a2_interfaces.src")) -replace '(proc \(1\) = _a2CovImpl\(\);\s*retp\()1(\);)', '${1}0${2}'
    [System.IO.File]::WriteAllText((Join-Path $here "jobs\implguard_interfaces.src"), $fake)
    $inc = (Get-Content -Raw (Join-Path $here "a2_includes.inc")).Replace("#include a2_interfaces.src;", "#include jobs/implguard_interfaces.src;")
    foreach ($m in @("dev", "smoke")) {
        $t = (Get-Content -Raw (Join-Path $here "a2_block.template.e")).Replace("#include a2_includes.inc;", $inc).Replace("__MODE__", $m).Replace("__K__", "2").Replace("__RFIRST__", "6").Replace("__RLAST__", "10").Replace("__OUTFILE__", "outtest_implguard/dev/k2_bad_$m.txt").Replace("__CONT__", "0").Replace("__ISO__", "0").Replace("__FORCE__", "{0 0 0}").Replace("__HOOK__", "{0 0 0}")
        [System.IO.File]::WriteAllText((Join-Path $here "jobs\implguard_$m.e"), $t)
        & C:\gauss26\tgauss.exe -b -x "jobs\implguard_$m.e" *> (Join-Path $here "outtest_logs\implguard.$m.console.txt")
        Remove-Item (Join-Path $here "jobs\implguard_$m.e")
        Add-Content $summary "implguard,$m,0"
    }
    Remove-Item (Join-Path $here "jobs\implguard_interfaces.src")
}

Write-Host "scenarios done; now: python -I check_runner_smoke.py"
