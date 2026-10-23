<#
.SYNOPSIS
  Scope-lock fixtures for run_b2.ps1 (no GAUSS job runs; every case uses
  -DryRun or is refused before the plan is built, in temporary results
  directories outside the repository). Prints PASS/FAIL per check and
  "ALL N CHECKS PASSED".

  Checks: S1/S2/K refused without the authorization line (or, if a
  committed AUTHORIZATION.txt already authorizes a stage, refused on the
  stage prerequisite instead); S1 refused without a passed S0; S2 and K
  refused without a passed S1 checkpoint; every E stage refused after an E
  stop; K refused after a K stop; a completed stage is not rerun; the S0
  dry run plans exactly the frozen S0 jobs (inve + 50 reference jobs, 270
  fits) and the whole plan equals the frozen ceilings (E 6390, K 18); an S1
  dry run reuses the S0 reference jobs instead of rerunning them and plans
  exactly the remaining S1 fits; -Smoke refuses a results directory inside
  the repository.
#>
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$drv = Join-Path $here "run_b2.ps1"
$root = Join-Path ([System.IO.Path]::GetTempPath()) ("b2guard_" + [guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Force $root | Out-Null
$script:n = 0; $script:bad = 0
function Check([string]$name, [bool]$ok, [string]$info) {
    $script:n += 1
    if ($ok) { Write-Host "PASS $name" } else { $script:bad += 1; Write-Host "FAIL $name :: $info" }
}
function Run-Driver([string[]]$a) {
    $old = $ErrorActionPreference; $ErrorActionPreference = "Continue"
    try { $out = & powershell -NoProfile -ExecutionPolicy Bypass -File $drv @a 2>&1 | ForEach-Object { "$_" } } finally { $ErrorActionPreference = $old }
    return [pscustomobject]@{ code = $LASTEXITCODE; text = ($out -join "`n") }
}
function New-Res([string]$name, $state, [string[]]$jobIds) {
    $d = Join-Path $root $name
    New-Item -ItemType Directory -Force $d | Out-Null
    if ($state) { ($state | ConvertTo-Json -Depth 5) | Out-File -Encoding utf8 (Join-Path $d "run_state.json") }
    if ($jobIds) { (@("job_id,jtype") + ($jobIds | ForEach-Object { "$_,x" })) | Out-File -Encoding ascii (Join-Path $d "jobs.csv") }
    return $d
}
$authFile = Join-Path $here "AUTHORIZATION.txt"
$authLines = if (Test-Path $authFile) { @(Get-Content $authFile | ForEach-Object { $_.Trim() }) } else { @() }

try {
    foreach ($stg in "S1", "S2", "K") {
        $r = Run-Driver @("-Stage", $stg, "-DryRun", "-ResultsDir", (New-Res "auth$stg" $null $null))
        if ($authLines -contains "AUTHORIZE B2 $stg") {
            Check "authorized $stg still needs its prerequisite" ($r.code -eq 4 -and $r.text -match "B2_REFUSED .*requires a passed") $r.text
        } else {
            Check "$stg refused without authorization" ($r.code -eq 4 -and $r.text -match "B2_REFUSED stage $stg requires the line 'AUTHORIZE B2 $stg'") $r.text
        }
    }
    $r = Run-Driver @("-Stage", "S1", "-Smoke", "-DryRun", "-ResultsDir", (New-Res "s1pre" $null $null))
    Check "S1 refused without passed S0" ($r.code -eq 4 -and $r.text -match "S1 requires a passed S0") $r.text
    foreach ($stg in "S2", "K") {
        $r = Run-Driver @("-Stage", $stg, "-Smoke", "-DryRun", "-ResultsDir", (New-Res "pre$stg" @{ s0_passed = $true } $null))
        Check "$stg refused without S1 checkpoint" ($r.code -eq 4 -and $r.text -match "$stg requires a passed S1 checkpoint") $r.text
    }
    $r = Run-Driver @("-Stage", "S1", "-Smoke", "-DryRun", "-ResultsDir", (New-Res "estop" @{ s0_passed = $true; e_stopped = $true; e_stop_reason = "x" } $null))
    Check "E stage refused after E stop" ($r.code -eq 4 -and $r.text -match "E track stopped") $r.text
    $r = Run-Driver @("-Stage", "K", "-Smoke", "-DryRun", "-ResultsDir", (New-Res "kstop" @{ s0_passed = $true; s1_checkpoint_passed = $true; k_stopped = $true; k_stop_reason = "x" } $null))
    Check "K refused after K stop" ($r.code -eq 4 -and $r.text -match "cell K stopped") $r.text
    $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "s0done" @{ stages_done = @("S0"); s0_passed = $true } $null))
    Check "completed stage not rerun" ($r.code -eq 4 -and $r.text -match "already completed") $r.text
    $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "s0plan" $null $null))
    Check "S0 plan is inve + 50 reference jobs, 270 fits, totals E 6390 K 18" ($r.code -eq 0 -and $r.text -match "stage S0: 51 GAUSS jobs to run, 270 optimized fit starts; plan totals E 6390 \(ceiling 6390\), K 18 \(ceiling 18\)") $r.text
    $s0ids = @("inve-s9") + (1..2 | ForEach-Object { "gout-s9-r$_", "mout-s9-r$_", "mwarp-s9-r$_", "gcrn-s9-r$_", "mcrn-s9-r$_" })
    $r = Run-Driver @("-Stage", "S1", "-Smoke", "-DryRun", "-ResultsDir", (New-Res "s1reuse" @{ s0_passed = $true } $s0ids))
    Check "S1 reuses S0 reference jobs (smoke: 0 new jobs, 6 reused)" ($r.code -eq 0 -and $r.text -match "stage S1: 0 GAUSS jobs to run, 0 optimized fit starts; .* reused rows 6") $r.text
    $r = Run-Driver @("-Stage", "S1", "-Smoke", "-DryRun", "-ResultsDir", (New-Res "s1smokeplan" @{ s0_passed = $true } $null))
    Check "S1 smoke plan without S0 rows reruns nothing extra (6 jobs, 6+18+12 fits)" ($r.code -eq 0 -and $r.text -match "stage S1: 6 GAUSS jobs to run, 36 optimized fit starts") $r.text
    $r = Run-Driver @("-Stage", "S0", "-Smoke", "-DryRun", "-ResultsDir", (Join-Path $here "results_guard_probe"))
    Check "-Smoke refuses an in-repository results directory" ($r.code -ne 0 -and $r.text -match "outside the repository") $r.text
    Check "no in-repository probe directory created" (-not (Test-Path (Join-Path $here "results_guard_probe"))) ""
} finally {
    Remove-Item -Recurse -Force -ErrorAction SilentlyContinue $root
}
if ($script:bad -eq 0) { Write-Host "ALL $($script:n) CHECKS PASSED"; exit 0 }
Write-Host "$($script:bad) CHECKS FAILED"; exit 1
