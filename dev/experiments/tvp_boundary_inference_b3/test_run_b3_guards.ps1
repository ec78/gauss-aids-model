<#
.SYNOPSIS
  Scope-lock fixtures for run_b3.ps1 (no GAUSS job runs; every case uses
  -DryRun or is refused before the plan is built, in temporary results
  directories outside the repository). Prints PASS/FAIL per check and
  "ALL N CHECKS PASSED".

  Checks: every stage not authorized in AUTHORIZATION.txt is refused (an
  authorized S1..S4 is still refused on its prerequisite); the S0 dry run
  plans exactly the frozen S0 jobs (INV-E-lite + 15 G-EQ jobs, 105 fits)
  and the whole plan equals the frozen ceiling (14,625: S1 3,720, S2-S4
  3,600 each, 2,400 study jobs); a stopped track refuses S0; a completed
  stage is not rerun; recorded jobs are never planned again; a started
  session needs -Continue (after a session cap) or -Resume (after a host
  kill) and each is refused in the wrong situation; -Resume and -Continue
  are exclusive.
#>
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$drv = Join-Path $here "run_b3.ps1"
$root = Join-Path ([System.IO.Path]::GetTempPath()) ("b3guard_" + [guid]::NewGuid().ToString("N"))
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
    foreach ($stg in "S0", "S1", "S2", "S3", "S4") {
        $r = Run-Driver @("-Stage", $stg, "-DryRun", "-ResultsDir", (New-Res "auth$stg" $null $null))
        if ($authLines -contains "AUTHORIZE B3 $stg") {
            if ($stg -eq "S0") {
                Check "authorized S0 dry run plans 16 jobs / 105 fits; plan 14,625 = S0 105 + S1 3,720 + 3 x 3,600" ($r.code -eq 0 -and $r.text -match "B3 stage S0: 16 GAUSS jobs to run, 105 optimized fit starts; plan total 14625 \(ceiling 14625; jobs/fits by stage: S0 16/105, S1 600/3720, S2 600/3600, S3 600/3600, S4 600/3600\)") $r.text
                Check "S0 plan is INV-E-lite + G-EQ mout/mwarp/moracle r 1..5 (slot 1, floor arm on G-EQ mout)" ($r.text -match "inve-s1\s+inve" -and $r.text -match "geq-mout-s1-r5\s+geq-mout\s+slot 1 r\s+5 fits 9" -and $r.text -match "geq-moracle-s1-r1\s+geq-moracle\s+slot 1 r\s+1 fits 6" -and $r.text -notmatch "(?m)^\s+mout-s") $r.text
            } else {
                Check "authorized $stg still needs its prerequisite" ($r.code -eq 4 -and $r.text -match "B3_REFUSED .*requires a (passed|completed)") $r.text
            }
        } else {
            Check "$stg refused without authorization" ($r.code -eq 4 -and $r.text -match "B3_REFUSED stage $stg requires the line 'AUTHORIZE B3 $stg'") $r.text
        }
    }
    if ($authLines -contains "AUTHORIZE B3 S0") {
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "stopped" @{ stopped = $true; stop_reason = "x" } $null))
        Check "stopped track refuses S0" ($r.code -eq 4 -and $r.text -match "B3 track stopped") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "s0done" @{ stages_done = @("S0"); s0_passed = $true } $null))
        Check "completed stage not rerun" ($r.code -eq 4 -and $r.text -match "already completed") $r.text
        $ids = @("inve-s1") + (1..5 | ForEach-Object { "geq-mout-s1-r$_", "geq-mwarp-s1-r$_", "geq-moracle-s1-r$_" })
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "s0rec" $null $ids))
        Check "recorded jobs are never planned again (0 jobs, 16 recorded)" ($r.code -eq 0 -and $r.text -match "stage S0: 0 GAUSS jobs to run, 0 optimized fit starts; .* already recorded 16") $r.text
        $sess = @{ sessions = @(@{ stage = "S0"; restarts = 0; session_min = 1.0; end_reason = $null }) }
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "started" $sess $null))
        Check "started session refused without -Continue/-Resume" ($r.code -eq 4 -and $r.text -match "already contain a started S0 session") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Continue", "-ResultsDir", (New-Res "cont" $sess $null))
        Check "-Continue refused unless the session ended at the cap" ($r.code -eq 4 -and $r.text -match "-Continue requires") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Resume", "-ResultsDir", (New-Res "resok" $sess $null))
        Check "-Resume accepted for an interrupted session (dry run)" ($r.code -eq 0 -and $r.text -match "B3 stage S0:") $r.text
        $capped = @{ sessions = @(@{ stage = "S0"; restarts = 0; session_min = 240.5; end_reason = "session_cap" }) }
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Resume", "-ResultsDir", (New-Res "res" $capped $null))
        Check "-Resume refused for a session that ended at the cap" ($r.code -eq 4 -and $r.text -match "-Resume requires") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Continue", "-ResultsDir", (New-Res "contok" $capped $null))
        Check "-Continue accepted after a session cap (dry run)" ($r.code -eq 0 -and $r.text -match "B3 stage S0:") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Resume", "-Continue", "-ResultsDir", (New-Res "both" $null $null))
        Check "-Resume and -Continue are exclusive" ($r.code -ne 0 -and $r.text -match "exclusive") $r.text
    }
} finally {
    Remove-Item -Recurse -Force -ErrorAction SilentlyContinue $root
}
if ($script:bad -eq 0) { Write-Host "ALL $($script:n) CHECKS PASSED"; exit 0 }
Write-Host "$($script:bad) CHECKS FAILED"; exit 1
