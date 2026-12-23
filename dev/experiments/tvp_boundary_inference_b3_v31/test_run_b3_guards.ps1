<#
.SYNOPSIS
  Scope-lock and plan fixtures for run_b3.ps1, protocol v3.1 (no GAUSS job
  runs; every case uses -PlanOnly or -DryRun or is refused before anything
  runs, in temporary results directories outside the repository). Prints
  PASS/FAIL per check and "ALL N CHECKS PASSED".

  v1 checks (token "AUTHORIZE B3V31 <stage>"): every stage not authorized in
  AUTHORIZATION.txt is refused (an authorized S1..S4 is still refused on its
  prerequisite); cell K is not a stage; when S0 is authorized, the S0 dry run
  plans exactly the frozen S0 jobs and the whole plan equals the frozen
  ceiling, a stopped track refuses S0, a completed stage is not rerun,
  recorded jobs are never planned again, and -Continue/-Resume are refused
  in the wrong situation and exclusive.

  Amendment A1 checks on the actual study-mode oracle path (-PlanOnly uses
  the driver's own plan builder and the same Get-MissingInputs function as
  its main loop): the v1 if/else form binds $null and the v2 form a real
  empty string array; every expected S1..S4 moracle job is planned, with an
  empty (non-null) dependency list, 0 missing inputs, oracle mode 1 and the
  boot seeds of its unit's mwarp job and of seeds.csv (CRN); mwarp depends
  on its outer job's nq_/a1_ files and resolves them when present; G-EQ
  oracle jobs keep their B2 dependencies; -PlanOnly writes nothing; and,
  when S0 is authorized, a recorded skip is never planned again.
#>
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$drv = Join-Path $here "run_b3.ps1"
$root = Join-Path ([System.IO.Path]::GetTempPath()) ("b3v31guard_" + [guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Force $root | Out-Null
$script:n = 0; $script:bad = 0
function Check([string]$name, [bool]$ok, [string]$info) {
    $script:n += 1
    if ($ok) { Write-Host "PASS $name" } else { $script:bad += 1; Write-Host "FAIL $name :: $(if ($info.Length -gt 600) { $info.Substring(0, 600) } else { $info })" }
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
# One parsed -PlanOnly line per job: id, jtype, slot, r, fits, needs, missing, sseed, oseed, omode.
function Get-Plan([string]$text) {
    $rx = '(?m)^\s+(\S+)\s+(\S+)\s+slot (\d+) r\s+(\d+) fits (\d+) needs=(\S+) missing=(\d+) sseed=(\S+) oseed=(\S+) omode=(\S+)\s*$'
    $out = @{}
    foreach ($m in [regex]::Matches($text, $rx)) {
        $g = $m.Groups
        $out[$g[1].Value] = [pscustomobject]@{ id = $g[1].Value; jtype = $g[2].Value; slot = [int]$g[3].Value; r = [int]$g[4].Value; fits = [int]$g[5].Value;
            needs = $g[6].Value; missing = [int]$g[7].Value; sseed = $g[8].Value; oseed = $g[9].Value; omode = $g[10].Value }
    }
    return $out
}
$authFile = Join-Path $here "AUTHORIZATION.txt"
$authLines = if (Test-Path $authFile) { @(Get-Content $authFile | ForEach-Object { $_.Trim() }) } else { @() }
$seeds = @{}
foreach ($s in Import-Csv (Join-Path $here "seeds.csv")) { if ($s.cell -eq "E") { $seeds["$($s.slot)-$($s.r)"] = $s } }
$b2seeds = @{}
foreach ($s in Import-Csv (Join-Path $here "..\tvp_boundary_inference_b2\seeds.csv")) { if ($s.cell -eq "E" -and $s.hyp -eq "2") { $b2seeds["$($s.slot)-$($s.r)"] = $s } }
$STAGE_R = @{ "S1" = @(1, 50); "S2" = @(51, 100); "S3" = @(101, 150); "S4" = @(151, 200) }

try {
    # ------------------------------------------------------------ scope locks
    foreach ($stg in "S0", "S1", "S2", "S3", "S4") {
        $r = Run-Driver @("-Stage", $stg, "-DryRun", "-ResultsDir", (New-Res "auth$stg" $null $null))
        if ($authLines -contains "AUTHORIZE B3V31 $stg") {
            if ($stg -eq "S0") {
                Check "authorized S0 dry run plans 16 jobs / 105 fits; plan 14,625 = S0 105 + S1 3,720 + 3 x 3,600" ($r.code -eq 0 -and $r.text -match "B3 v3 stage S0: 16 GAUSS jobs to run, 105 optimized fit starts; plan total 14625 \(ceiling 14625; jobs/fits by stage: S0 16/105, S1 600/3720, S2 600/3600, S3 600/3600, S4 600/3600\)") $r.text
            } else {
                Check "authorized $stg still needs its prerequisite" ($r.code -eq 4 -and $r.text -match "B3V3_REFUSED .*requires a (passed|completed)") $r.text
            }
        } else {
            Check "$stg refused without authorization" ($r.code -eq 4 -and $r.text -match "B3V3_REFUSED stage $stg requires the line 'AUTHORIZE B3V31 $stg'") $r.text
        }
    }
    Check "no v1, v2 or v3 token authorizes v3.1" (-not ($authLines | Where-Object { $_ -match '^AUTHORIZE B3(V2|V3)? ' })) ($authLines -join ' | ')
    $r = Run-Driver @("-Stage", "K", "-DryRun", "-ResultsDir", (New-Res "authK" $null $null))
    Check "cell K is not a runnable stage (refused by parameter validation)" ($r.code -ne 0 -and $r.text -match "ValidateSet|does not belong to the set") $r.text

    # ------------------------------------------------------------ A1: the empty-dependency defect itself
    $geq = $false
    $v1form = if ($geq) { @("a", "b") } else { @() }
    [string[]]$v2form = @()
    if ($geq) { $v2form = @("a", "b") }
    Check "root cause: the v1 if/else form yields `$null; the v2 form is a real empty string array" (($null -eq $v1form) -and ($null -ne $v2form) -and ($v2form -is [string[]]) -and ($v2form.Count -eq 0)) "v1 null=$($null -eq $v1form) v2 type=$($v2form.GetType().Name)"

    # ------------------------------------------------------------ A1: study-mode oracle plan (S1..S4)
    foreach ($stg in "S1", "S2", "S3", "S4") {
        $res = New-Res "plan$stg" $null $null
        $r = Run-Driver @("-Stage", $stg, "-PlanOnly", "-ResultsDir", $res)
        $plan = Get-Plan $r.text
        $nfits = if ($stg -eq "S1") { 3720 } else { 3600 }
        Check "$stg -PlanOnly: 600 jobs / $nfits fits, plan total 14,625, runs nothing" ($r.code -eq 0 -and $plan.Count -eq 600 -and $r.text -match "B3V3_PLAN_ONLY stage ${stg}: 600 planned GAUSS jobs, $nfits optimized fit starts; plan total 14625 .*runs nothing and authorizes nothing") $r.text
        $want = @(); foreach ($sl in 1..4) { foreach ($rr in $STAGE_R[$stg][0]..$STAGE_R[$stg][1]) { $want += "moracle-s$sl-r$rr" } }
        $have = @($plan.Values | Where-Object { $_.jtype -eq "moracle" } | ForEach-Object { $_.id })
        Check "$stg plans every expected study moracle job (200, slots 1-4 x r $($STAGE_R[$stg][0])..$($STAGE_R[$stg][1]))" ($have.Count -eq 200 -and @(Compare-Object ($want | Sort-Object) ($have | Sort-Object)).Count -eq 0) "have $($have.Count)"
        $badO = @(); $badW = @(); $badM = @()
        foreach ($sl in 1..4) {
            foreach ($rr in $STAGE_R[$stg][0]..$STAGE_R[$stg][1]) {
                $o = $plan["moracle-s$sl-r$rr"]; $w = $plan["mwarp-s$sl-r$rr"]; $m = $plan["mout-s$sl-r$rr"]; $sd = $seeds["$sl-$rr"]
                if (-not $o -or -not $w -or -not $m -or -not $sd) { $badO += "missing unit s$sl r$rr"; continue }
                if ($o.needs -ne "-" -or $o.missing -ne 0 -or $o.omode -ne "1" -or $o.fits -ne 6 -or $o.sseed -ne $w.sseed -or $o.oseed -ne $w.oseed -or $o.sseed -ne $sd.boot_state -or $o.oseed -ne $sd.boot_obs) { $badO += $o.id }
                if ($w.needs -ne "nq_1_${sl}_2_${rr}_1;a1_1_${sl}_2_${rr}_1" -or $w.missing -ne 2 -or $w.fits -ne 6) { $badW += $w.id }
                $mf = if ($rr -le 10) { 9 } else { 6 }
                if ($m.needs -ne "-" -or $m.missing -ne 0 -or $m.fits -ne $mf -or $m.sseed -ne $sd.outer_state -or $m.oseed -ne $sd.outer_obs) { $badM += $m.id }
            }
        }
        Check "$stg study moracle: empty non-null needs, 0 missing inputs (v1: 1), oracle mode 1, 6 fits, CRN boot seeds = its mwarp = seeds.csv" ($badO.Count -eq 0) ($badO -join ' ')
        Check "$stg mwarp needs its outer job's nq_/a1_ files (2 missing before the outer job runs); mout has no inputs and its outer seeds" ($badW.Count -eq 0 -and $badM.Count -eq 0) (($badW + $badM) -join ' ')
        Check "$stg -PlanOnly wrote nothing to the results directory" (@(Get-ChildItem -Force $res).Count -eq 0) ((Get-ChildItem -Force $res | ForEach-Object Name) -join ' ')
    }
    # Positive control for the same input test: present nq_/a1_ files resolve.
    $res = New-Res "planWork" $null $null
    New-Item -ItemType Directory -Force (Join-Path $res "work") | Out-Null
    foreach ($f in "nq_1_1_2_1_1.fmt", "a1_1_1_2_1_1.fmt") { "x" | Out-File -Encoding ascii (Join-Path $res "work\$f") }
    $plan = Get-Plan (Run-Driver @("-Stage", "S1", "-PlanOnly", "-ResultsDir", $res)).text
    Check "dependency resolution: mwarp-s1-r1 has 0 missing once its inputs exist; mwarp-s1-r2 still 2; moracle-s1-r1 0" ($plan["mwarp-s1-r1"].missing -eq 0 -and $plan["mwarp-s1-r2"].missing -eq 2 -and $plan["moracle-s1-r1"].missing -eq 0) ""
    # S0: G-EQ oracle jobs keep their B2 dependencies, theta_hat mode and B2 boot seeds.
    $r = Run-Driver @("-Stage", "S0", "-PlanOnly", "-ResultsDir", (New-Res "planS0" $null $null))
    $plan = Get-Plan $r.text
    $badG = @()
    foreach ($rr in 1..5) {
        $o = $plan["geq-moracle-s1-r$rr"]; $sd = $b2seeds["1-$rr"]
        if (-not $o -or $o.needs -ne "nq_1_1_2_${rr}_1;a1_1_1_2_${rr}_1" -or $o.omode -ne "0" -or $o.sseed -ne $sd.boot_state -or $o.oseed -ne $sd.boot_obs) { $badG += "r$rr" }
    }
    Check "S0 -PlanOnly: 16 jobs; G-EQ moracle needs nq_/a1_, oracle mode 0, B2 boot seeds" ($r.code -eq 0 -and $plan.Count -eq 16 -and $plan.ContainsKey("inve-s1") -and $badG.Count -eq 0) ($badG -join ' ')

    # ------------------------------------------------------------ state-dependent locks (need an authorized S0)
    if ($authLines -contains "AUTHORIZE B3V31 S0") {
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "stopped" @{ stopped = $true; stop_reason = "x" } $null))
        Check "stopped track refuses S0" ($r.code -eq 4 -and $r.text -match "B3 v3 track stopped") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "s0done" @{ stages_done = @("S0"); s0_passed = $true } $null))
        Check "completed stage not rerun" ($r.code -eq 4 -and $r.text -match "already completed") $r.text
        $ids = @("inve-s1") + (1..5 | ForEach-Object { "geq-mout-s1-r$_", "geq-mwarp-s1-r$_", "geq-moracle-s1-r$_" })
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "s0rec" $null $ids))
        Check "recorded jobs are never planned again (0 jobs, 16 recorded)" ($r.code -eq 0 -and $r.text -match "stage S0: 0 GAUSS jobs to run, 0 optimized fit starts; .* already recorded 16") $r.text
        $d = New-Res "s0skip" $null $null
        @("job_id,stage,reason", "geq-moracle-s1-r1,S0,x") | Out-File -Encoding ascii (Join-Path $d "skipped.csv")
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", $d)
        Check "a recorded skip is never planned again (15 jobs, 1 recorded)" ($r.code -eq 0 -and $r.text -match "stage S0: 15 GAUSS jobs to run, .* already recorded 1" -and $r.text -notmatch "geq-moracle-s1-r1 ") $r.text
        $sess = @{ sessions = @(@{ stage = "S0"; restarts = 0; session_min = 1.0; end_reason = $null }) }
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-ResultsDir", (New-Res "started" $sess $null))
        Check "started session refused without -Continue/-Resume" ($r.code -eq 4 -and $r.text -match "already contain a started S0 session") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Continue", "-ResultsDir", (New-Res "cont" $sess $null))
        Check "-Continue refused unless the session ended at the cap" ($r.code -eq 4 -and $r.text -match "-Continue requires") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Resume", "-ResultsDir", (New-Res "resok" $sess $null))
        Check "-Resume accepted for an interrupted session (dry run)" ($r.code -eq 0 -and $r.text -match "B3 v3 stage S0:") $r.text
        $capped = @{ sessions = @(@{ stage = "S0"; restarts = 0; session_min = 240.5; end_reason = "session_cap" }) }
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Resume", "-ResultsDir", (New-Res "res" $capped $null))
        Check "-Resume refused for a session that ended at the cap" ($r.code -eq 4 -and $r.text -match "-Resume requires") $r.text
        $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Continue", "-ResultsDir", (New-Res "contok" $capped $null))
        Check "-Continue accepted after a session cap (dry run)" ($r.code -eq 0 -and $r.text -match "B3 v3 stage S0:") $r.text
    }
    $r = Run-Driver @("-Stage", "S0", "-DryRun", "-Resume", "-Continue", "-ResultsDir", (New-Res "both" $null $null))
    Check "-Resume and -Continue are exclusive" ($r.code -ne 0 -and $r.text -match "exclusive") $r.text
} finally {
    Remove-Item -Recurse -Force -ErrorAction SilentlyContinue $root
}
if ($script:bad -eq 0) { Write-Host "ALL $($script:n) CHECKS PASSED"; exit 0 }
Write-Host "$($script:bad) CHECKS FAILED"; exit 1
