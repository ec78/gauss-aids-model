<#
run_d5.ps1 -- PR-202 D5 runner (protocol dev/PR202_STABILITY_D2_PROTOCOL.md
sections 8.2-8.3). One fresh tgauss process per (set, model, seed), in
ascending seed order, from d5_seed.template.e.

  -Mode    dev | H1 | H2 | det     (seed sets: dev 1-30, H1 31-200,
                                    H2 6001-6200, det 31 115 200 6001 6100 6200)
  -Model   0 (AIDS) | 1 (QUAIDS)
  -FirstSeed / -LastSeed  optional sub-range of the set (used only to stop
                          after the first 20 H1 AIDS seeds for the interim look)

Seed guard: any seed outside the set (or in the revision block 6201-6400)
is refused before a job file is written; the job itself repeats the guard
before generating data. The run stops at the first job that does not end
with a complete output file (integrity failure, protocol section 9); its
console log is kept. Per-job logs: out/<mode>/logs/. Run log (seed, exit
code, wall seconds): out/<mode>/runlog_m<q>.csv (appended).

Run from this directory:
  powershell -ExecutionPolicy Bypass -File run_d5.ps1 -Mode H1 -Model 0
#>
param(
    [Parameter(Mandatory = $true)][ValidateSet("dev", "H1", "H2", "det")][string]$Mode,
    [Parameter(Mandatory = $true)][ValidateSet(0, 1)][int]$Model,
    [int]$FirstSeed = -1,
    [int]$LastSeed = -1,
    [int]$TimeoutSeconds = 7200
)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
$tgauss = "C:\gauss26\tgauss.exe"

switch ($Mode) {
    "dev" { $set = 1..30 }
    "H1"  { $set = 31..200 }
    "H2"  { $set = 6001..6200 }
    "det" { $set = @(31, 115, 200, 6001, 6100, 6200) }
}
$seeds = $set
if ($FirstSeed -ge 0) { $seeds = $seeds | Where-Object { $_ -ge $FirstSeed } }
if ($LastSeed -ge 0) { $seeds = $seeds | Where-Object { $_ -le $LastSeed } }
foreach ($s in $seeds) {
    if ($set -notcontains $s -or ($s -ge 6201 -and $s -le 6400)) {
        throw "D5 SEED GUARD: seed $s is not in set $Mode -- STOP."
    }
}
if (@($seeds).Count -eq 0) { throw "no seeds selected" }

$outDir = Join-Path $here "out\$Mode"
$logDir = Join-Path $outDir "logs"
$jobDir = Join-Path $here "jobs"
New-Item -ItemType Directory -Force $outDir, $logDir, $jobDir | Out-Null
$template = Get-Content -Raw (Join-Path $here "d5_seed.template.e")
$runlog = Join-Path $outDir "runlog_m$Model.csv"

foreach ($s in $seeds) {
    $out = Join-Path $outDir "m${Model}_s$s.txt"
    if (Test-Path $out) { throw "D5: $out already exists -- refusing to overwrite. STOP." }
    $job = Join-Path $jobDir "${Mode}_m${Model}_s$s.e"
    $text = $template.Replace("__MODE__", $Mode).Replace("__MODEL__", "$Model").Replace("__SEED__", "$s")
    # the job runs from this directory, so its #include and out/ paths resolve here
    [System.IO.File]::WriteAllText($job, $text)
    $log = Join-Path $logDir "m${Model}_s$s.log"
    $sw = [System.Diagnostics.Stopwatch]::StartNew()
    $p = Start-Process -FilePath $tgauss -ArgumentList @("-b", "-x", "`"$job`"") -WorkingDirectory $here `
        -RedirectStandardOutput $log -RedirectStandardError "$log.err" -NoNewWindow -PassThru
    $null = $p.Handle   # cache the handle so ExitCode is available after exit
    $done = $p.WaitForExit($TimeoutSeconds * 1000)
    if (-not $done) {
        & taskkill /T /F /PID $p.Id | Out-Null
        Add-Content $runlog "$Model,$s,TIMEOUT,$([math]::Round($sw.Elapsed.TotalSeconds, 2))"
        throw "D5 INTEGRITY: seed $s model $Model exceeded $TimeoutSeconds s -- STOP."
    }
    $p.WaitForExit()
    $secs = [math]::Round($sw.Elapsed.TotalSeconds, 2)
    Add-Content $runlog "$Model,$s,$($p.ExitCode),$secs"
    $ok = (Test-Path $out) -and ((Get-Content $out | Select-Object -Last 1) -eq "DONE")
    if (-not $ok) {
        throw "D5 INTEGRITY: seed $s model $Model produced no complete output (log $log) -- STOP."
    }
    Remove-Item $job
    Write-Host "D5 $Mode m$Model seed $s done in $secs s"
}
Write-Host "D5 RUN COMPLETE: $Mode m$Model seeds $(@($seeds)[0])..$(@($seeds)[-1])"
