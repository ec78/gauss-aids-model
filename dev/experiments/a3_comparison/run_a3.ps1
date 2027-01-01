<#
run_a3.ps1 -- runner of the A3 descriptive comparison (README.md).

One fresh tgauss process at a time: one job per (cell c, block of
replications). Never writes to C:\gauss26\pkgs: tgauss runs with
GAUSS26_CFG pointing at a private GAUSS home (default
$env:TEMP\a3_gauss_home) whose gauss.cfg is a copy of C:\gauss26\gauss.cfg
with PACKAGEDIR set to an empty private pkgs directory, the package lib
wildcard removed from extra_lib_path, src_path = this repository's src\
then GAUSS's own src (no package src), and err_path / log_file moved into
the private home. The jobs load nothing with `library`; every source file is
#included from the repository (a3_includes.inc).

Usage (from this directory):
  powershell -ExecutionPolicy Bypass -File run_a3.ps1 -ProbeCfg
      check that the override is in effect (library optmt; must fail)
  powershell -ExecutionPolicy Bypass -File run_a3.ps1 -Pilot
      r = 1..2 of every cell into out_pilot\ (timing; the study reruns
      the same seeds, so the pilot doubles as a determinism check)
  powershell -ExecutionPolicy Bypass -File run_a3.ps1 [-Cells 1,2] [-R 50]
      the study into out\ ; re-running resumes (DONE blocks are skipped,
      a partially written block continues from its first unfinished r; an
      aborted replication is recorded as FAILED_REP in runlog.csv, not retried)

Only processes this script started are ever stopped (timeout kill by PID,
process tree). Other tgauss processes (e.g. under C:\gauss27) are left alone.
#>
param(
    [int[]]$Cells = @(1..20),
    [int]$R = 50,
    [int]$Block = 10,
    [switch]$Pilot,
    [switch]$ProbeCfg,
    [int]$TimeoutSeconds = 10800,
    [string]$GaussHome = (Join-Path $env:TEMP "a3_gauss_home")
)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$tgauss = "C:\gauss26\tgauss.exe"

function New-A3GaussHome([string]$dir) {
    # nested #include of quaids.sdf (e.g. from quaidsutil.src) resolves
    # through src_path: point it at this repository's src\, not at an
    # installed package
    $repoSrc = (Resolve-Path (Join-Path $here "..\..\..\src")).Path
    $pk = Join-Path $dir "pkgs"
    New-Item -ItemType Directory -Force -Path $pk | Out-Null
    New-Item -ItemType Directory -Force -Path (Join-Path $dir "error") | Out-Null
    $src = Get-Content "C:\gauss26\gauss.cfg"
    $out = foreach ($line in $src) {
        if ($line -match '^\s*PACKAGEDIR\s*=') { "PACKAGEDIR = $pk" }
        elseif ($line -match '^\s*extra_lib_path\s*=') { 'extra_lib_path = $(GAUSSDIR)\gaussplot\lib' }
        elseif ($line -match '^\s*src_path\s*=') { "src_path = $repoSrc;" + '$(GAUSSDIR)\gaussplot\src;$(GAUSSDIR)\src' }
        elseif ($line -match '^\s*err_path\s*=') { "err_path = $(Join-Path $dir 'error')" }
        elseif ($line -match '^\s*log_file\s*=') { "log_file = $(Join-Path $dir 'command.log')" }
        else { $line }
    }
    $out | Set-Content -Encoding ascii (Join-Path $dir "gauss.cfg")
    $env:GAUSS26_CFG = $dir
}

function Invoke-A3Job([string]$jobFile, [string]$logFile) {
    $t0 = Get-Date
    $p = Start-Process -FilePath $tgauss -ArgumentList @("-b", "-x", "`"$jobFile`"") -WorkingDirectory $here `
        -NoNewWindow -PassThru -RedirectStandardOutput $logFile -RedirectStandardError "$logFile.err"
    $null = $p.Handle   # so ExitCode is available after WaitForExit
    $done = $p.WaitForExit($TimeoutSeconds * 1000)
    if (-not $done) {
        & taskkill.exe /PID $p.Id /T /F | Out-Null
        $p.WaitForExit()
        return @("TIMEOUT", ((Get-Date) - $t0).TotalSeconds)
    }
    return @("EXIT$($p.ExitCode)", ((Get-Date) - $t0).TotalSeconds)
}

New-A3GaussHome $GaussHome
Write-Host "GAUSS26_CFG = $env:GAUSS26_CFG"

if ($ProbeCfg) {
    $probe = Join-Path $here "jobs\probe_cfg.e"
    New-Item -ItemType Directory -Force -Path (Join-Path $here "jobs") | Out-Null
    "new;`nprint `"A3 PROBE: before library`";`nlibrary optmt;`nprint `"A3 PROBE: after library`";`n" | Set-Content -Encoding ascii $probe
    $log = Join-Path $here "logs\probe_cfg.txt"
    New-Item -ItemType Directory -Force -Path (Join-Path $here "logs") | Out-Null
    $res = Invoke-A3Job $probe $log
    $txt = (Get-Content $log -Raw) + (Get-Content "$log.err" -Raw)
    Write-Host $txt
    # tgauss reports G0290 and still runs the next statement, so the test is
    # the error, not the absence of the second print
    if ($txt -notmatch "G0290 : Library not found") { Write-Host "PROBE FAIL: optmt resolved, override not in effect"; exit 1 }
    Write-Host "PROBE OK: library optmt not found under the private GAUSS home ($($res[0]))"
    exit 0
}

if ($Pilot) { $R = 2; $outDir = Join-Path $here "out_pilot" } else { $outDir = Join-Path $here "out" }
$jobsDir = Join-Path $outDir "jobs"
New-Item -ItemType Directory -Force -Path $jobsDir | Out-Null
$runlog = Join-Path $outDir "runlog.csv"
if (-not (Test-Path $runlog)) { "cell,r0,r1,file,result,seconds,lastEndRep,started" | Set-Content -Encoding ascii $runlog }
$template = Get-Content (Join-Path $here "a3_job.template.e") -Raw

function Get-A3Covered([string]$dir, [int]$c) {
    # replications of cell c already finished (an ENDREP line in any output
    # file, partial copies included) or recorded as failed in runlog.csv
    $set = @{}
    Get-ChildItem -Path $dir -File | Where-Object { $_.Name -like ("c{0:D2}_*" -f $c) } | ForEach-Object {
        Get-Content $_.FullName | Where-Object { $_ -like "ENDREP,*" } | ForEach-Object { $set[[int]($_.Split(",")[2])] = 1 }
    }
    Import-Csv (Join-Path $dir "runlog.csv") | Where-Object { $_.result -eq "FAILED_REP" -and [int]$_.cell -eq $c } |
        ForEach-Object { $set[[int]$_.r0] = 1 }
    return $set
}

foreach ($c in $Cells) {
    $b0 = 1
    while ($b0 -le $R) {
        $b1 = [Math]::Min($b0 + $Block - 1, $R)
        while ($true) {
            $cov = Get-A3Covered $outDir $c
            $todo = @($b0..$b1 | Where-Object { -not $cov.ContainsKey($_) })
            if ($todo.Count -eq 0) { break }
            $from = $todo[0]
            $name = "c{0:D2}_r{1:D3}_{2:D3}" -f $c, $from, $b1
            $file = Join-Path $outDir "$name.txt"
            if (Test-Path $file) {
                $n = 1; while (Test-Path "$file.partial$n") { $n++ }
                Move-Item $file "$file.partial$n"
            }
            $job = Join-Path $jobsDir "$name.e"
            $relOut = ($file.Substring($here.Length + 1)) -replace '\\', '/'
            $template.Replace("__C__", "$c").Replace("__RFIRST__", "$from").Replace("__RLAST__", "$b1").Replace("__OUTFILE__", $relOut) |
                Set-Content -Encoding ascii $job
            $started = (Get-Date).ToString("s")
            Write-Host "$started cell $c r $from..$b1"
            $res = Invoke-A3Job $job (Join-Path $jobsDir "$name.log")
            $lastRep = ""
            $ok = $false
            if (Test-Path $file) {
                $content = Get-Content $file
                $l = ($content | Where-Object { $_ -like "ENDREP,*" } | Select-Object -Last 1)
                if ($l) { $lastRep = $l.Split(",")[2] }
                $ok = $content -contains "DONE"
            }
            "$c,$from,$b1,$name.txt,$($res[0]),$([Math]::Round($res[1],1)),$lastRep,$started" | Add-Content -Encoding ascii $runlog
            if (-not $ok) {
                # abort or timeout inside a replication: record it as failed (no
                # retry; exploratory) and continue the block in a new process
                if ($lastRep -ne "") { $failed = [int]$lastRep + 1 } else { $failed = $from }
                "$c,$failed,$failed,$name.txt,FAILED_REP,0,,$started" | Add-Content -Encoding ascii $runlog
                Write-Host "  job did not finish ($($res[0])); replication $failed recorded as failed"
            }
        }
        $b0 = $b1 + 1
    }
}
Write-Host "A3 runner finished."
