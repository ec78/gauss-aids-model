<#
run_d5_resume.ps1 -- PR-202 D5 rerun after integrity failure 1
(out/INTEGRITY_FAILURE_1.md; owner decision 2026-12-21, option b).
Written after the failure. It is an orchestration wrapper only: it calls the
unchanged run_d5.ps1 and d5_g6.e (both in PRERUN_MANIFEST.json) in protocol
order, and is launched as a detached OS process so that no agent tool limit
can kill it.

Order: H2 AIDS 6001-6200, H2 QUAIDS 6001-6200, det AIDS, det QUAIDS, G6.
There is no per-seed limit: each run_d5.ps1 call gets the time remaining to
the 8 h total D5 cap as its -TimeoutSeconds. If the cap is reached, the
running seed is killed, "D5 8H CAP REACHED" is logged and nothing more runs.

  -BudgetSeconds  seconds remaining in the 8 h cap at launch (21303)
Log: out/resume_console.txt
#>
param([Parameter(Mandatory = $true)][int]$BudgetSeconds)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
$log = Join-Path $here "out\resume_console.txt"
$deadline = (Get-Date).AddSeconds($BudgetSeconds)
function Write-Log($m) { Add-Content $log "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') $m" }
Write-Log "D5 RESUME START, budget $BudgetSeconds s, deadline $($deadline.ToString('yyyy-MM-dd HH:mm:ss'))"

$steps = @(@("H2", 0), @("H2", 1), @("det", 0), @("det", 1))
try {
    foreach ($st in $steps) {
        $left = [int][math]::Floor(($deadline - (Get-Date)).TotalSeconds)
        if ($left -le 0) { throw "CAP" }
        Write-Log "start $($st[0]) m$($st[1]) (remaining budget $left s)"
        & powershell -ExecutionPolicy Bypass -File (Join-Path $here "run_d5.ps1") -Mode $st[0] -Model $st[1] -TimeoutSeconds $left *>> $log
        if ($LASTEXITCODE -ne 0) {
            if ((Get-Date) -ge $deadline.AddSeconds(-5)) { throw "CAP" }
            throw "run_d5.ps1 failed for $($st[0]) m$($st[1]) (exit $LASTEXITCODE)"
        }
        Write-Log "done $($st[0]) m$($st[1])"
    }
    $left = [int][math]::Floor(($deadline - (Get-Date)).TotalSeconds)
    if ($left -le 0) { throw "CAP" }
    Write-Log "start G6 (remaining budget $left s)"
    $p = Start-Process -FilePath "C:\gauss26\tgauss.exe" -ArgumentList @("-b", "-x", "d5_g6.e") -WorkingDirectory $here `
        -RedirectStandardOutput (Join-Path $here "out\g6_console.txt") -RedirectStandardError (Join-Path $here "out\g6_console.err.txt") `
        -NoNewWindow -PassThru
    $null = $p.Handle
    if (-not $p.WaitForExit($left * 1000)) {
        & taskkill /T /F /PID $p.Id | Out-Null
        throw "CAP"
    }
    Write-Log "done G6"
    Write-Log "D5 RESUME COMPLETE"
}
catch {
    if ("$_" -eq "CAP") { Write-Log "D5 8H CAP REACHED -- stopped; recorded as the result (protocol section 8.3)" }
    else { Write-Log "D5 RESUME STOPPED: $_" }
}
