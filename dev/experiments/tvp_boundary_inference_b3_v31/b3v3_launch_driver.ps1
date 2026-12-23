<#
.SYNOPSIS
  B3 protocol v3.1 launch wrapper (Host-Isolation Amendment HI-1, corrected
  by Operational Hotfix HF-1, 2026-10-28: the driver branch binds -Stage and
  -Resume/-Continue by name through a hashtable splat. v3 splatted the array
  @("-Stage", $Stage) into run_b3.ps1, which binds positionally, so Stage
  received the literal "-Stage", failed ValidateSet and the v3 S0 driver
  launch ended driver_error and locked v3). The one
  launch path the supervisor uses for the canary, the self-test and the
  driver, so the canary exercises exactly what the driver gets.
.DESCRIPTION
  Refuses unless started by a supervisor session (B3V3_SUPERVISOR_DIR). Writes
  <kind>_start.json before anything runs (its PID, parent PID, console window
  as seen by a child sharing its console) and <kind>_exit.json on every exit
  path it controls (returned or threw, with the code), both flushed to disk.
  A process that dies with no exit record was terminated from outside
  (TerminateProcess, console close): the supervisor classifies that from the
  missing record and the exit code.

  -Canary runs b3v3_canary.ps1 (non-GAUSS); -SelfTest only sleeps and exits
  (tests; -TestHardExit skips the exit record); otherwise run_b3.ps1 -Stage
  with -Resume/-Continue passed through. The wrapper never chooses a stage,
  restart or authorization itself.
#>
param(
    [ValidateSet("S0", "S1", "S2", "S3", "S4")][string]$Stage = "S0",
    [switch]$Resume,
    [switch]$Continue,
    [switch]$Canary,
    [int]$Seconds = 60,
    [switch]$SelfTest,
    [int]$TestExit = 0,
    [int]$TestSleep = 0,
    [switch]$TestHardExit,
    [string]$PythonExe = "python"
)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$dir = $env:B3V3_SUPERVISOR_DIR
$kind = if ($env:B3V3_CHILD_KIND) { $env:B3V3_CHILD_KIND } else { "driver" }
if (-not $dir -or -not (Test-Path $dir)) { Write-Host "B3V3_WRAPPER_REFUSED not started by a B3 v3 supervisor session"; exit 4 }

function Write-Record([string]$name, [hashtable]$h) {
    $p = Join-Path $dir $name
    $tmp = "$p.tmp"
    $b = [System.Text.UTF8Encoding]::new($false).GetBytes((($h | ConvertTo-Json -Depth 4) + "`n"))
    $fs = [System.IO.File]::Open($tmp, [System.IO.FileMode]::Create, [System.IO.FileAccess]::Write, [System.IO.FileShare]::None)
    try { $fs.Write($b, 0, $b.Length); $fs.Flush($true) } finally { $fs.Dispose() }
    Move-Item -Force $tmp $p
}
$cf = $null
try { $cf = (& $PythonExe -I -B (Join-Path $here "b3v3_host.py") child-facts) | ConvertFrom-Json } catch { $cf = $null }
$ok = $cf -and -not $cf.error
$ppid = (Get-CimInstance Win32_Process -Filter "ProcessId=$PID").ParentProcessId
# Missing facts are recorded as exposure (console_hwnd -1, job_agent_owned null): the supervisor classifies them as locking.
Write-Record "${kind}_start.json" @{ t = (Get-Date).ToUniversalTime().ToString("o"); kind = $kind; pid = $PID; ppid = $ppid; stage = $Stage;
    resume = [bool]$Resume; continue = [bool]$Continue; console_hwnd = $(if ($ok) { [int64]$cf.console_hwnd } else { -1 });
    console_visible = $(if ($ok) { [bool]$cf.console_visible } else { $null }); in_job = $(if ($ok) { [bool]$cf.in_job } else { $null });
    job_agent_owned = $(if ($ok) { [bool]$cf.job_agent_owned } else { $null }); job_members = $(if ($ok) { [int]$cf.job_members } else { $null });
    job_foreign_non_agent = $(if ($ok) { [int]$cf.job_foreign_non_agent } else { $null }); job_agents = $(if ($ok) { @($cf.job_agents) } else { @() }) }

$code = 1; $how = "threw"
try {
    if ($Canary) {
        & (Join-Path $here "b3v3_canary.ps1") -Seconds $Seconds -PythonExe $PythonExe
        $code = $LASTEXITCODE
    } elseif ($SelfTest) {
        if ($TestSleep -gt 0) { Start-Sleep -Seconds $TestSleep }
        if ($TestHardExit) { [Environment]::Exit($TestExit) }
        $code = $TestExit
    } else {
        # HF-1: named binding. An array splat into a script binds positionally (v3 defect: Stage = "-Stage").
        $a = @{ Stage = $Stage }
        if ($Resume) { $a["Resume"] = $true }
        if ($Continue) { $a["Continue"] = $true }
        & (Join-Path $here "run_b3.ps1") @a
        $code = $LASTEXITCODE
    }
    $how = "returned"
} catch {
    $how = "threw: $($_.Exception.Message)"
    $code = 1
} finally {
    Write-Record "${kind}_exit.json" @{ t = (Get-Date).ToUniversalTime().ToString("o"); kind = $kind; code = [int64]$code; how = $how }
}
exit $code
