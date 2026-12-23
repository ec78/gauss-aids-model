<#
.SYNOPSIS
  B3 protocol v3 non-GAUSS lifetime canary (Host-Isolation Amendment HI-1).
  Run only through b3v3_launch_driver.ps1 -Canary by the supervisor.
.DESCRIPTION
  Stays alive for -Seconds, alternating the two child-process patterns the
  frozen driver uses: Invoke-Native (`& python ... 2>&1`, as for the analyzer
  and fixtures) and ProcessStartInfo cmd.exe /c with redirected output (as
  Invoke-GaussJob runs tgauss), each child a short python sleep. No GAUSS
  process is started. Prints "CANARY_OK seconds=<s> steps=<n>" and exits 0
  only if every step returned its marker; any failure prints CANARY_FAIL and
  exits 1.
#>
param([int]$Seconds = 60, [string]$PythonExe = "python")
$ErrorActionPreference = "Stop"
$tmp = Join-Path ([System.IO.Path]::GetTempPath()) ("b3v3canary_" + [guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Force $tmp | Out-Null
function Invoke-Native([scriptblock]$cmd) {
    $old = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try { $out = & $cmd 2>&1 | ForEach-Object { "$_" } } finally { $ErrorActionPreference = $old }
    return [pscustomobject]@{ code = $LASTEXITCODE; text = ($out -join "`n") }
}
$sw = [System.Diagnostics.Stopwatch]::StartNew()
$i = 0
try {
    while ($sw.Elapsed.TotalSeconds -lt $Seconds) {
        $chunk = [int][math]::Max(1, [math]::Min(30, [math]::Ceiling($Seconds - $sw.Elapsed.TotalSeconds)))
        $py = "import time;time.sleep($chunk);print('CANARY_TICK')"
        if ($i % 2 -eq 0) {
            $r = Invoke-Native { & $PythonExe -I -B -c $py }
            if ($r.code -ne 0 -or $r.text -notmatch "CANARY_TICK") { Write-Host "CANARY_FAIL native step $i code $($r.code)"; exit 1 }
        } else {
            $outFile = Join-Path $tmp "step$i.out"; $errFile = Join-Path $tmp "step$i.err"
            $psi = [System.Diagnostics.ProcessStartInfo]::new()
            $psi.FileName = "cmd.exe"
            $psi.Arguments = "/c `"`"$PythonExe`" -I -B -c `"$py`" > `"$outFile`" 2> `"$errFile`"`""
            $psi.UseShellExecute = $false
            $psi.WorkingDirectory = $tmp
            $proc = [System.Diagnostics.Process]::Start($psi)
            $proc.WaitForExit()
            $txt = if (Test-Path $outFile) { Get-Content -Raw $outFile } else { "" }
            if ($proc.ExitCode -ne 0 -or $txt -notmatch "CANARY_TICK") { Write-Host "CANARY_FAIL cmd step $i code $($proc.ExitCode)"; exit 1 }
        }
        $i += 1
    }
} finally {
    Remove-Item -Recurse -Force -ErrorAction SilentlyContinue $tmp
}
Write-Host "CANARY_OK seconds=$([math]::Round($sw.Elapsed.TotalSeconds, 1)) steps=$i"
exit 0
