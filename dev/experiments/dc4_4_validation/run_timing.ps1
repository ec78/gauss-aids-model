# D-C4.4 timing on H = 10,000 (descriptive; no threshold exists).
#
# 1. Load check: CPU load (5 samples, 1 s apart), free memory, and any
#    GAUSS / Python / R / compiler / simulator process. The run refuses to
#    start while a tgauss/gauss, cl/link/MSBuild, Rscript or python process
#    other than the owner's idle reservoir-simulator server ("rsim serve")
#    is running, unless -Force.
# 2. Runs timing_h10000.e from tests/ against the source tree.
# 3. Load check again; writes logs/timing_raw.log, logs/timing_load.txt and
#    timing_summary.csv (median, quartiles, min, max per block).
#
# Usage (repository root):
#   powershell -ExecutionPolicy Bypass -File dev\experiments\dc4_4_validation\run_timing.ps1

param([switch]$Force)

$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$root = (Resolve-Path (Join-Path $here "..\..\..")).Path
$testsDir = Join-Path $root "tests"
$logDir = Join-Path $here "logs"
New-Item -ItemType Directory -Force $logDir | Out-Null
$loadFile = Join-Path $logDir "timing_load.txt"

function Get-Busy {
    Get-CimInstance Win32_Process | Where-Object {
        ($_.Name -match '^(tgauss|gauss|cl|link|MSBuild|Rscript|R|Rterm|python|pythonw)\.exe$') -and
        -not ($_.CommandLine -match 'rsim(\.exe)?"?\s+serve')
    }
}

function Write-Load([string]$label) {
    $samples = @()
    1..5 | ForEach-Object { $samples += (Get-CimInstance Win32_Processor).LoadPercentage; Start-Sleep -Seconds 1 }
    $os = Get-CimInstance Win32_OperatingSystem
    $lines = @("== $label $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss') ==",
        "CPU load % (5 x 1 s): $($samples -join ', ')",
        ("Free memory MB: {0} of {1}" -f [int]($os.FreePhysicalMemory/1024), [int]($os.TotalVisibleMemorySize/1024)))
    $procs = Get-CimInstance Win32_Process | Where-Object { $_.Name -match '^(tgauss|gauss|cl|link|MSBuild|Rscript|R|Rterm|python|pythonw)\.exe$' }
    foreach ($p in $procs) { $lines += ("process: {0} pid {1}: {2}" -f $p.Name, $p.ProcessId, $p.CommandLine) }
    $top = Get-Process | Sort-Object CPU -Descending | Select-Object -First 8
    foreach ($p in $top) { $lines += ("top cumulative CPU: {0} pid {1} cpu_s {2}" -f $p.Name, $p.Id, [math]::Round($p.CPU, 1)) }
    $lines | Add-Content -Encoding UTF8 $loadFile
    $lines | ForEach-Object { Write-Host $_ }
}

$busy = @(Get-Busy)
if ($busy.Count -gt 0 -and -not $Force) {
    $busy | ForEach-Object { Write-Host ("busy: {0} pid {1}" -f $_.Name, $_.ProcessId) }
    Write-Host "Machine not quiet; timing not started."
    exit 2
}

if (Test-Path $loadFile) { Remove-Item $loadFile }
$ver = (cmd /c "C:\gauss26\tgauss.exe -v 2>&1" | Where-Object { $_.Trim() } | Select-Object -First 1)
"GAUSS: $ver" | Add-Content -Encoding UTF8 $loadFile
$cpu = Get-CimInstance Win32_Processor
("CPU: {0}, {1} cores, {2} logical" -f $cpu.Name.Trim(), $cpu.NumberOfCores, $cpu.NumberOfLogicalProcessors) | Add-Content -Encoding UTF8 $loadFile
Write-Load "before"

$raw = Join-Path $logDir "timing_raw.log"
$err = Join-Path $logDir "timing_raw.stderr.log"
$sw = [System.Diagnostics.Stopwatch]::StartNew()
$p = Start-Process -FilePath "C:\gauss26\tgauss.exe" -ArgumentList @("-b", "-x", "../dev/experiments/dc4_4_validation/timing_h10000.e") `
    -WorkingDirectory $testsDir -RedirectStandardOutput $raw -RedirectStandardError $err -NoNewWindow -PassThru
$p.WaitForExit()
$sw.Stop()
("Total wall time of the timing job: {0:N1} s" -f $sw.Elapsed.TotalSeconds) | Add-Content -Encoding UTF8 $loadFile

Write-Load "after"

$text = Get-Content $raw
if (-not ($text -match '^TIMING DONE')) { Write-Host "timing job did not finish (see $raw)"; exit 1 }
$rows = $text | Where-Object { $_ -match '^TIMING,' } | ForEach-Object {
    $f = $_.Split(','); [pscustomobject]@{ model = $f[1]; block = $f[2]; rep = [int]$f[3]; sec = [double]$f[4] }
}
function Get-Q($v, [double]$q) {
    # linear interpolation between order statistics (type 7)
    $s = $v | Sort-Object; $h = ($s.Count - 1) * $q; $lo = [math]::Floor($h)
    $hi = [math]::Min($lo + 1, $s.Count - 1)
    return $s[$lo] + ($h - $lo) * ($s[$hi] - $s[$lo])
}
$sum = $rows | Group-Object model, block | ForEach-Object {
    $v = @($_.Group | ForEach-Object { $_.sec })
    [pscustomobject]@{ model = $_.Group[0].model; block = $_.Group[0].block; n = $v.Count;
        median = [math]::Round((Get-Q $v 0.5), 4); q1 = [math]::Round((Get-Q $v 0.25), 4); q3 = [math]::Round((Get-Q $v 0.75), 4);
        min = ($v | Measure-Object -Minimum).Minimum; max = ($v | Measure-Object -Maximum).Maximum }
}
$sum | Export-Csv -NoTypeInformation -Encoding UTF8 (Join-Path $here "timing_summary.csv")
$sum | Format-Table -AutoSize
