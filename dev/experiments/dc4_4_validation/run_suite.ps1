# D-C4.4 validation run: scenario-engine test files and guard scripts.
#
# Runs, from tests/ as the working directory and against the source tree
# (every test #includes ../src/*.src; nothing is installed), the six
# scenario test files and the 15 D-C4.3 guard scripts. The expected guard
# messages are read from tests/run_source_tests.ps1 (single source of
# truth, not copied). Each job's stdout/stderr goes to logs/<name>.log;
# a summary is written to logs/suite_summary.csv.
#
# Usage (repository root):
#   powershell -ExecutionPolicy Bypass -File dev\experiments\dc4_4_validation\run_suite.ps1

param([int]$TimeoutSeconds = 3600)

$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$root = (Resolve-Path (Join-Path $here "..\..\..")).Path
$testsDir = Join-Path $root "tests"
$logDir = Join-Path $here "logs"
New-Item -ItemType Directory -Force $logDir | Out-Null
$tgauss = "C:\gauss26\tgauss.exe"

$tests = @(
    "quaids_scenario_test.e",
    "quaids_incidence_test.e",
    "quaids_scenario_approx_test.e",
    "quaids_scenario_workflow_test.e",
    "quaids_scenario_recovery_test.e",
    "quaids_scenario_replicate_test.e"
)
$guardNames = @(
    "scenario_p0_columns", "scenario_row_mismatch", "scenario_advalorem_rate",
    "scenario_passthrough", "scenario_specific_nonpositive",
    "incidence_bad_weight", "incidence_singleton_psu", "incidence_bad_fpc",
    "incidence_bad_groups", "quantile_bad_k", "scenario_replicate_rows",
    "scenario_replicate_scale", "scenario_workflow_nonconverged",
    "scenario_oninvalid_error", "scenario_b_extra_rows"
)

# Expected guard messages from run_source_tests.ps1.
$runner = Get-Content (Join-Path $testsDir "run_source_tests.ps1") -Raw
$expected = @{}
$pat = 'Script\s*=\s*"guard_error_cases\\([A-Za-z0-9_]+)\.e"\s*\r?\n\s*Expected\s*=\s*(?:''((?:[^'']|'''')*)''|"([^"]*)")'
foreach ($m in [regex]::Matches($runner, $pat)) {
    $msg = if ($m.Groups[2].Success) { $m.Groups[2].Value -replace "''", "'" } else { $m.Groups[3].Value }
    $expected[$m.Groups[1].Value] = $msg
}

function Invoke-Job([string]$script, [string]$name) {
    $out = Join-Path $logDir "$name.log"
    $err = Join-Path $logDir "$name.stderr.log"
    $sw = [System.Diagnostics.Stopwatch]::StartNew()
    $p = Start-Process -FilePath $tgauss -ArgumentList @("-b", "-x", $script) -WorkingDirectory $testsDir `
        -RedirectStandardOutput $out -RedirectStandardError $err -NoNewWindow -PassThru
    $done = $p.WaitForExit($TimeoutSeconds * 1000)
    if (-not $done) { & taskkill /T /F /PID $p.Id | Out-Null }
    $sw.Stop()
    $text = (Get-Content $out -Raw) + "`n" + (Get-Content $err -Raw)
    return [pscustomobject]@{ Text = $text; Seconds = [math]::Round($sw.Elapsed.TotalSeconds, 1); TimedOut = -not $done }
}

$rows = @()
foreach ($t in $tests) {
    $name = [IO.Path]::GetFileNameWithoutExtension($t)
    Write-Host "RUN   $t"
    $r = Invoke-Job $t $name
    $m = [regex]::Match($r.Text, "ALL (\d+) CHECKS PASSED")
    $nf = [regex]::Matches($r.Text, "(?m)^FAIL ").Count
    $np = [regex]::Matches($r.Text, "(?m)^PASS ").Count
    $ok = $m.Success -and -not $r.TimedOut -and $nf -eq 0
    $status = if ($ok) { "PASS" } else { "FAIL" }
    Write-Host ("{0}  {1}  pass={2} fail={3} {4}s" -f $status, $t, $np, $nf, $r.Seconds)
    $rows += [pscustomobject]@{ kind = "test"; file = $t; status = $status; passLines = $np; failLines = $nf;
        summary = $(if ($m.Success) { $m.Value } else { "no ALL N CHECKS PASSED line" }); seconds = $r.Seconds; timedOut = $r.TimedOut }
}
foreach ($g in $guardNames) {
    $script = "guard_error_cases\$g.e"
    Write-Host "RUN   $script"
    if (-not $expected.ContainsKey($g)) { throw "no expected message for $g in run_source_tests.ps1" }
    $r = Invoke-Job $script "guard_$g"
    $ok = (-not $r.TimedOut) -and ($r.Text -match [regex]::Escape($expected[$g]))
    $status = if ($ok) { "PASS" } else { "FAIL" }
    Write-Host ("{0}  {1}  {2}s" -f $status, $script, $r.Seconds)
    $rows += [pscustomobject]@{ kind = "guard"; file = $script; status = $status; passLines = ""; failLines = "";
        summary = $expected[$g]; seconds = $r.Seconds; timedOut = $r.TimedOut }
}
$rows | Export-Csv -NoTypeInformation -Encoding UTF8 (Join-Path $logDir "suite_summary.csv")
$nFail = ($rows | Where-Object { $_.status -ne "PASS" }).Count
Write-Host ""
Write-Host ("{0} of {1} jobs passed" -f ($rows.Count - $nFail), $rows.Count)
if ($nFail -gt 0) { exit 1 }
