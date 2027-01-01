# run_examples_smoke.ps1
#
# Public release roadmap PR-405: smoke-tests every example in examples/
# by actually running it, checking for a GAUSS compile/execute error
# (examples have no "ALL N CHECKS PASSED" assertions of their own --
# Milestone 31's own design is manual/eyeball-comparison demonstration
# scripts, not a test suite -- so "did it run to completion without
# erroring" is the whole signal, matching gauss-qardl's own
# tests/run_examples_smoke.ps1, the proven pattern this file adapts).
#
# Location independence (PR-405's "make includes resolve relative to the
# program/artifact rather than the caller's current working directory"):
# empirically confirmed (not assumed) that GAUSS's bare `#include
# filename` resolves via gauss.cfg's src_path wildcard search
# ($(PACKAGEDIR)\*\src;$(PACKAGEDIR)\*\examples across every installed
# package) regardless of the process's actual working directory, as long
# as the referenced package (here, quaids) is installed -- confirmed by
# running an unmodified example from a completely unrelated directory,
# both with a relative filename (cwd set via this script's own
# WorkingDirectory) and via an absolute script path from elsewhere. This
# is why examples/10_curvature_imposition.e and
# examples/13_pubtable_reporting.e were changed from `#include
# ../src/quaidscurvature.src`/`#include ../src/pubtable_quaids.src`
# (a source-tree-relative path, which only resolves when cwd happens to
# already be examples/) to bare `#include quaidscurvature.src`/`#include
# pubtable_quaids.src` (resolves via the installed package, from
# anywhere). This script itself still sets each child process's own
# working directory to examples/ (via ProcessStartInfo.WorkingDirectory,
# not a GAUSS-level `chdir` -- confirmed empirically that a GAUSS `chdir`
# statement placed before an `#include` in the same file has NO effect on
# that #include's resolution, since GAUSS resolves every #include in a
# full compile pass before any runtime statement -- including an earlier
# `chdir` -- ever executes), so this script itself can be invoked from
# any directory and still correctly test every example, including
# examples/00_real_data_quickstart.e's own loadd() call, which -- unlike
# #include -- has no package-search fallback and genuinely needs
# examples/ as the process cwd (a real, confirmed GAUSS/OS file-I/O
# limitation, not a bug in that example -- see its own header comment).
#
# Skips mirror tests/run_source_tests.ps1's existing -SkipCurvature/
# -SkipPubtable/-SkipTVPKalman convention for the three optional-package
# examples. 14_tvp_aids_estimation.e also needs the GAUSS26_CFG override
# (tsmt package shadowing -- see CLAUDE.md) that run_source_tests.ps1's
# own sslib-dependent tests already use -- reuses the same
# tests/gauss26_cfg_override directory, scoped to just this one example's
# child process.

param(
    [string]$RepoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path,
    [string]$GaussExe = "C:\gauss26\tgauss.exe",
    [switch]$SkipCurvature,
    [switch]$SkipPubtable,
    [switch]$SkipTVPKalman,
    [int]$TestTimeoutSeconds = 1800,
    [string]$ExamplesDir = "",
    [string[]]$ExampleList = @()
)

$gaussCfgOverride = Join-Path $RepoRoot "tests\gauss26_cfg_override"

# -ExamplesDir/-ExampleList override the directory and the example list.
# They exist for tests/verify_runner_timeouts.ps1's negative control (a
# deliberately hanging scratch script outside the repo); normal runs use
# neither.
$examplesDir = $ExamplesDir
if ([string]::IsNullOrWhiteSpace($examplesDir)) {
    $examplesDir = Join-Path $RepoRoot "examples"
}

$examples = @(
    "00_real_data_quickstart.e",
    "01_basic_estimation.e",
    "02_dataframe_input.e",
    "03_preflight_diagnostics.e",
    "04_hypothesis_tests.e",
    "05_elasticities_shares_slutzky.e",
    "06_welfare_analysis.e",
    "07_zero_share_correction.e",
    "08_robust_standard_errors.e",
    "09_replicate_weights.e"
)

if (-not $SkipCurvature) {
    $examples += "10_curvature_imposition.e"
}

$examples += "11_survey_weighted_estimation.e"
$examples += "12_applied_workflow.e"

if (-not $SkipPubtable) {
    $examples += "13_pubtable_reporting.e"
}

if (-not $SkipTVPKalman) {
    $examples += "14_tvp_aids_estimation.e"
}

# 0.7.0: core-only (library quaids;), so never skipped. They need the
# 0.7.0 install (quaidsendog.src, quaidsscenario.src), which is why they
# joined this list only at the 0.7.0 release step.
$examples += "15_exogenous_and_endogeneity.e"
$examples += "16_distributional_scenarios.e"

if ($ExampleList.Count -gt 0) {
    # `powershell -File` hands a comma list over as ONE string, so split.
    $examples = @($ExampleList | ForEach-Object { $_ -split "," } | Where-Object { $_ })
}

# Same async-stream-drain fix as tests/run_source_tests.ps1's own
# Invoke-GaussBatch (Milestone 15 finding): sequential ReadToEnd() calls
# on stdout then stderr can deadlock once a child writes enough to both
# streams to fill their OS pipe buffers before either is drained --
# 10_curvature_imposition.e's QUAIDS curvature bootstrap block routinely
# prints many "Optmt: function evaluation failed" lines to stderr, real
# volume in the same class that caused this deadlock originally.
function Invoke-GaussBatch {
    param(
        [string]$Exe,
        [string[]]$Arguments,
        [string]$WorkingDirectory,
        [string]$Gauss26Cfg = $null,
        [int]$TimeoutSeconds = $TestTimeoutSeconds
    )

    # TVP-AIDS promotion P7 follow-up: same per-run wall-clock timeout as
    # tests/run_source_tests.ps1's Invoke-GaussBatch. On expiry the tgauss
    # process tree is killed (taskkill /T) and the result is flagged
    # TimedOut, which the caller reports as a FAIL. -TestTimeoutSeconds 0
    # disables it.

    $psi = [System.Diagnostics.ProcessStartInfo]::new()
    $psi.FileName = $Exe
    $psi.Arguments = (($Arguments | ForEach-Object {
        if ($_ -match '[\s"]') {
            '"' + ($_ -replace '"', '\"') + '"'
        } else {
            $_
        }
    }) -join " ")
    $psi.UseShellExecute = $false
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError = $true
    $psi.WorkingDirectory = $WorkingDirectory
    if ($Gauss26Cfg) {
        # 14_tvp_aids_estimation.e only -- the tsmt package-shadowing fix
        # from CLAUDE.md, scoped to just this child process's environment,
        # same pattern tests/run_source_tests.ps1's own Invoke-GaussBatch
        # already uses for its sslib-dependent tests.
        $psi.EnvironmentVariables["GAUSS26_CFG"] = $Gauss26Cfg
    }

    $proc = [System.Diagnostics.Process]::new()
    $proc.StartInfo = $psi

    # Each stream's state carries an Eof flag: the event fires one last
    # time with Data = $null when the stream closes, which the bounded
    # drain below waits for.
    $outputState = [pscustomobject]@{ Builder = [System.Text.StringBuilder]::new(); Eof = $false }
    $errorState = [pscustomobject]@{ Builder = [System.Text.StringBuilder]::new(); Eof = $false }

    $timedOut = $false
    $streamsOpen = $false
    $outputEvent = Register-ObjectEvent -InputObject $proc -EventName OutputDataReceived -Action {
        if ($null -ne $EventArgs.Data) { [void]$Event.MessageData.Builder.AppendLine($EventArgs.Data) } else { $Event.MessageData.Eof = $true }
    } -MessageData $outputState
    $errorEvent = Register-ObjectEvent -InputObject $proc -EventName ErrorDataReceived -Action {
        if ($null -ne $EventArgs.Data) { [void]$Event.MessageData.Builder.AppendLine($EventArgs.Data) } else { $Event.MessageData.Eof = $true }
    } -MessageData $errorState

    try {
        [void]$proc.Start()
        $proc.BeginOutputReadLine()
        $proc.BeginErrorReadLine()
        if ($TimeoutSeconds -gt 0) {
            if (-not $proc.WaitForExit($TimeoutSeconds * 1000)) {
                $timedOut = $true
                # /T kills the whole tree; .NET Framework's Process.Kill()
                # has no tree option.
                & taskkill.exe /PID $proc.Id /T /F 2>&1 | Out-Null
                [void]$proc.WaitForExit(30000)
            }
            # Bounded drain. The no-argument WaitForExit() would also wait
            # for both streams to close, but a process outside the killed
            # tree that inherited them (e.g. an orphaned grandchild) can
            # hold them open indefinitely. Wait at most 30 s for EOF, then
            # detach the readers; output already written is kept.
            $drain = [System.Diagnostics.Stopwatch]::StartNew()
            while (-not ($outputState.Eof -and $errorState.Eof) -and $drain.Elapsed.TotalSeconds -lt 30) {
                Start-Sleep -Milliseconds 50
            }
            if (-not ($outputState.Eof -and $errorState.Eof)) {
                $streamsOpen = $true
                try { $proc.CancelOutputRead() } catch { }
                try { $proc.CancelErrorRead() } catch { }
            }
        } else {
            # Timeout disabled: the no-argument overload waits for exit and
            # for the async stdout/stderr readers to drain.
            $proc.WaitForExit()
        }
    } finally {
        Unregister-Event -SourceIdentifier $outputEvent.Name -ErrorAction SilentlyContinue
        Unregister-Event -SourceIdentifier $errorEvent.Name -ErrorAction SilentlyContinue
    }

    $output = $outputState.Builder.ToString() + $errorState.Builder.ToString()
    if ($streamsOpen) {
        $output += "`r`nNOTE: stdout/stderr still held open 30 s after exit (by a process outside the job's tree); stopped reading`r`n"
    }
    if ($timedOut) {
        $output += "`r`nTIMEOUT: killed after $TimeoutSeconds s (run_examples_smoke.ps1 -TestTimeoutSeconds)`r`n"
    }

    [pscustomobject]@{
        # $null if even taskkill could not end the process.
        ExitCode = $(if ($proc.HasExited) { $proc.ExitCode } else { $null })
        Output = $output
        TimedOut = $timedOut
    }
}

# Every file a running example can generate in examples/ -- matches
# scripts/build_package.ps1's own $generatedTestFiles list and
# scripts/verify_release_artifact.ps1's own forbidden-entries pattern
# (kept in sync by hand across all three; see that script's own comment).
$generatedFiles = @(
    "blanciforti_results.csv",
    "blanciforti_results.txt",
    "quaids_coefficients.tex",
    "quaids_coefficients.md",
    "quaids_coefficients.csv",
    "quaids_income_elasticities.md",
    "quaids_uncompensated_elasticities.tex",
    "quaids_compensated_elasticities.csv",
    "quaids_workflow",
    "quaids_workflow_robust",
    "quaids_workflow_robust_coef.md"
)

function Remove-GeneratedExampleFiles {
    foreach ($name in $generatedFiles) {
        $path = Join-Path $examplesDir $name
        if (Test-Path -LiteralPath $path) {
            Remove-Item -LiteralPath $path -Force -ErrorAction SilentlyContinue
        }
    }
}

# Stage C (audit STAGE_B_RUN.md leftover): a run with no GAUSS error line
# is not enough -- an `errorlog` guard followed by `end`, or any early
# `end`, exits quietly. Each example therefore runs as a temporary copy
# (outside the repo) with one last line appended that prints
# $completionMarker; a run whose output lacks the marker FAILs. The copy
# keeps examples/ as the working directory, so bare #include and loadd()
# paths resolve exactly as for the original file.
$completionMarker = "QUAIDS-EXAMPLE-SMOKE-COMPLETE"
$smokeCopyDir = Join-Path ([System.IO.Path]::GetTempPath()) ("quaids_examples_smoke_" + $PID)
New-Item -ItemType Directory -Force -Path $smokeCopyDir | Out-Null

function New-SmokeCopy {
    param([string]$Example)
    $src = Join-Path $examplesDir $Example
    $dst = Join-Path $smokeCopyDir $Example
    $text = [System.IO.File]::ReadAllText($src)
    $text = $text + [Environment]::NewLine + "print """ + $completionMarker + """;" + [Environment]::NewLine
    [System.IO.File]::WriteAllText($dst, $text)
    return $dst
}

$failed = @()

foreach ($example in $examples) {
    Write-Host ""
    Write-Host "==> $example"
    $cfgForThis = $null
    if ($example -eq "14_tvp_aids_estimation.e") { $cfgForThis = $gaussCfgOverride }
    $smokeCopy = New-SmokeCopy -Example $example
    $result = Invoke-GaussBatch -Exe $GaussExe -Arguments @("-b", "-x", $smokeCopy) -WorkingDirectory $examplesDir -Gauss26Cfg $cfgForThis
    $output = $result.Output
    $output

    $hasGaussError = $output -match "Program execute failed|error G[0-9]+|Program compile failed"
    $completed = $output -match [regex]::Escape($completionMarker)
    if ($result.TimedOut) {
        Write-Host "FAIL  $example (timed out after $TestTimeoutSeconds s)"
        $failed += $example
    } elseif ($hasGaussError) {
        Write-Host "FAIL  $example"
        $failed += $example
    } elseif (-not $completed) {
        Write-Host "FAIL  $example (stopped before its last line: no $completionMarker; an errorlog guard or early end?)"
        $failed += $example
    } else {
        Write-Host "PASS  $example"
    }

    Remove-GeneratedExampleFiles
}

Remove-Item -LiteralPath $smokeCopyDir -Recurse -Force -ErrorAction SilentlyContinue

if ($failed.Count -gt 0) {
    Write-Host ""
    Write-Host "run_examples_smoke.ps1: FAIL -- $($failed -join ', ')"
    exit 1
}

Write-Host ""
Write-Host "run_examples_smoke.ps1: PASS ($($examples.Count) examples)"
