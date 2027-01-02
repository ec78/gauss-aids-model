# run_source_tests.ps1
#
# Milestone 7: runs the package-manifest consistency check, then every
# source-tree test (#include-based, not library-based) in tests/, in one
# shot. Adapted from gauss-qardl's tests/run_source_tests.ps1.
#
# Public release roadmap PR-001/PR-003: also runs
# scripts/verify_public_api.ps1, which checks release-metadata version
# consistency (package.json/CITATION.cff/docs/public-api.json/CHANGELOG.md)
# and reconciles docs/public-api.json's procedure/struct inventory against
# src/ and docs/COMMAND_REFERENCE.md.
#
# Public release roadmap PR-301: also runs scripts/verify_docs_consistency.ps1,
# a targeted documentation-consistency check (defaults table vs. actual coded
# defaults, plus regression guards for two real, confirmed doc contradictions
# found during that milestone's review).
#
# Public release roadmap PR-303: also runs scripts/verify_docs_quality.ps1,
# broader documentation quality gates -- command-reference heading structure,
# internal link/anchor integrity, and keyword-argument spelling in ```gauss
# code snippets.
#
# This repo's tests print their own "PASS"/"FAIL" line per check and a
# final "...: ALL N CHECKS PASSED" (or "N CHECKS FAILED") summary line --
# CLAUDE.md documents that tgauss's process exit code is NOT a reliable
# pass/fail signal for this harness, so this runner checks the printed
# summary line (and any GAUSS-level compile/execute error) rather than
# relying on exit code alone.
#
# quaids_pubtable_test.e requires the pubtable package to be installed
# (this machine has it at c:\gauss26\pkgs\pubtable) -- pass -SkipPubtable
# to skip it on a machine without pubtable.
#
# quaids_curvature_test.e requires the optmt package to be installed
# (this machine has it at c:\gauss26\pkgs\optmt, and it is now a real
# package.json dependency -- see "Milestone 10" in CLAUDE.md) -- pass
# -SkipCurvature to skip it on a machine without optmt.
#
# quaids_curvature_bootstrap_test.e (Milestone 15) refits the whole
# quaidsFit()+quaidsCurvatureFit() pipeline B times per model, which adds
# roughly 45-50s to this script's runtime even at the small B values used
# there -- close to doubling this file's own ~30s baseline. Opt-in via
# -SkipBootstrap's ABSENCE is the default (i.e. it runs unless skipped),
# but the automatic push-triggered CI workflow (.github/workflows/tests.yml)
# passes -SkipBootstrap so routine pushes stay fast; run without the flag
# locally, or as part of release verification, to exercise it.
#
# quaids_robust_bootstrap_test.e (Milestone 20) has the same "refits the
# whole pipeline B times" cost, so it shares the same -SkipBootstrap gate
# rather than introducing a second flag.
#
# TVP-AIDS initiative, Stage 2: quaidstvp_kalman_test.e and the two
# tvp_bad_*_shape.e guard cases require `library cmlmt, tsmt, sslib;` --
# sslib is NOT a package.json dependency (deliberately; see
# src/quaidstvp.src's own Stage 2 header) and was found missing from this
# very machine's C:\gauss26\pkgs once already this initiative (reinstalled
# from gauss-state-space's pinned commit via `git archive`, not assumed
# present) -- so its presence here is not guaranteed the way optmt/pubtable
# are. Pass -SkipTVPKalman to skip these on a machine without sslib
# installed; the automatic push-triggered CI workflow
# (.github/workflows/tests.yml) passes it for exactly that reason. These
# three scripts also need the GAUSS26_CFG override documented in
# CLAUDE.md (tsmt package-shadowing on this machine) -- this script points
# GAUSS26_CFG at tests/gauss26_cfg_override for just these invocations, not
# for any of the others.
#
# TVP-AIDS initiative, Stage 3: quaidstvp_mle_test.e and its four
# tvp_mle_*.e guard cases share this same sslib dependency (and the same
# -SkipTVPKalman flag -- not a new flag, since the underlying reason to
# skip is identical: sslib's presence isn't guaranteed) and the same
# GAUSS26_CFG override.
#
# TVP-AIDS initiative, Stage 4: quaidstvp_smooth_test.e and its two
# tvp_smooth_bad_state_*.e guard cases share the same sslib dependency,
# the same -SkipTVPKalman flag, and the same GAUSS26_CFG override.
#
# TVP-AIDS initiative, Stage 5: quaidstvp_elas_test.e and its three
# tvp_elas_bad_*.e guard cases have NO sslib dependency (a state here is a
# plain vector, not any sslib struct -- see src/quaidstvpelas.src's own
# header) and so are NOT gated behind -SkipTVPKalman/GAUSS26_CFG, unlike
# Stages 2-4.
#
# TVP-AIDS initiative, Stage 6: quaidstvpfit_test.e and its two
# tvpfit_bad_*.e guard cases share the sslib dependency/-SkipTVPKalman
# flag/GAUSS26_CFG override of Stages 2-4 (quaidsTVPFit() calls
# _quaidsTVPMLEFit() internally). Also runs scripts/verify_sslib_pin.ps1
# -Strict once, right before the sslib-dependent tests: a missing sslib
# install or any drift from sslib.pin.json's documented commit fails this
# script immediately, before any GAUSS test runs, so the TVP evidence path
# (including run_release_gate.ps1, which reaches here without
# -SkipTVPKalman) can never pass against an unpinned sslib.
#
# TVP-AIDS promotion P5: quaidstvp_loglik_xcheck_test.e (fixed-Q
# log-likelihood vs a committed statsmodels reference, see
# tests/fixtures/tvp_loglik/README.md) shares the same sslib
# dependency/-SkipTVPKalman flag/GAUSS26_CFG override. It needs no Python
# at test time; the reference is committed.
#
# Private AIDS direct-LM prototype (dev/prototypes/aids_direct_lm/, kept
# out of src/ so it is never packaged or loaded by `library quaids;`; see
# dev/AIDS_DIRECT_LM_DESIGN.md): its quaidsdirect_test.e and five
# directlm_*.e guard cases always run, from tests/ as the working
# directory like every other test. quaidsdirect_evidence_test.e compares
# the prototype exactly against the frozen research code and the
# committed E2 evidence under
# dev/experiments/convergence-anderson/ (read-only) and needs optmt --
# pass -SkipDirectEvidence to skip it. dev/ is never shipped, so in an
# extracted release artifact (no dev/prototypes/aids_direct_lm/ and no
# .git) all prototype checks are skipped with an explicit SKIP
# notice. In a git checkout a missing prototype directory is a hard
# failure, not a skip, so the checks cannot silently disappear there.
# The private symmetric point-estimate MVP wrapper (quaidsdirectmvp.src,
# design section 12 D2) adds quaidsdirectmvp_test.e, which reproduces
# stored SYMMETRY_PROTOCOL.md v1 results bit for bit (read-only against
# dev/prototypes/aids_direct_lm/symmetry/; no optmt needed), and four
# directlm_mvp_*.e refusal guards; both always run with the prototype.
# The private P2 covariance of that MVP (quaidsdirectcov.src, A1 covariance
# protocol section 12) adds quaidsdirectcov_test.e (checked against the
# committed numpy replicas in dev/prototypes/aids_direct_lm/cov_reference/;
# no Python at test time) and six directlm_cov_*.e refusal guards; both
# always run with the prototype.
#
# PR-202 D3 (solution-stability diagnostic, src/quaidsstability.src):
# quaids_stability_test.e and six stability_*.e guards always run. The
# exact-equivalence test against the frozen research procs,
# dev/experiments/pr202_stability_d3/quaidsstability_equiv_test.e, needs
# optmt and dev/, so it runs with the direct-LM evidence test (same
# -SkipDirectEvidence flag, same artifact SKIP / git-checkout FAIL rule).
#
# Roadmap stage E1 (DGP catalogue, tests/quaidsdgp.src, documented in
# dev/DGP_CATALOGUE.md): quaids_dgp_test.e and the dgp_invalid_data.e,
# dgp_unknown_id.e and dgp_bad_spec.e guards always run (no optional
# package, a few seconds).

param(
    [string]$RepoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path,
    [string]$GaussExe = "C:\gauss26\tgauss.exe",
    [switch]$SkipPubtable,
    [switch]$SkipCurvature,
    [switch]$SkipBootstrap,
    [switch]$SkipTVPKalman,
    [switch]$SkipDirectEvidence,
    [int]$TestTimeoutSeconds = 1800
)

$testsDir = Join-Path $RepoRoot "tests"
$scriptsDir = Join-Path $RepoRoot "scripts"

& powershell -ExecutionPolicy Bypass -File (Join-Path $testsDir "verify_package_manifest.ps1") -RepoRoot $RepoRoot
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

& powershell -ExecutionPolicy Bypass -File (Join-Path $scriptsDir "verify_public_api.ps1") -RepoRoot $RepoRoot
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

& powershell -ExecutionPolicy Bypass -File (Join-Path $scriptsDir "verify_docs_consistency.ps1") -RepoRoot $RepoRoot
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

& powershell -ExecutionPolicy Bypass -File (Join-Path $scriptsDir "verify_docs_quality.ps1") -RepoRoot $RepoRoot
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

$gaussTests = @(
    "quaids_schema_test.e",
    "quaids_formula_parity_test.e",
    "quaids_formula_instr_test.e",
    "quaids_synthetic_validation_test.e",
    "quaids_published_validation_test.e",
    "quaids_hypothesis_tests_test.e",
    "quaids_elasticities_test.e",
    "quaids_shares_test.e",
    "quaids_welfare_test.e",
    "quaids_reliability_regression_test.e",
    "quaids_zero_test.e",
    "quaids_robust_test.e",
    "quaids_preflight_test.e",
    "quaids_workflow_test.e",
    "quaids_survey_workflow_test.e",
    "quaids_survey_test.e",
    "quaids_replicate_test.e",
    "quaids_compatibility_test.e",
    "quaids_print_format_test.e",
    "quaids_stability_test.e",
    "quaids_dgp_test.e",
    "quaidstrend_test.e",
    "quaidstvp_test.e",
    "quaidstvp_elas_test.e",
    "quaids_iv_regression_golden_test.e",
    "quaids_exogenous_test.e",
    "quaids_exogenous_published_test.e",
    "quaids_weakiv_test.e",
    "quaids_endogeneity_test.e",
    # Stage O13 (owner decision O13): per-feature exogenous-mode tests
    "quaids_exog_workflow_test.e",
    "quaids_exog_survey_test.e",
    "quaids_exog_robust_test.e",
    "quaids_exog_replicate_test.e",
    "quaids_exog_schema_test.e",
    "quaids_exog_print_format_test.e",
    "quaids_scenario_test.e",
    "quaids_incidence_test.e",
    "quaids_scenario_approx_test.e",
    "quaids_scenario_workflow_test.e",
    "quaids_scenario_recovery_test.e",
    # Owner decision O16: model label/tier for linear x maxiter
    "quaids_model_label_test.e",
    # Stage C of the fresh-user audit (additive API)
    "quaids_post_test.e",
    "quaids_slutzkyfit_test.e",
    "quaids_slutzky_legacy_test.e",
    "quaids_stage_d_test.e",
    "quaids_data_test.e",
    "quaids_stage_e_test.e"
)

# Private direct-LM prototype: present in a source checkout only (see header).
$directLMDir = Join-Path $RepoRoot "dev\prototypes\aids_direct_lm"
$hasDirectLM = Test-Path -LiteralPath $directLMDir -PathType Container
$isGitCheckout = Test-Path -LiteralPath (Join-Path $RepoRoot ".git")
$directLMMissing = $false
if ($hasDirectLM) {
    $gaussTests += "..\dev\prototypes\aids_direct_lm\quaidsdirect_test.e"
    $gaussTests += "..\dev\prototypes\aids_direct_lm\quaidsdirectmvp_test.e"
    $gaussTests += "..\dev\prototypes\aids_direct_lm\quaidsdirectcov_test.e"
    if (-not $SkipDirectEvidence) {
        $gaussTests += "..\dev\prototypes\aids_direct_lm\quaidsdirect_evidence_test.e"
        $gaussTests += "..\dev\experiments\pr202_stability_d3\quaidsstability_equiv_test.e"
    } else {
        Write-Host "SKIP  quaidsdirect_evidence_test.e and pr202_stability_d3\quaidsstability_equiv_test.e (-SkipDirectEvidence)"
    }
} elseif ($isGitCheckout) {
    Write-Host "FAIL  private direct-LM prototype missing from a git checkout: $directLMDir"
    $directLMMissing = $true
} else {
    Write-Host "SKIP  private direct-LM prototype tests (quaidsdirect_test.e, quaidsdirectmvp_test.e, quaidsdirectcov_test.e, quaidsdirect_evidence_test.e, pr202_stability_d3 quaidsstability_equiv_test.e, 5 directlm_*.e, 4 directlm_mvp_*.e and 6 directlm_cov_*.e guards): $directLMDir not present (dev/ is not shipped in release artifacts)"
}

if (-not $SkipPubtable) {
    $gaussTests += "quaids_pubtable_test.e"
    $gaussTests += "quaids_pubtable_ext_test.e"
    $gaussTests += "quaids_pubtable_names_test.e"
}

if (-not $SkipCurvature) {
    $gaussTests += "quaids_curvature_test.e"
}

if (-not $SkipBootstrap) {
    $gaussTests += "quaids_curvature_bootstrap_test.e"
    $gaussTests += "quaids_robust_bootstrap_test.e"
    # Stage O13: exogenous-mode bootstrap (small B, hand-reproduced replicates)
    $gaussTests += "quaids_exog_robust_bootstrap_test.e"
    # D-C4.3: refit-and-reaggregate replication of the scenario engine
    # (one quaidsFit() per replicate or bootstrap draw).
    $gaussTests += "quaids_scenario_replicate_test.e"
}

$sslibTests = @()
if (-not $SkipTVPKalman) {
    # Hard gate (-Strict): an absent or drifted sslib install fails here,
    # before any GAUSS test runs, rather than surfacing later as a confusing
    # low-level compile/filter error or a pass against unpinned code.
    & powershell -ExecutionPolicy Bypass -File (Join-Path $scriptsDir "verify_sslib_pin.ps1") -RepoRoot $RepoRoot -Strict
    if ($LASTEXITCODE -ne 0) {
        Write-Host "FAIL  sslib pin verification (scripts/verify_sslib_pin.ps1 -Strict); pass -SkipTVPKalman only on a machine without the pinned sslib"
        exit $LASTEXITCODE
    }

    $sslibTests += "quaidstvp_kalman_test.e"
    $gaussTests += "quaidstvp_kalman_test.e"
    $sslibTests += "quaidstvp_mle_test.e"
    $gaussTests += "quaidstvp_mle_test.e"
    $sslibTests += "quaidstvp_smooth_test.e"
    $gaussTests += "quaidstvp_smooth_test.e"
    $sslibTests += "quaidstvpfit_test.e"
    $gaussTests += "quaidstvpfit_test.e"
    $sslibTests += "quaidstvpdiag_test.e"
    $gaussTests += "quaidstvpdiag_test.e"
    $sslibTests += "quaidstvp_loglik_xcheck_test.e"
    $gaussTests += "quaidstvp_loglik_xcheck_test.e"
}

$gaussCfgOverride = Join-Path $testsDir "gauss26_cfg_override"

function Invoke-GaussBatch {
    param(
        [string]$Exe,
        [string[]]$Arguments,
        [string]$Gauss26Cfg = $null,
        [int]$TimeoutSeconds = $TestTimeoutSeconds
    )

    # TVP-AIDS promotion P7: per-test wall-clock timeout. Before this, one
    # hung GAUSS job (quaidstvpfit_test.e once sat ~59 minutes in a single
    # non-converging CMLMT fit) blocked the whole suite indefinitely. On
    # expiry the tgauss process tree is killed and the result is flagged
    # TimedOut, which both callers below report as a FAIL. The default
    # (-TestTimeoutSeconds, 1800 s) is far above the slowest legitimate
    # test; 0 disables the timeout.

    # Milestone 15 finding: reading stdout fully (ReadToEnd()) before
    # touching stderr is a classic .NET Process deadlock -- if the child
    # writes enough to BOTH streams to fill their OS pipe buffers before
    # either is drained, the child blocks mid-write while this script
    # blocks reading the other stream, and neither side ever proceeds.
    # quaids_curvature_bootstrap_test.e's QUAIDS block routinely prints
    # dozens to hundreds of "Optmt: function evaluation failed" lines to
    # stderr (a normal, expected side effect of optmt hitting a bad
    # bootstrap resample -- see that test's own header), enough volume to
    # hit exactly this deadlock; a run through this function hung for
    # hours where running the same file directly (tgauss -b -x ...) never
    # did, since a direct console run has no pipe buffer to fill. Fixed by
    # draining both streams asynchronously via events instead of
    # sequential ReadToEnd() calls.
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
    $psi.WorkingDirectory = $testsDir
    if ($Gauss26Cfg) {
        # sslib-dependent scripts only (see the TVP-AIDS Stage 2 comment
        # above param()) -- the tsmt package-shadowing fix from CLAUDE.md,
        # scoped to just this child process's environment so it cannot
        # affect any other test invoked by this script.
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
        $output += "`r`nTIMEOUT: killed after $TimeoutSeconds s (run_source_tests.ps1 -TestTimeoutSeconds)`r`n"
    }

    [pscustomobject]@{
        # $null if even taskkill could not end the process.
        ExitCode = $(if ($proc.HasExited) { $proc.ExitCode } else { $null })
        Output = $output
        TimedOut = $timedOut
    }
}

$failed = @()
if ($directLMMissing) { $failed += "dev\prototypes\aids_direct_lm (missing)" }

$guardTests = @(
    [pscustomobject]@{
        Script = "guard_error_cases\robust_nonconverged_qout.e"
        Expected = "quaidsRobustFit: qOut must come from a converged quaidsFit() result."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_bad_cluster_length.e"
        Expected = "quaidsRobustFit: clusterId must be scalar 0 or a Tx1 vector matching the sample."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_one_cluster.e"
        Expected = "quaidsRobustFit: cluster-robust SE require at least two clusters."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\curvature_nonconverged_qout.e"
        Expected = "quaidsCurvatureFit: qOut must come from a converged quaidsFit() result."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\curvature_invalid_sym.e"
        Expected = "quaidsCurvatureFit: qOut must have a valid homogeneity+symmetry-constrained estimate (qOut.symValid=1)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaids_bad_b0_shape.e"
        Expected = "quaidsFit: aCtl.b0 must be scalar 0 or an ng x n reduced raw coefficient matrix matching qOut.homogB."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaids_scalar_weight.e"
        Expected = "quaidsFit: weight must be scalar 0 or a Tx1 vector matching the number of observations."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_scalar_weight.e"
        Expected = "quaidsRobustFit: weight must be scalar 0 or a Tx1 vector matching the number of observations."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_bootstrap_scalar_weight.e"
        Expected = "quaidsRobustBootstrapFit: weight must be scalar 0 or a Tx1 vector matching the number of observations."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\workflow_scalar_weight.e"
        Expected = "quaidsWorkflowFit: weight must be scalar 0 or a Tx1 vector matching the number of observations."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\replicate_bad_weights_shape.e"
        Expected = "quaidsReplicateWeightFit: replicateWeights must have one row per observation."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\replicate_negative_scale_factor.e"
        Expected = "quaidsReplicateWeightFit: scaleFactor must be positive."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\replicate_scalar_weight.e"
        Expected = "quaidsFit: weight must be scalar 0 or a Tx1 vector matching the number of observations."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaids_set_homogeneity_invalid.e"
        Expected = "quaidsSetHomogeneity: homogeneous must be scalar 0 or 1."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\trend_requires_homogenous.e"
        Expected = 'quaidsTrendFit: requires homogeneity imposed, aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry")'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\tvp_elas_bad_linear.e"
        Expected = "quaidsTVPElasFit: aCtl.linear must be 1"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\tvp_elas_bad_state_length.e"
        Expected = "quaidsTVPElasFit: state must be a k_states x 1 vector"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\tvp_elas_bad_prices_length.e"
        Expected = "quaidsTVPElasFit: prices must be an n x 1 vector of ABSOLUTE log prices"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_bad_shape.e"
        Expected = "quaidsStabilityMultiStart: inputs must be conformable"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_scalar_weight.e"
        Expected = "quaidsStabilityMultiStart: inputs must be conformable"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_missing_data.e"
        Expected = "quaidsStabilityMultiStart: input data must not contain missing values."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_bad_actl.e"
        Expected = "quaidsStabilityMultiStart: aCtl must have scalar maxiter (a positive integer), linear and homogenous (0 or 1), err > 0 and relax in (0, 1]."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_fractional_maxiter.e"
        Expected = "quaidsStabilityMultiStart: aCtl must have scalar maxiter (a positive integer), linear and homogenous (0 or 1), err > 0 and relax in (0, 1]."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_cheap_bad_qout.e"
        Expected = "quaidsStabilityDiagnostics: qOut must be a quaidsOut returned by quaidsFit()"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\exog_set_mode_invalid.e"
        Expected = 'quaidsSetExpenditureMode: mode must be "iv" or "exogenous", got "exog".'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\exog_bad_control_value.e"
        Expected = 'quaidsFit: aCtl.exogenous must be 0 (IV, the default) or 1 (exogenous); use quaidsSetExpenditureMode().'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\exog_instr_zero_iv_mode.e"
        Expected = 'quaidsFit: instr = 0 (no instruments) is allowed only in exogenous mode'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\formula_instr_zero_iv_mode.e"
        Expected = 'quaidsFit: instr = 0 (no instruments) is allowed only in exogenous mode'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\exogtest_on_exogenous_fit.e"
        Expected = 'quaidsExogeneityTest: qOut has no u coefficients (an exogenous-mode fit, nu = 0)'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\exogtest_bad_v_shape.e"
        Expected = 'quaidsExogeneityTest: v must be a 45 x 45 covariance of vec(qOut.bestB), the basis of qOut.bestV.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\weakiv_scalar_instr.e"
        Expected = 'quaidsWeakIVFit: instr must be a T x L matrix of excluded instruments (L >= 1)'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\weakiv_bad_cluster_length.e"
        Expected = 'quaidsWeakIVFit: clusterId must be scalar 0 or a Tx1 vector matching the sample.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\weakiv_scalar_weight.e"
        Expected = 'quaidsWeakIVFit: weight must be scalar 0 or a Tx1 vector matching the number of observations.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\zero_exogenous_unsupported.e"
        Expected = 'quaidsZeroFit: exogenous-expenditure mode is not supported by this procedure'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\trend_exogenous_unsupported.e"
        Expected = 'quaidsTrendFit: exogenous-expenditure mode is not supported by this procedure'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_exogenous_unsupported.e"
        Expected = 'quaidsStabilityDiagnostics: exogenous-expenditure mode is not supported by this procedure'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\curvature_exogenous_unsupported.e"
        Expected = 'quaidsCurvatureFit: exogenous-expenditure mode is not supported by this procedure'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\curvature_bootstrap_exogenous_unsupported.e"
        Expected = 'quaidsCurvatureBootstrapFit: exogenous-expenditure mode is not supported by this procedure'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\stability_multistart_exogenous_unsupported.e"
        Expected = 'quaidsStabilityMultiStart: exogenous-expenditure mode is not supported by this procedure'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_p0_columns.e"
        Expected = 'quaidsHouseholdWelfareFit: P0 must have one column per good (cols(b)).'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_row_mismatch.e"
        Expected = 'quaidsHouseholdWelfareFit: totexp, intcpt and P0 must have the same number of rows (H; P0 may be 1 x n).'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_advalorem_rate.e"
        Expected = 'quaidsScenarioAdValorem: tax rates must be finite and greater than -1 (t0, t1 > -1).'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_passthrough.e"
        Expected = 'quaidsScenarioAdValorem: pass-through rho must be a scalar (or 1 x n) in [0, 1].'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_specific_nonpositive.e"
        Expected = 'quaidsScenarioApply: the specific tax makes a new price non-positive (exp(P0) + rho*(tau1 - tau0) <= 0).'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\incidence_bad_weight.e"
        Expected = 'quaidsWelfareIncidence: the survey weight must be an H x 1 vector of positive, finite values.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\incidence_singleton_psu.e"
        Expected = 'quaidsWelfareIncidence: a stratum has a single sampled PSU (des.singletonPSU = "error"); use "certainty" or "centered".'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\incidence_bad_fpc.e"
        Expected = 'quaidsWelfareIncidence: fpc is inconsistent (a fraction outside [0, 1], a PSU population count below the number of sampled PSUs, or not constant within a stratum).'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\incidence_bad_groups.e"
        Expected = 'quaidsWelfareIncidence: grp must be scalar 0 or an H x 1 vector of finite group codes.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quantile_bad_k.e"
        Expected = 'quaidsWeightedQuantileGroups: k must be an integer between 1 and the number of distinct values of y.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_replicate_rows.e"
        Expected = 'quaidsScenarioReplicateFit: P0 must have one row per estimation observation (rows(P0) == rows(w)): the same weight drives the refit and the reaggregation.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_replicate_scale.e"
        Expected = 'quaidsScenarioReplicateFit: scaleFactor must be a positive scalar or an R x 1 vector matching replicateWeights'' column count.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_workflow_nonconverged.e"
        Expected = 'quaidsScenarioWorkflowFit: the base fit did not converge (postValid /= 1); no scenario is evaluated.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_oninvalid_error.e"
        Expected = 'quaidsHouseholdWelfareFit: at least one household is invalid and onInvalid = "error" (rerun with "flag" and inspect invalidReason).'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_b_extra_rows.e"
        Expected = 'quaidsHouseholdWelfareFit: b has more rows than the shifters in intcpt and the model in aCtl imply (intercepts, shifters, gamma, beta[, lambda]); pass the intcpt b was estimated with.'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\dgp_invalid_data.e"
        Expected = "_quaidsDGPGenerate: generated data are invalid"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\dgp_unknown_id.e"
        Expected = "_quaidsDGPSpec: unknown design id"
    },
    [pscustomobject]@{
        Script = "guard_error_cases\dgp_bad_spec.e"
        Expected = "_quaidsDGPCheckSpec: spec must be a 27x1 vector"
    },
    # Stage C of the fresh-user audit (additive API)
    [pscustomobject]@{
        Script = "guard_error_cases\evalpoint_bad_prices.e"
        Expected = "quaidsEvalPoint: prices must be T x n, the matrix passed to quaidsFit() (T = 200, n = 5)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\evalpoint_negative_weight.e"
        Expected = "quaidsEvalPoint: weight must be nonnegative."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\setnames_bad_count.e"
        Expected = "quaidsSetNames: goodNames must hold 5 names (qOut.n = 5); it holds 2."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\setnames_no_shifters.e"
        Expected = "quaidsSetNames: shifterNames was given, but the fit has none (qOut.nint = 0); pass 0."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\namevector_duplicate.e"
        Expected = "quaidsNameVector: names must be distinct in their first 8 characters (a legacy name cell holds 8 characters)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\addendog_bad_v.e"
        Expected = "quaidsAddEndogTest: v must be scalar 0 (use qOut.bestV) or a covariance of vec(qOut.bestB)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_no_constant.e"
        Expected = "quaidsSlutzkyFit: intcptPt must start with the constant 1 (1 + nint rows, as quaidsEvalPoint() returns it)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_bad_tol.e"
        Expected = "quaidsSlutzkyFit: tol must be a nonnegative scalar."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkysample_no_constant.e"
        Expected = "quaidsSlutzkySampleFit: the first column of intcpt must be the constant 1 in every row (qOut.intcptFull)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\fulldata_length_mismatch.e"
        Expected = "quaidsFullData: shareVars and priceVars must be the same length (one price column per share column, in matching order)."
    },
    # Stage C review fixes
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_exog_no_constant.e"
        Expected = "quaidsSlutzkyFit: intcptPt must start with the constant 1 (1 + nint rows, as quaidsEvalPoint() returns it)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_exog_dropped_shifter.e"
        Expected = "quaidsSlutzkyFit: b must be qOut.bestB of a fit with this aCtl: one column per good and 7 rows (1 + nint + n + 1, +1 for QUAIDS, +1 for the u row of an IV fit); see quaidsEvalPoint()."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkysample_exog_no_constant.e"
        Expected = "quaidsSlutzkySampleFit: the first column of intcpt must be the constant 1 in every row (qOut.intcptFull)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_negative_variance.e"
        Expected = "quaidsSlutzkyFit: v has a materially negative variance on its diagonal; it is not a covariance matrix."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_nonfinite_v.e"
        Expected = "quaidsSlutzkyFit: v must be finite (no missing, NaN or infinite values)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_bad_v_dims.e"
        Expected = "quaidsSlutzkyFit: v must be the covariance of vec(b) (rows(b)*cols(b) square), e.g. qOut.bestV."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_nonscalar_tol.e"
        Expected = "quaidsSlutzkyFit: tol must be a nonnegative scalar."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_inf_tol.e"
        Expected = "quaidsSlutzkyFit: tol must be a finite nonnegative scalar."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkysample_nan_tol.e"
        Expected = "quaidsSlutzkySampleFit: tol must be a finite nonnegative scalar."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\evalpoint_inf_weight.e"
        Expected = "quaidsEvalPoint: weight must contain only finite, non-missing values (no NaN or infinity)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\evalpoint_nan_weight.e"
        Expected = "quaidsEvalPoint: weight must contain only finite, non-missing values (no NaN or infinity)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\evalpoint_weight_sum_overflow.e"
        Expected = "quaidsEvalPoint: the total weight is not finite (it overflows); rescale the weights."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\printworkflow_bad_setype.e"
        Expected = "printQuaidsWorkflow: seType must be `"classical`" or `"robust`"."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\slutzkyfit_indefinite_jvj.e"
        Expected = "quaidsSlutzkyFit: the delta-method covariance J*v*J' has a materially negative variance; v is not a valid covariance of vec(b)."
    }
,
    # Stage D (0.8.0): U13 errorlog guards, quaidsFit row counts, U8, ptFromQuaids
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_cols_mismatch.e"
        Expected = "quaidsFit: prices and w must have the same number of columns (one log-price column per share)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_totexp_rows.e"
        Expected = "quaidsFit: prices and totexp must have one row per row of w (totexp a T x 1 vector)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_prices_rows.e"
        Expected = "quaidsFit: prices and totexp must have one row per row of w (totexp a T x 1 vector)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_intcpt_rows.e"
        Expected = "quaidsFit: intcpt must be scalar 0 or have one row per row of w."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_instr_rows.e"
        Expected = "quaidsFit: instr must have one row per row of w."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfull_length_mismatch.e"
        Expected = "quaidsFull: shareVars and priceVars must be the same length (one price column per share column, in matching order)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\homogtest_requires_unconstrained.e"
        Expected = 'quaidsHomogeneityTest: requires an unconstrained fit; set aCtl = quaidsSetRestrictions(aCtl, "none") before quaidsFit().'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\jointtest_requires_unconstrained.e"
        Expected = 'quaidsJointTest: requires an unconstrained fit; set aCtl = quaidsSetRestrictions(aCtl, "none") before quaidsFit().'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quadtest_requires_unconstrained.e"
        Expected = 'quaidsQuadraticTest: requires an unconstrained fit; set aCtl = quaidsSetRestrictions(aCtl, "none") before quaidsFit().'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quadtest_requires_quaids.e"
        Expected = "quaidsQuadraticTest: requires a QUAIDS fit (aCtl.linear = 0); an AIDS fit never estimates a quadratic (lambda) term to test."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_weighted_fit_no_weight.e"
        Expected = "quaidsRobustFit: qOut was fitted with a sampling weight; pass the same vector as weight=."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_unweighted_fit_with_weight.e"
        Expected = "quaidsRobustFit: qOut was fitted without a sampling weight (or with a constant one); omit weight or pass 0."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_different_weight.e"
        Expected = "quaidsRobustFit: weight is not the vector used in the fit (normalized to sum to nobs, it differs from qOut.weightNorm; a rescaled copy is accepted)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_rows_mismatch.e"
        Expected = "quaidsRobustFit: w has a different number of rows from the fitted sample (qOut.nobs)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_intcpt_scalar_nonzero.e"
        Expected = "quaidsFit: intcpt must be scalar 0 or have one row per row of w."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_intcpt_scalar_missing.e"
        Expected = "quaidsFit: intcpt must be scalar 0 or have one row per row of w."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_instr_scalar_nonzero.e"
        Expected = "quaidsFit: instr must have one row per row of w."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_instr_scalar_missing.e"
        Expected = "quaidsFit: instr must have one row per row of w."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\quaidsfit_totexp_two_cols.e"
        Expected = "quaidsFit: prices and totexp must have one row per row of w (totexp a T x 1 vector)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_kish_collision.e"
        Expected = "quaidsRobustFit: weight is not the vector used in the fit (normalized to sum to nobs, it differs from qOut.weightNorm; a rescaled copy is accepted)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_permuted_weight.e"
        Expected = "quaidsRobustFit: weight is not the vector used in the fit (normalized to sum to nobs, it differs from qOut.weightNorm; a rescaled copy is accepted)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_zero_weight_swap.e"
        Expected = "quaidsRobustFit: weight is not the vector used in the fit (normalized to sum to nobs, it differs from qOut.weightNorm; a rescaled copy is accepted)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_tiny_weight_swap.e"
        Expected = "quaidsRobustFit: weight is not the vector used in the fit (normalized to sum to nobs, it differs from qOut.weightNorm; a rescaled copy is accepted)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robust_near_constant_weight.e"
        Expected = "quaidsRobustFit: qOut was fitted without a sampling weight (or with a constant one); omit weight or pass 0."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\robustfull_weighted_fit_no_weight.e"
        Expected = "quaidsRobustFit: qOut was fitted with a sampling weight; pass the same vector as weight=."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\curvature_fit_requires_homogeneity.e"
        Expected = 'quaidsCurvatureFit: qOut must come from a homogeneity+symmetry-constrained fit (aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry"))'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\curvature_requires_homogeneity.e"
        Expected = 'quaidsCurvatureBootstrapFit: requires homogeneity imposed, aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry")'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\setmodel_bad_model.e"
        Expected = 'quaidsSetModel: model must be "la-aids", "aids", "stone-quaids" or "quaids", got "la-quaids".'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\setrestrictions_bad_value.e"
        Expected = 'quaidsSetRestrictions: restrictions must be "homogeneity+symmetry" or "none", got "homogeneity".'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\othnam_too_few_names.e"
        Expected = 'quaidsFit: aCtl.othnam has 1 name(s); the fit needs its shifter, good and instrument names in that order'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\fullfit_name_collision.e"
        Expected = "quaidsNameVector: names must be distinct in their first 8 characters (a legacy name cell holds 8 characters)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\controlnames_count_mismatch.e"
        Expected = 'quaidsFit: aCtl.goodNames has 3 name(s), but the fit has 5; see quaidsSetControlNames().'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\survey_workflow_requires_weight.e"
        Expected = 'quaidsSurveyWorkflowFit: weight= is required: a T x 1 sampling-weight vector'
    },
    [pscustomobject]@{
        Script = "guard_error_cases\scenario_workflow_bad_cluster_string.e"
        Expected = 'quaidsScenarioWorkflowFit: clusterId must be 0, an H x 1 cluster vector (for example des.psu), or omitted.'
    }
)

if (-not $SkipPubtable) {
    $guardTests += @(
    [pscustomobject]@{
        Script = "guard_error_cases\ptfromquaids_nonconverged.e"
        Expected = "ptFromQuaids: qOut.converged is not 1; a fit that did not converge is not exported."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\ptmodelfromquaids_nonconverged.e"
        Expected = "ptModelFromQuaids: qOut.converged is not 1; a fit that did not converge is not exported."
    }
    )
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\ptfromquaidsv_nonconverged.e"
        Expected = "ptFromQuaidsV: qOut.converged is not 1; a fit that did not converge is not exported."
    }
    $guardTests += @(
    [pscustomobject]@{
        Script = "guard_error_cases\ptworkflowv_no_robust.e"
        Expected = "ptTablesFromQuaidsWorkflowV: robust SEs were not computed (wfOut.postRobustValid is not 1)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\ptworkflowv_bad_setype.e"
        Expected = "ptTablesFromQuaidsWorkflowV: seType must be `"classical`" or `"robust`"."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\ptincidence_bad_setype.e"
        Expected = "ptFromQuaidsIncidence: seType must be `"param`" or `"design`" (the two components are separate and are not added)."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\ptmodelv_bad_eqidx.e"
        Expected = "ptModelFromQuaidsV: eqIdx must be between 1 and qOut.n."
    },
    [pscustomobject]@{
        Script = "guard_error_cases\ptmodelv_duplicate_names.e"
        Expected = "ptModelFromQuaidsV: coefficient row names are not distinct (`"BETA_LX`" appears twice); give distinct good, shifter and instrument names with quaidsSetNames()."
    }
    )
}

if ($hasDirectLM) {
    $guardTests += @(
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_quaids_rejected.e"
        Expected = "_quaidsDirectFit: aCtl.linear must be 1 (AIDS only; QUAIDS is not supported by this prototype)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_homogenous_zero.e"
        Expected = "_quaidsDirectFit: aCtl.homogenous must be 1 (homogeneity-constrained estimation only)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_user_b0.e"
        Expected = "_quaidsDirectFit: aCtl.b0 must be scalar 0 (user starting values are not supported by this prototype)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_bad_shape.e"
        Expected = "_quaidsDirectFit: inputs must be conformable"
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_missing_data.e"
        Expected = "_quaidsDirectFit: input data must not contain missing values."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_mvp_weights.e"
        Expected = "_quaidsSymMvpFit: sampling weights are not supported (unweighted estimation only; omit the weight argument)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_mvp_homogenous_zero.e"
        Expected = "_quaidsSymMvpFit: aCtl.homogenous must be 1 (symmetry is imposed together with homogeneity)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_mvp_user_b0.e"
        Expected = "_quaidsSymMvpFit: aCtl.b0 must be scalar 0 (user starting values are not supported)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_mvp_quaids_rejected.e"
        Expected = "_quaidsSymMvpFit: aCtl.linear must be 1 (AIDS only; QUAIDS is not supported)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_cov_not_ok.e"
        Expected = "_quaidsSymMvpCov: mOut.ok must be 1 (no symmetric estimate to compute a covariance for)."
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_cov_bad_cluster.e"
        Expected = "_quaidsSymMvpCov: clusterId must be scalar 0 or a T x 1 vector of cluster labels"
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_cov_data_mismatch.e"
        Expected = "_quaidsSymMvpCov: the data do not reproduce mOut's first stage"
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_cov_w_mismatch.e"
        Expected = "_quaidsSymMvpCov: -ln det(Sigma) at mOut.bRaw does not reproduce mOut.crit"
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_cov_alpha0.e"
        Expected = "_quaidsSymMvpCov: aCtl.alpha0 must be 0"
    },
    [pscustomobject]@{
        Script = "..\dev\prototypes\aids_direct_lm\guard_error_cases\directlm_cov_one_cluster.e"
        Expected = "_quaidsSymMvpCov: clusterId must be scalar 0 or a T x 1 vector of cluster labels"
    }
    )
}

if (-not $SkipTVPKalman) {
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_bad_Q_shape.e"
        Expected = "_quaidsTVPBuildModel: Q must be k_states x k_states"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_bad_H_shape.e"
        Expected = "_quaidsTVPBuildModel: H must be n1 x n1."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_mle_bad_q0_shape.e"
        Expected = "_quaidsTVPMLEFit: q0 must be k_states x 1"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_mle_nonpositive_q0.e"
        Expected = "_quaidsTVPMLEFit: every element of q0 (starting Q diagonal) must be strictly positive."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_mle_bad_H_shape.e"
        Expected = "_quaidsTVPMLEFit: H must be n1 x n1."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_mle_bad_y_shape.e"
        Expected = "_quaidsTVPMLEFit: y must be nobs x n1"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_smooth_bad_state_rows.e"
        Expected = "_quaidsTVPSmoothFit: rslt.filtered_state must have tvpm.k_states rows"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvp_smooth_bad_state_cols.e"
        Expected = "_quaidsTVPSmoothFit: rslt.filtered_state must have tvpm.nobs columns"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_bad_H_shape.e"
        Expected = "_quaidsTVPMLEFit: H must be n1 x n1."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_bad_q0_shape.e"
        Expected = "_quaidsTVPMLEFit: q0 must be k_states x 1"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_nonpositive_maxiters.e"
        Expected = "quaidsTVPFit: tvpCtl.maxIters must be a finite positive integer"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_fractional_maxiters.e"
        Expected = "quaidsTVPFit: tvpCtl.maxIters must be a finite positive integer"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_nonscalar_maxiters.e"
        Expected = "quaidsTVPFit: tvpCtl.maxIters must be a scalar."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_nonpositive_maxtime.e"
        Expected = "quaidsTVPFit: tvpCtl.maxTime must be a finite positive number of minutes"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_infinite_maxtime.e"
        Expected = "quaidsTVPFit: tvpCtl.maxTime must be a finite positive number of minutes"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_missing_maxiters.e"
        Expected = "quaidsTVPFit: tvpCtl.maxIters must be a finite positive integer"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_nan_maxiters.e"
        Expected = "quaidsTVPFit: tvpCtl.maxIters must be a finite positive integer"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_missing_maxtime.e"
        Expected = "quaidsTVPFit: tvpCtl.maxTime must be a finite positive number of minutes"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpfit_nan_maxtime.e"
        Expected = "quaidsTVPFit: tvpCtl.maxTime must be a finite positive number of minutes"
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpdiag_bad_scale.e"
        Expected = "quaidsTVPDiagnostics: scaleRatio must be a finite numeric scalar strictly between 0 and 1."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpdiag_multi_bad_scale.e"
        Expected = "quaidsTVPMultiStartDiagnostics: scaleRatio must be a finite numeric scalar strictly between 0 and 1."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpdiag_multi_bad_q0.e"
        Expected = "quaidsTVPMultiStartDiagnostics: q0 must be a finite, strictly positive k_states x 1 vector."
    }
    $guardTests += [pscustomobject]@{
        Script = "guard_error_cases\tvpdiag_multi_bad_derived_start.e"
        Expected = "quaidsTVPMultiStartDiagnostics: every derived 0.1x/1x/10x q0 start must remain finite and strictly positive."
    }
}

$sslibGuardScripts = @(
    "guard_error_cases\tvp_bad_Q_shape.e",
    "guard_error_cases\tvp_bad_H_shape.e",
    "guard_error_cases\tvp_mle_bad_q0_shape.e",
    "guard_error_cases\tvp_mle_nonpositive_q0.e",
    "guard_error_cases\tvp_mle_bad_H_shape.e",
    "guard_error_cases\tvp_mle_bad_y_shape.e",
    "guard_error_cases\tvp_smooth_bad_state_rows.e",
    "guard_error_cases\tvp_smooth_bad_state_cols.e",
    "guard_error_cases\tvpfit_bad_H_shape.e",
    "guard_error_cases\tvpfit_bad_q0_shape.e",
    "guard_error_cases\tvpfit_nonpositive_maxiters.e",
    "guard_error_cases\tvpfit_fractional_maxiters.e",
    "guard_error_cases\tvpfit_nonscalar_maxiters.e",
    "guard_error_cases\tvpfit_nonpositive_maxtime.e",
    "guard_error_cases\tvpfit_infinite_maxtime.e",
    "guard_error_cases\tvpfit_missing_maxiters.e",
    "guard_error_cases\tvpfit_nan_maxiters.e",
    "guard_error_cases\tvpfit_missing_maxtime.e",
    "guard_error_cases\tvpfit_nan_maxtime.e",
    "guard_error_cases\tvpdiag_bad_scale.e",
    "guard_error_cases\tvpdiag_multi_bad_scale.e",
    "guard_error_cases\tvpdiag_multi_bad_q0.e",
    "guard_error_cases\tvpdiag_multi_bad_derived_start.e"
)

foreach ($guard in $guardTests) {
    Write-Host ""
    Write-Host "==> $($guard.Script) (expected guard error)"
    $cfgForThis = $null
    if ($sslibGuardScripts -contains $guard.Script) { $cfgForThis = $gaussCfgOverride }
    $result = Invoke-GaussBatch -Exe $GaussExe -Arguments @("-b", "-x", $guard.Script) -Gauss26Cfg $cfgForThis
    $output = $result.Output
    $output

    if ($result.TimedOut) {
        Write-Host "FAIL  timed out after $TestTimeoutSeconds s"
        $failed += $guard.Script
    } elseif ($output -match [regex]::Escape($guard.Expected)) {
        Write-Host "PASS  expected guard diagnostic observed"
    } else {
        Write-Host "FAIL  expected guard diagnostic not observed: $($guard.Expected)"
        $failed += $guard.Script
    }
}

foreach ($test in $gaussTests) {
    Write-Host ""
    Write-Host "==> $test"
    $cfgForThis = $null
    if ($sslibTests -contains $test) { $cfgForThis = $gaussCfgOverride }
    $result = Invoke-GaussBatch -Exe $GaussExe -Arguments @("-b", "-x", $test) -Gauss26Cfg $cfgForThis
    $output = $result.Output
    $output

    $hasGaussError = $output -match "Program execute failed|error G[0-9]+|Program compile failed"
    $hasPassSummary = $output -match "ALL \d+ CHECKS PASSED"
    $hasFailSummary = $output -match "\d+ CHECKS FAILED"

    if ($result.TimedOut) {
        Write-Host "FAIL  timed out after $TestTimeoutSeconds s"
    }
    if ($result.TimedOut -or $hasGaussError -or $hasFailSummary -or -not $hasPassSummary) {
        $failed += $test
    }
}

if ($failed.Count -gt 0) {
    Write-Host ""
    Write-Host "run_source_tests.ps1: FAIL -- $($failed -join ', ')"
    exit 1
}

Write-Host ""
Write-Host "run_source_tests.ps1: PASS"
