<#
dc2_runner_lib.ps1 -- decision logic of run_dc2.ps1 (protocol
dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1, sections 5, 9.3, 10.2), kept
free of side effects so test_run_dc2.ps1 can test it. Dot-sourced by
run_dc2.ps1. Every decision reads run_log.txt lines (array of strings).

Run-log events written by the runner (each line "<timestamp> <event>"):
  CELL-COMPLETE c=N sec=S rows=R mode=M
  INTEGRITY c=N mode=M sec=S manifest=H <why> ...
  INTEGRITY-RERUN c=N mode=M manifest=H ...
  INTEGRITY-RERUN c=N mode=study manifest=H (gdet-rerun after the last G-DET FAIL: ...) ...
  INTERRUPTION c=N mode=M ...
  PROJECTION after c=N elapsed=E projected_total=P cap=C powerR=R
  STOP projection over the 6 h cap before cell 201 ...
  STOP projection over the 6 h cap with power R = 500 ...
  STOPPED-REVISION ...
  PAUSE 6 h of cell time reached after c=N ...
  DECISION ...
dc2_analyze.py writes G-DET PASS / G-DET FAIL lines (det-check) at the
start of a line, with no timestamp; runner events follow the timestamp.
#>

$Dc2CapSeconds = 6 * 3600

function Get-AllCells { return @(101..136) + @(141..143) + @(201..380) }
function Get-CellInfo([int]$c) {
    if ($c -ge 101 -and $c -le 136) { $x = $c - 101; return @{ blk = 1; m = [math]::Floor($x / 12) + 1; t = [math]::Floor(($x % 12) / 4) + 1 } }
    if ($c -ge 141 -and $c -le 143) { return @{ blk = 2; m = $c - 140; t = 0 } }
    if ($c -ge 201 -and $c -le 380) { $x = $c - 201; return @{ blk = 3; m = [math]::Floor($x / 60) + 1; t = [math]::Floor(($x % 60) / 20) + 1 } }
    throw "invalid cell $c"
}
function Get-CellR([int]$c, [int]$pr) { if ((Get-CellInfo $c).blk -eq 3) { return $pr } return 2000 }
# Section 10.2 prediction: p(m, T) = probe time at T = 3000 x T/3000,
# floor 0.003 s, x 2.5 harness; cell time R_c x p.
function Get-Predicted([int]$c, [int]$pr) {
    $i = Get-CellInfo $c
    $tv = @(0, 250, 1000, 3000)
    $tobs = if ($i.blk -eq 2) { 100 } else { $tv[$i.t] }
    $p3 = @(0, 0.008, 0.016, 0.023)[$i.m]
    $p = [math]::Max($p3 * $tobs / 3000, 0.003) * 2.5
    return (Get-CellR $c $pr) * $p
}

# Section 10.2 projection from logged study times only: elapsed = time of
# completed study cells plus time of failed (INTEGRITY) study attempts;
# external interruptions are not timed (section 9.3 excludes them).
function Get-Projection([string[]]$lines, [int]$pr) {
    $s = 0.0; $done = @{}
    foreach ($l in $lines) {
        if ($l -match 'CELL-COMPLETE c=(\d+) sec=([0-9.eE+-]+) rows=\d+ mode=study\b') { $s += [double]$matches[2]; $done[[int]$matches[1]] = 1 }
        elseif ($l -match '\bINTEGRITY c=\d+ mode=study sec=([0-9.eE+-]+)') { $s += [double]$matches[1] }
    }
    $predDone = 0.0; $predRest = 0.0
    foreach ($c in Get-AllCells) { if ($done.ContainsKey($c)) { $predDone += Get-Predicted $c $pr } else { $predRest += Get-Predicted $c $pr } }
    if ($predDone -le 0) { return @{ elapsed = $s; projected = $s + $predRest } }
    return @{ elapsed = $s; projected = $s + $predRest * ($s / $predDone) }
}

# Integrity failures (section 9.2) counted toward the two-failure stop:
# every runner INTEGRITY event and every G-DET FAIL.
function Get-IntegrityCount([string[]]$lines) {
    return @($lines | Where-Object { $_ -match '\bINTEGRITY c=\d+ ' -or $_ -match '^G-DET FAIL\b' }).Count
}

# -PowerR 500 is allowed only after the runner logged the section 9.3
# trigger (projection over the cap before cell 201). Returns "" if
# allowed, else the reason.
function Test-PowerRDrop([string[]]$lines) {
    if (@($lines | Where-Object { $_ -match 'STOP projection over the 6 h cap before cell 201' }).Count -eq 0) {
        return "no logged projection over the 6 h cap before cell 201 (section 9.3 allows the drop only then)"
    }
    return ""
}

# Last runner event for cell c in mode m: CELL-COMPLETE | INTEGRITY |
# INTEGRITY-RERUN | INTERRUPTION | "" (none), with the manifest head
# recorded on an INTEGRITY line, and diagnosed = a "<timestamp> DIAGNOSIS
# c=N <text>" line (the section 9.3 diagnosis note, review N3-1) follows
# that INTEGRITY line.
function Get-CellLastEvent([string[]]$lines, [int]$c, [string]$m) {
    $ev = ""; $head = ""; $diag = $false
    foreach ($l in $lines) {
        if ($l -match "\b(CELL-COMPLETE|INTEGRITY-RERUN|INTEGRITY|INTERRUPTION) c=$c\b.*\bmode=$m\b") {
            $ev = $matches[1]; $diag = $false
            if ($ev -eq "INTEGRITY" -and $l -match '\bmanifest=(\S+)') { $head = $matches[1] } elseif ($ev -ne "INTEGRITY") { $head = "" }
        } elseif ($ev -eq "INTEGRITY" -and $l -match "^\S+ DIAGNOSIS c=$c\b\s*\S") { $diag = $true }
    }
    return @{ event = $ev; manifest = $head; diagnosed = $diag }
}

# What to do with cell c at start (section 9.3):
#   "run"              nothing pending
#   "interruption"     a .tmp from an external interruption: move to aborted/
#   "integrity-rerun"  the last event was INTEGRITY and the pre-run manifest
#                      changed since (a fix with a new manifest), or the
#                      operator passed -AfterIntegrityFix with a reason and
#                      a DIAGNOSIS c=N line is logged after the failure
#   "refuse:<why>"     the last event was INTEGRITY and nothing changed
function Get-RestartAction([hashtable]$last, [bool]$tmpExists, [string]$manifestNow, [bool]$afterFix) {
    if ($last.event -eq "INTEGRITY") {
        if ($manifestNow -ne "" -and $manifestNow -ne $last.manifest) { return "integrity-rerun" }
        if ($afterFix) {
            if ($last.diagnosed) { return "integrity-rerun" }
            return "refuse:-AfterIntegrityFix needs the section 9.3 diagnosis note first: add a line '<timestamp> DIAGNOSIS c=<cell> <cause; no harness file changed>' to run_log.txt after the INTEGRITY line"
        }
        return "refuse:the last event of this cell is an INTEGRITY failure and the pre-run manifest is unchanged since (fix, write and commit a new manifest, or pass -AfterIntegrityFix -Reason)"
    }
    if ($tmpExists) { return "interruption" }
    return "run"
}

# After a study cell completes: the order of section 9.3 checks. The cap
# projection is acted on first, so it is also checked at the interim look
# (after cell 101), then the interim stop, then the 6 h pause.
#   "stop-r500" | "stop-revision" | "interim" | "pause" | "continue"
function Get-AfterCellAction([int]$c, [hashtable]$pj, [int]$pr, [bool]$continueAfterCap) {
    if ($c -lt 201 -and $pj.projected -gt $Dc2CapSeconds) {
        if ($pr -eq 1000) { return "stop-r500" }
        return "stop-revision"
    }
    if ($c -eq 101) { return "interim" }
    if ($pj.elapsed -gt $Dc2CapSeconds -and -not $continueAfterCap) { return "pause" }
    return "continue"
}

# -DeclareRemainderNotRun is allowed only after a logged 6 h PAUSE.
function Test-DeclareRemainder([string[]]$lines) {
    return (@($lines | Where-Object { $_ -match '\bPAUSE 6 h of cell time reached' }).Count -gt 0)
}

# G-DET state from the latest G-DET line (section 8.2): latest = "PASS" |
# "FAIL" | "" (none yet); failCells = the cells named in that FAIL line;
# rerunDone = an INTEGRITY-RERUN line for a G-DET cell follows it.
function Get-GdetState([string[]]$lines) {
    $latest = ""; $cells = @(); $idx = -1
    for ($i = 0; $i -lt $lines.Count; $i++) {
        $l = $lines[$i]
        if ($l -match '^G-DET PASS\b') { $latest = "PASS"; $cells = @(); $idx = $i }
        elseif ($l -match '^G-DET FAIL\b(.*)$') {
            $latest = "FAIL"; $idx = $i
            $cells = @([regex]::Matches($matches[1], '(?:^|;)\s*c=(\d+):') | ForEach-Object { [int]$_.Groups[1].Value })
        }
    }
    $rerun = $false
    if ($latest -eq "FAIL") {
        for ($i = $idx + 1; $i -lt $lines.Count; $i++) { if ($lines[$i] -match '^\S+ INTEGRITY-RERUN c=\d+ mode=study manifest=\S+ \(gdet-rerun') { $rerun = $true } }
    }
    return @{ latest = $latest; failCells = $cells; rerunDone = $rerun }
}

# The run is closed for good (review R2-1, R2-2) by STOPPED-REVISION, by
# the owner's "DECISION remaining cells never run", or by a latest G-DET
# line that is PASS. Returns "" while the run is open, else the reason;
# run_dc2.ps1 then refuses every study and det invocation (including
# -ContinueAfterCap), and dc2_analyze.py --mode final is allowed.
function Test-RunClosed([string[]]$lines) {
    if (@($lines | Where-Object { $_ -match '^\S+ STOPPED-REVISION\b' }).Count -gt 0) { return "the run is stopped for a protocol revision (STOPPED-REVISION)" }
    if (@($lines | Where-Object { $_ -match '^\S+ DECISION remaining cells never run\b' }).Count -gt 0) { return "the owner declared the remaining cells never run (DECISION remaining cells never run); that decision is terminal (section 9.3, no efficacy peeking)" }
    if ((Get-GdetState $lines).latest -eq "PASS") { return "G-DET passed; the run is complete" }
    return ""
}

# -RerunCells (section 8.2/9.3 G-DET rerun): allowed only after a G-DET
# FAIL that is the latest G-DET line, for exactly the cells it names, once.
# Returns "" if allowed, else the reason.
function Test-RerunCells([string[]]$lines, [int[]]$cells) {
    $g = Get-GdetState $lines
    if ($g.latest -ne "FAIL") { return "the latest G-DET line is not a FAIL (reruns are only for the cells whose determinism rows differ)" }
    if ($g.rerunDone) { return "the cells of this G-DET FAIL were already rerun; run -Mode det next" }
    $want = @($g.failCells | Sort-Object -Unique); $got = @($cells | Sort-Object -Unique)
    if ($got.Count -eq 0 -or (Compare-Object $want $got)) { return "-RerunCells must name exactly the cells of the last G-DET FAIL ($($want -join ','))" }
    return ""
}

# -Mode det while a G-DET FAIL is pending: allowed only after its cells were
# rerun (otherwise the check would just log a second FAIL). Returns "" or why.
function Test-DetStart([string[]]$lines) {
    $g = Get-GdetState $lines
    if ($g.latest -eq "FAIL" -and -not $g.rerunDone) { return "the last G-DET FAIL is pending: rerun its cells first with -Mode study -StudyRun -RerunCells $($g.failCells -join ',') -Reason ""<diagnosis>""" }
    return ""
}

# Start the G-DET rerun of the given cells (after Test-RerunCells passed):
# move out/cells/cNNN.csv and out/determinism/cNNN.csv (and any .tmp) to
# out/aborted/, and log one INTEGRITY-RERUN line per cell with the reason
# (the diagnosis note section 9.3 requires). The runner then runs those
# cells from r = 1 with the same seeds; -Mode det then reruns their
# determinism seeds. Returns the moved paths.
function Start-GdetRerun([string]$root, [int[]]$cells, [string]$manifestHead, [string]$reason) {
    $stamp = (Get-Date).ToString("yyyyMMddTHHmmss"); $all = @()
    foreach ($c in ($cells | Sort-Object -Unique)) {
        $name = "c$('{0:d3}' -f $c)"; $moved = @()
        foreach ($sd in @("cells", "determinism")) {
            foreach ($f in @((Join-Path $root "$sd\$name.csv"), (Join-Path $root "$sd\$name.csv.tmp"))) {
                if (Test-Path $f) {
                    $d = Join-Path $root ("aborted\$sd.$name.$stamp" + [IO.Path]::GetExtension($f))
                    Move-Item $f $d; $moved += $d
                }
            }
        }
        $ts = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ss")
        Add-Content -Path (Join-Path $root "run_log.txt") -Encoding ascii -Value "$ts INTEGRITY-RERUN c=$c mode=study manifest=$manifestHead (gdet-rerun after the last G-DET FAIL: $reason); moved $($moved -join ', '); cell rerun from r = 1 with the same seeds"
        $all += $moved
    }
    return $all
}

# G-COMPAT (section 8.2): no difference between the freeze commit and
# $commit outside dev/experiments/dc2_size_power_d4/. Pathspecs are from
# the repository top (":/", "top") so the result does not depend on the
# current directory (a cwd-relative "." from this directory compared this
# directory only, and the exclude matched nothing; found at the run start).
function Test-GCompat([string]$freeze, [string]$commit) {
    & git diff --quiet $freeze $commit -- ':/' ':(exclude,top)dev/experiments/dc2_size_power_d4/' 2>$null
    return ($LASTEXITCODE -eq 0)
}
