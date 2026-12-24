<#
run_a2.ps1 -- A2 covariance-study runner (protocol
dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md v2.3, sections 8.3, 10 and 11).
Modelled on dev/experiments/pr202_stability_d5/run_d5.ps1 (+ run_d5_resume.ps1).

One fresh tgauss process at a time. Main part: one job per (design k, block
of 50 replications) from a2_block.template.e; PB part: one job per (design
k, replication r) from a2_pb.template.e. Designs in the order given
(protocol order k = 1..10), blocks and replications ascending.

  -Mode   smoke | dev | conf | det | rev
          smoke = the harness-test block (97,000,000 / 97,500,000 + 10,000k + r,
          r <= 5; protocol 8.1/8.3), never scored. dev / conf / det / rev are
          the protocol's blocks and need -StudyRun plus the 10.1 conditions.
  -Part   main | pb
  -K      designs (default 1..10)
  -FirstBlock / -LastBlock   main: blocks b (r = 50(b-1)+1 .. min(50b, R_k))
  -R      pb: replications (default: the mode's PB subset of each design)
  -B      pb replicates (199; smoke may use fewer)

Frozen limits (10.2, v2.3): per fit 1800 s (each MVP fit with its
covariance, each WB fit, each PB replicate), enforced by a watchdog on the
job's START marks; per main block job 50 x 3600 s; per PB job 199 x 1800 s;
an isolated rerun 1800 s. Smoke only, for the harness tests:
-PerFitSeconds (shorter watchdog) and -Hook "r,phase,kind;..." (a2_block /
a2_pb template __HOOK__: kind 1 abort, 2 hang, 3 abort not passed on to the
isolated rerun).

In-fit aborts and timeouts (10.2): when a job dies or is killed, the fit at
which it stopped is located (a2_lib.py --stop-point: the main-fit record of
a replication is written before its WB fit starts) and rerun ALONE in a
fresh process with the per-fit limit (template __ISO__). If the abort or
timeout reproduces, it is recorded in out/<mode>/aborts.csv and the job is
continued from that replication (or PB replicate) with the fit forced to
status 91 ABORT / 92 TIMEOUT (ok = 0) -- the only mid-block continuation.
The segments are merged into the block file (a2_lib.py --merge-segments);
raw segments are kept in out/<mode>/segments/ and isolated runs in iso/.
An abort or timeout that does NOT reproduce is an integrity failure.

Resume: a complete unit file (last line DONE) is skipped. An incomplete one
with no open integrity entry (the runner itself was stopped) is moved to
out/<mode>/partial/ and the unit is rerun from its first replication (with
the recorded forced fits); every whole unit of the partial file must be
reproduced on the compared fields (a2_lib.py --compare-partial; wall times
and host/process/timestamp columns excluded by name), and the earlier copy
is kept (--merge-resume). A difference is an integrity failure.

Integrity accounting (10.2): failures go to out/<mode>/integrity.csv (open)
and the run STOPS. The operator fixes the cause (after confirmatory output:
new pre-run manifest version, independent diff check) and retires the
design: run_a2.ps1 -Mode <m> -Retire <k> -Reason "<text>" moves all its
outputs to out/<mode>/retired_<n>_k<k>/ (with REASON.txt); the design is
then rerun in full. With two integrity failures the runner refuses to start
(verdict STOPPED-INTEGRITY).

Budget (11.2): cumulative job wall time per mode in out/<mode>/budget.json.
conf/rev: after block 1 of k = 1 the runner stops until the interim look
(python -I a2_analyze.py --mode conf --interim --write-interim) has written
out/<mode>/interim.json; if it projects over 72 h the runner refuses to
continue (STOPPED-FEASIBILITY); otherwise the run continues to completion.

Pre-run conditions (10.1) for every mode except smoke: -StudyRun; no
A2_STANDIN marker in a2_interfaces.src; the A1 freeze manifest verifies;
the symmetry manifest verifies with the digest recorded in it; conf, det
and rev also need PRERUN_MANIFEST.json to verify (make_manifest.py).
Every invocation first runs a2_preflight.e (7.1, 7.2, 6.4).

Logs: out/<mode>/logs/; run log out/<mode>/runlog.csv
(part,k,unit,segment,kind,result,seconds).

  powershell -ExecutionPolicy Bypass -File run_a2.ps1 -Mode smoke -K 2 -FirstBlock 1 -LastBlock 1
#>
param(
    [Parameter(Mandatory = $true)][ValidateSet("smoke", "dev", "conf", "det", "rev", "detrev")][string]$Mode,
    [ValidateSet("main", "pb")][string]$Part = "main",
    [int[]]$K = @(1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
    [int]$FirstBlock = -1,
    [int]$LastBlock = -1,
    [int[]]$R = @(),
    [int]$B = 199,
    [int]$PerFitSeconds = 1800,
    [string]$Hook = "",
    [string]$Retire = "",
    [string]$Reason = "",
    [switch]$StudyRun,
    [switch]$SkipPreflight,
    [string]$OutRoot = "out"
)
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
$tgauss = "C:\gauss26\tgauss.exe"
$py = "python"
$a2lib = Join-Path $here "a2_lib.py"

# ------------------------------------------------------ frozen limits --
$PER_FIT = 1800
$BLOCK_LIMIT = 50 * 3600
$PB_LIMIT = 199 * 1800
if ($Mode -ne "smoke" -and ($PerFitSeconds -ne $PER_FIT -or $Hook -ne "" -or $SkipPreflight -or $OutRoot -ne "out")) {
    throw "A2 GUARD: -PerFitSeconds, -Hook, -SkipPreflight and -OutRoot are harness-test options (smoke only)."
}
if ($OutRoot -notmatch '^[A-Za-z0-9_]+$') { throw "-OutRoot must be a plain directory name under this directory" }
$perFit = $PerFitSeconds

# ---------------------------------------------------------------- rules --
# Mirror of a2_lib.src / a2_lib.py / a1_seeds.py (three layers, as D5).
function Get-RMax([string]$m, [int]$kk) {
    if ($m -eq "smoke") { return 5 }
    if ($m -eq "dev") { return 50 }
    if ($kk -eq 10) { return 500 }
    return 1000
}
function Test-PBAllowed([string]$m, [int]$kk, [int]$rr) {
    if ($rr -lt 1) { return $false }
    switch ($m) {
        { $_ -in "conf", "rev" } { return (($kk -eq 2 -and $rr -le 100) -or ($kk -eq 3 -and $rr -le 100) -or ($kk -eq 1 -and $rr -le 25)) }
        "dev" { return ($kk -eq 2 -and $rr -le 5) }
        "smoke" { return ($kk -eq 2 -and $rr -le 2) }
    }
    return $false
}
function Get-DetReps([int]$kk) { if ($kk -eq 1) { return @(1, 500, 1000) } return @(1) }
$isDet = $Mode -in "det", "detrev"
# I1 reruns belong to the run they check (10.2): integrity accounting and the
# runtime budget of det / detrev live in the conf / rev directory.
$acctMode = switch ($Mode) { "det" { "conf" } "detrev" { "rev" } default { $Mode } }

$outDir = Join-Path $here "$OutRoot\$Mode"
$logDir = Join-Path $outDir "logs"
$jobDir = Join-Path $here "jobs"
$partialDir = Join-Path $outDir "partial"
$segDir = Join-Path $outDir "segments"
$isoDir = Join-Path $outDir "iso"
$runlog = Join-Path $outDir "runlog.csv"
$acctDir = Join-Path $here "$OutRoot\$acctMode"
$integ = Join-Path $acctDir "integrity.csv"
$aborts = Join-Path $outDir "aborts.csv"

function Get-Integrity { if (Test-Path $integ) { return @(Import-Csv $integ) } return @() }

# ---------------------------------------------------------------- retire --
# -Retire "k[,k...]" (review P3 finding 4): the designs affected by the fix
# of ONE open integrity failure. Every open entry must be among them; all
# their outputs (main, PB, partial, segments, isolated runs, aborts) move to
# retired_<n>_k<k>/ with REASON.txt -- the superseded outputs are kept for
# publication -- and each listed design is then rerun in full (10.2: "a
# rerun of all replications of every affected design").
if ($Retire -ne "") {
    if ($Reason.Trim() -eq "") { throw "-Retire needs -Reason" }
    $ks = @($Retire.Split(",") | Where-Object { $_.Trim() -ne "" } | ForEach-Object { [int]$_ })
    foreach ($x in $ks) { if ($x -lt 1 -or $x -gt 10) { throw "-Retire: design $x is not in 1..10" } }
    $rows = Get-Integrity
    $open = @($rows | Where-Object { $_.state -eq "open" })
    if ($open.Count -eq 0) { throw "no open integrity entry in $acctMode" }
    $notListed = @($open | Where-Object { $ks -notcontains [int]$_.k })
    if ($notListed.Count -gt 0) { throw "open integrity entry $($notListed[0].n) (k $($notListed[0].k)) is not among the retired designs $($ks -join ',')" }
    $n0 = $open[0].n
    $ab = @(if (Test-Path $aborts) { Import-Csv $aborts })
    foreach ($kr in $ks) {
        $dest = Join-Path $outDir ("retired_{0}_k{1}" -f $n0, $kr)
        New-Item -ItemType Directory -Force $dest | Out-Null
        foreach ($d in @($outDir, (Join-Path $outDir "pb"), $partialDir, $segDir, $isoDir)) {
            if (Test-Path $d) { Get-ChildItem $d -File -Filter "k${kr}_*" | Move-Item -Destination $dest }
        }
        $ab | Where-Object { [int]$_.k -eq $kr } | Export-Csv (Join-Path $dest "aborts_retired.csv") -NoTypeInformation
        Set-Content (Join-Path $dest "REASON.txt") "integrity failure $n0 ($($open[0].reason)); designs retired together: $($ks -join ',')`r`nfix: $Reason"
    }
    Set-Content $aborts "part,k,r,unit,phase,code,detail"
    foreach ($a in @($ab | Where-Object { $ks -notcontains [int]$_.k })) { Add-Content $aborts "$($a.part),$($a.k),$($a.r),$($a.unit),$($a.phase),$($a.code),$($a.detail)" }
    foreach ($row in $rows) { if ($row.state -eq "open") { $row.state = "retired" } }
    $rows | Export-Csv $integ -NoTypeInformation
    Write-Host "A2 designs $($ks -join ',') retired (integrity failure $n0); rerun each in full."
    exit 0
}

# ------------------------------------------------------- pre-run gates --
# A manifest mismatch once the study run has output is an integrity failure
# (10.2, review P3 finding 5): recorded, and counted, before the stop.
function Stop-Manifest([string]$why) {
    $rl = Join-Path $acctDir "runlog.csv"
    if ($acctMode -in "conf", "rev" -and (Test-Path $rl) -and @(Get-Content $rl).Count -gt 1) {
        $o = & $py -I $a2lib --record-integrity (Join-Path $here $OutRoot) $Mode "manifest" 0 "-" $why
        Write-Host "A2 INTEGRITY FAILURE ($o): $why -- STOP."
        exit 3
    }
    throw "A2 GUARD: $why -- STOP."
}
$nFail = @(Get-Integrity).Count
if ($nFail -ge 2) { throw "A2 STOP: $nFail integrity failures recorded in $Mode -- verdict STOPPED-INTEGRITY; the protocol needs a revision (10.2)." }
$openRows = @(Get-Integrity | Where-Object { $_.state -eq "open" })
if ($openRows.Count -gt 0) { throw "A2 STOP: open integrity failure $($openRows[0].n) (k $($openRows[0].k)); fix it and -Retire the design first." }
if ($Mode -ne "smoke") {
    if (-not $StudyRun) { throw "A2 GUARD: mode $Mode is a protocol block; pass -StudyRun (and meet 10.1) to run it." }
    if (Select-String -Path (Join-Path $here "a2_interfaces.src") -Pattern "A2_STANDIN" -Quiet) {
        throw "A2 GUARD: a2_interfaces.src still has A2_STANDIN markers (SWAP_IN.md) -- STOP."
    }
    $ci = & $py -I $a2lib --cov-impl-check (Join-Path $here "a2_interfaces.src")
    if ($LASTEXITCODE -ne 0) { throw "A2 GUARD: $ci (SWAP_IN.md) -- STOP." }
    $fm = Join-Path $here "..\a1_covariance\make_freeze_manifest.py"
    $v = & $py -I $fm --verify
    if ($LASTEXITCODE -ne 0 -or -not ("$v" -match "MANIFEST OK")) { Stop-Manifest "A1 freeze manifest does not verify" }
    $frozenSym = (Get-Content -Raw (Join-Path $here "..\a1_covariance\FREEZE_MANIFEST.json") | ConvertFrom-Json).sym_freeze_manifest_digest
    $v = & $py -I (Join-Path $here "..\..\prototypes\aids_direct_lm\sym_reissue_manifest.py") verify
    if ($LASTEXITCODE -ne 0 -or -not ("$v" -match "manifest OK") -or -not ("$v" -match [regex]::Escape("$frozenSym"))) {
        Stop-Manifest "symmetry manifest does not verify against the digest in the A1 freeze manifest"
    }
    if ($Mode -ne "dev") {
        $v = & $py -I (Join-Path $here "make_manifest.py") --verify-prerun
        if ($LASTEXITCODE -ne 0 -or -not ("$v" -match "PRERUN OK")) { Stop-Manifest "pre-run manifest does not verify ($v)" }
    }
}
if ($Mode -in "conf", "rev") {
    $im = Join-Path $outDir "interim.json"
    if (Test-Path $im) {
        $ij = Get-Content -Raw $im | ConvertFrom-Json
        if (-not $ij.feasible) { throw "A2 STOP: the interim projection exceeds the 72 h cap -- verdict STOPPED-FEASIBILITY (11.2)." }
    }
}

New-Item -ItemType Directory -Force $outDir, $acctDir, $logDir, $jobDir, $partialDir, $segDir, $isoDir | Out-Null
if (-not (Test-Path $runlog)) { Set-Content $runlog "part,k,unit,segment,kind,result,seconds" }
if (-not (Test-Path $integ)) { Set-Content $integ "n,state,part,k,unit,reason" }
if (-not (Test-Path $aborts)) { Set-Content $aborts "part,k,r,unit,phase,code,detail" }

# ------------------------------------------------------------ preflight --
if (-not $SkipPreflight) {
    $pf = Join-Path $logDir "preflight.log"
    $pp = Start-Process -FilePath $tgauss -ArgumentList @("-b", "-x", "a2_preflight.e") -WorkingDirectory $here `
        -RedirectStandardOutput $pf -RedirectStandardError "$pf.err" -NoNewWindow -PassThru
    $null = $pp.Handle
    if (-not $pp.WaitForExit(600000)) { & taskkill /T /F /PID $pp.Id | Out-Null; throw "A2 GUARD: a2_preflight.e timed out -- STOP." }
    if (-not (Select-String -Path $pf -Pattern "^ALL \d+ CHECKS PASSED" -Quiet)) { throw "A2 GUARD: a2_preflight.e did not pass (log $pf) -- STOP." }
}

# --------------------------------------------------------------- budget --
# 11.2: firstJob = start of the first job of the run; lastJobEnd = end of
# the latest job; the cap is measured as lastJobEnd - firstJob (idle time,
# preflight, Python steps, resumes and det reruns included); the summed job
# seconds are kept next to it. det / detrev write the run's budget.json.
$budgetFile = Join-Path $acctDir "budget.json"
function Add-Budget([double]$secs, [datetime]$started) {
    $bud = [ordered]@{ cumulativeSeconds = 0.0; firstJob = $started.ToString("o"); lastJobEnd = "" }
    if (Test-Path $budgetFile) { $j = Get-Content -Raw $budgetFile | ConvertFrom-Json; $bud.cumulativeSeconds = [double]$j.cumulativeSeconds; $bud.firstJob = $j.firstJob }
    $bud.cumulativeSeconds += $secs
    $bud.lastJobEnd = (Get-Date).ToString("o")
    $bud | ConvertTo-Json | Set-Content $budgetFile
}

# ----------------------------------------------------------- job list --
$units = @()
foreach ($kk in $K) {
    if ($kk -lt 1 -or $kk -gt 10) { throw "A2 SEED GUARD: design $kk is not in 1..10 -- STOP." }
    $rmax = Get-RMax $Mode $kk
    if ($Part -eq "main") {
        if ($isDet) { foreach ($rr in (Get-DetReps $kk)) { $units += , @($kk, $rr, $rr, "r$rr") }; continue }
        $nb = [math]::Ceiling($rmax / 50)
        $b0 = if ($FirstBlock -ge 0) { $FirstBlock } else { 1 }
        $b1 = if ($LastBlock -ge 0) { $LastBlock } else { $nb }
        if ($b0 -lt 1 -or $b1 -gt $nb -or $b1 -lt $b0) { throw "A2 SEED GUARD: blocks $b0..$b1 of design $kk are not in 1..$nb for $Mode -- STOP." }
        foreach ($bb in $b0..$b1) { $units += , @($kk, (50 * ($bb - 1) + 1), [math]::Min(50 * $bb, $rmax), "b$bb") }
    }
    else {
        if ($isDet) { throw "$Mode has no pb part" }
        if ($Mode -ne "smoke" -and $B -ne 199) { throw "A2 SEED GUARD: PB B must be 199 outside smoke -- STOP." }
        if ($B -lt 1 -or $B -gt 199) { throw "A2 SEED GUARD: B $B -- STOP." }
        $rs = $R
        if ($rs.Count -eq 0) { $rs = @(1..$rmax | Where-Object { Test-PBAllowed $Mode $kk $_ }) }
        foreach ($rr in $rs) {
            if (-not (Test-PBAllowed $Mode $kk $rr)) { throw "A2 SEED GUARD: PB $Mode k $kk r $rr is not allowed -- STOP." }
            $units += , @($kk, $rr, $rr, "r$rr")
        }
    }
}
if ($units.Count -eq 0) { throw "nothing selected" }

function Add-Integrity([int]$kk, [string]$unit, [string]$why) {
    $n = @(Get-Integrity).Count + 1
    Add-Content $integ ('{0},open,{1},{2},{3},"[{4}] {5}"' -f $n, $Part, $kk, $unit, $Mode, ($why -replace '"', "'"))
    Write-Host "A2 INTEGRITY FAILURE $n ($Mode $Part k $kk $unit): $why -- STOP."
    exit 3
}

function Format-Matrix($rows) {
    # GAUSS literal: commas separate rows ({0 0 0} = none)
    if (@($rows).Count -eq 0) { return "{0 0 0}" }
    return "{" + ((@($rows) | ForEach-Object { "$($_[0]) $($_[1]) $($_[2])" }) -join ", ") + "}"
}
$hookRows = @()
if ($Hook -ne "") { foreach ($h in $Hook.Split(";")) { $p = $h.Split(","); $hookRows += , @([int]$p[0], [int]$p[1], [int]$p[2]) } }

# Run one job with the watchdog. Returns "DONE", "DIED" or "TIMEOUT".
function Invoke-Job([string]$text, [string]$outPath, [string]$tag, [int]$limit, [string]$kind, [int]$kk, [string]$unit, [int]$segNo) {
    $job = Join-Path $jobDir ("{0}_{1}_{2}.e" -f $Mode, $Part, $tag)
    [System.IO.File]::WriteAllText($job, $text)
    $started = Get-Date
    $log = Join-Path $logDir ("{0}_{1}.log" -f $Part, $tag)
    $sw = [System.Diagnostics.Stopwatch]::StartNew()
    $p = Start-Process -FilePath $tgauss -ArgumentList @("-b", "-x", "`"$job`"") -WorkingDirectory $here `
        -RedirectStandardOutput $log -RedirectStandardError "$log.err" -NoNewWindow -PassThru
    $null = $p.Handle
    $lastLen = -1; $nStart = 0; $lastStart = $sw.Elapsed.TotalSeconds; $result = $null
    while (-not $p.WaitForExit(2000)) {
        $now = $sw.Elapsed.TotalSeconds
        if (Test-Path $outPath) {
            $len = (Get-Item $outPath).Length
            if ($len -ne $lastLen) {
                $lastLen = $len
                $fs = [System.IO.File]::Open($outPath, "Open", "Read", "ReadWrite")
                $txt = (New-Object System.IO.StreamReader($fs)).ReadToEnd(); $fs.Close()
                $c = ([regex]::Matches($txt, "(?m)^START,")).Count
                if ($c -ne $nStart) { $nStart = $c; $lastStart = $now }
            }
        }
        if ($now -gt $limit -or ($now - $lastStart) -gt $perFit) {
            & taskkill /T /F /PID $p.Id | Out-Null
            $p.WaitForExit()
            $result = "TIMEOUT"
            break
        }
    }
    if (-not $result) {
        $p.WaitForExit()
        $last = if (Test-Path $outPath) { Get-Content $outPath | Select-Object -Last 1 } else { "" }
        $result = if ($last -eq "DONE" -or $last -eq "ISODONE") { "DONE" } else { "DIED" }
    }
    $secs = [math]::Round($sw.Elapsed.TotalSeconds, 2)
    Add-Content $runlog "$Part,$kk,$unit,$segNo,$kind,$result,$secs"
    Add-Budget $secs $started
    if ($result -eq "DONE") { Remove-Item $job }
    if (Select-String -Path $log -Pattern "SEED GUARD" -Quiet) { Add-Integrity $kk $unit "seed guard tripped in job $tag (log $log)" }
    # a job that refused to start (existing output file, I/O error) or found a
    # harness inconsistency is a harness error, never an in-fit abort
    # (review P3 finding 2)
    if (Select-String -Path $log -Pattern "refusing to overwrite|A2 I/O ERROR|A2 HARNESS ERROR" -Quiet) {
        Add-Integrity $kk $unit "harness error in job $tag (log $log): $((Select-String -Path $log -Pattern 'refusing to overwrite|A2 I/O ERROR|A2 HARNESS ERROR' | Select-Object -First 1).Line)"
    }
    return $result
}

function Get-Text([int]$kk, [int]$a, [int]$z, [string]$outRel, [int]$cont, [int]$iso, $force, $hook) {
    if ($Part -eq "main") {
        $t = Get-Content -Raw (Join-Path $here "a2_block.template.e")
        return $t.Replace("__MODE__", $Mode).Replace("__K__", "$kk").Replace("__RFIRST__", "$a").Replace("__RLAST__", "$z").Replace("__OUTFILE__", $outRel).Replace("__CONT__", "$cont").Replace("__ISO__", "$iso").Replace("__FORCE__", (Format-Matrix $force)).Replace("__HOOK__", (Format-Matrix $hook))
    }
    $t = Get-Content -Raw (Join-Path $here "a2_pb.template.e")
    return $t.Replace("__MODE__", $Mode).Replace("__K__", "$kk").Replace("__R__", "$a").Replace("__B__", "$B").Replace("__BFIRST__", "$z").Replace("__OUTFILE__", $outRel).Replace("__ISO__", "$iso").Replace("__FORCE__", (Format-Matrix $force)).Replace("__HOOK__", (Format-Matrix $hook))
}

# ------------------------------------------------------------ run loop --
New-Item -ItemType Directory -Force (Join-Path $outDir "pb") | Out-Null
foreach ($u in $units) {
    $kk = $u[0]; $r0 = $u[1]; $r1 = $u[2]; $tag = $u[3]
    if ($Mode -in "conf", "rev" -and -not ($Part -eq "main" -and $kk -eq 1 -and $tag -eq "b1") -and -not (Test-Path (Join-Path $outDir "interim.json"))) {
        throw "A2 STOP: the interim look (a2_analyze.py --mode $Mode --interim --write-interim) must follow block 1 of k = 1 before anything else runs, PB included (10.2)."
    }
    # 10.2 run order (review P3 finding 7): designs in order, blocks and PB
    # replications ascending, PB after the design's main loop, I1 after the run
    if ($Mode -in "conf", "rev", "det", "detrev") {
        $oc = & $py -I $a2lib --order-check $Mode (Join-Path $here $OutRoot) $Part $kk $tag
        if ($LASTEXITCODE -ne 0) { throw "$oc" }
    }
    if ($Part -eq "main") { $finalRel = "$OutRoot/$Mode/k${kk}_$tag.txt" } else { $finalRel = "$OutRoot/$Mode/pb/k${kk}_$tag.txt" }
    $final = Join-Path $here $finalRel
    $partial = $null
    if (Test-Path $final) {
        if ((Get-Content $final | Select-Object -Last 1) -eq "DONE") { Write-Host "A2 $Mode $Part k $kk $tag complete -- skipped (resume)"; continue }
        $n = @(Get-ChildItem $partialDir -File -Filter "k${kk}_${Part}_${tag}.*").Count + 1
        $partial = Join-Path $partialDir "k${kk}_${Part}_${tag}.$n.txt"
        Move-Item $final $partial
        Write-Host "A2 RESUME: incomplete $finalRel moved to $partial; rerunning the unit from its start"
    }
    $oldSegs = @(Get-ChildItem $segDir -File -Filter "k${kk}_${Part}_${tag}.s*.txt" -ErrorAction SilentlyContinue | Sort-Object { [int]($_.Name -replace '.*\.s(\d+)\.txt$', '$1') })
    if ($oldSegs.Count -gt 0 -and -not $partial) {
        # the runner itself was stopped mid-unit: collect its whole units as the partial file
        $n = @(Get-ChildItem $partialDir -File -Filter "k${kk}_${Part}_${tag}.*").Count + 1
        $partial = Join-Path $partialDir "k${kk}_${Part}_${tag}.$n.txt"
        $col = & $py -I $a2lib --collect-partial $partial @($oldSegs | ForEach-Object { $_.FullName })
        if ($LASTEXITCODE -ne 0) { Add-Integrity $kk $tag "cannot collect the stopped unit's segments: $col" }
        Write-Host "A2 RESUME: stopped unit $tag collected from $($oldSegs.Count) segment(s) into $partial; rerunning the unit from its start"
    }
    foreach ($sg in $oldSegs) { Move-Item $sg.FullName (Join-Path $partialDir ($sg.Name + ".stopped")) -Force }
    if ($Part -eq "pb") {
        $okMain = & $py -I $a2lib --main-ok $Mode (Join-Path $here $OutRoot) $kk $r0
        if ($LASTEXITCODE -ne 0) { Add-Integrity $kk $tag "PB before its main replication is complete: $okMain" }
        if ("$okMain".Trim() -ne "1") {
            & $py -I $a2lib --pb-skip $final $Mode $kk $r0 $B | Out-Null
            Add-Content $runlog "$Part,$kk,$tag,0,skip,SKIP-OK0,0"
            Write-Host "A2 PB k $kk r ${r0}: original fit ok = 0 -- PB miss recorded, no job"
            continue
        }
    }
    $limit = if ($Part -eq "main") { $BLOCK_LIMIT } else { $PB_LIMIT }
    $start = if ($Part -eq "main") { $r0 } else { 1 }
    $endU = if ($Part -eq "main") { $r1 } else { $B }
    $segs = @(); $segNo = 0; $cont = 0
    while ($true) {
        $force = @(Import-Csv $aborts | Where-Object { $_.part -eq $Part -and [int]$_.k -eq $kk -and $_.unit -eq $tag -and [int]$_.r -ge $start -and [int]$_.r -le $endU } | ForEach-Object { , @([int]$_.r, [int]$_.phase, [int]$_.code) })
        $segRel = "$OutRoot/$Mode/segments/k${kk}_${Part}_${tag}.s$segNo.txt"
        if ($Part -eq "main") { $text = Get-Text $kk $start $endU $segRel $cont 0 $force $hookRows }
        else { $text = Get-Text $kk $r0 $start $segRel 0 0 $force $hookRows }
        $res = Invoke-Job $text (Join-Path $here $segRel) "k${kk}_${tag}_s$segNo" $limit "job" $kk $tag $segNo
        $segs += (Join-Path $here $segRel)
        if ($res -eq "DONE") { break }
        # locate the fit at which the job stopped, rerun it alone (10.2)
        if (-not (Test-Path (Join-Path $here $segRel))) { Add-Integrity $kk $tag "job $res without writing any output (log $logDir)" }
        $sp = (& $py -I $a2lib --stop-point (Join-Path $here $segRel)).Trim().Split(" ")
        $us = [int]$sp[0]; $ph = [int]$sp[1]; $inside = [int]$sp[2]; $detail = $sp[3]
        if ($us -gt $endU) { Add-Integrity $kk $tag "job stopped after its last unit without DONE (segment $segRel)" }
        if ($inside -ne 1) { Add-Integrity $kk $tag "job $res outside any fit at unit $us (harness error, not an in-fit abort; segment $segRel)" }
        $isoHook = @($hookRows | Where-Object { $_[2] -ne 3 })
        # a fresh file name for every attempt, also across runner invocations
        # (segNo restarts at 0 on resume): an isolated rerun never meets the
        # output of an earlier, interrupted attempt (review P3 finding 2)
        $att = @(Get-ChildItem $isoDir -File -Filter "k${kk}_${Part}_${tag}_u${us}_p$ph.a*.txt" -ErrorAction SilentlyContinue).Count + 1
        $isoRel = "$OutRoot/$Mode/iso/k${kk}_${Part}_${tag}_u${us}_p$ph.a$att.txt"
        if ($Part -eq "main") { $itext = Get-Text $kk $us $us $isoRel 0 $ph @() $isoHook }
        else { $itext = Get-Text $kk $r0 1 $isoRel 0 $us @() $isoHook }
        $ires = Invoke-Job $itext (Join-Path $here $isoRel) "k${kk}_${tag}_iso_u${us}_p${ph}_a$att" $perFit "iso" $kk $tag $segNo
        if ($ires -eq "DONE") {
            Add-Integrity $kk $tag "job $res at unit $us phase $ph did not reproduce in an isolated rerun ($isoRel) -- non-reproducing $res"
        }
        # Reproduction means the same outcome (review P3 finding 12, decided
        # conservatively): an abort must abort again and a timeout must time
        # out again, in the same fit (MVP / covariance / WB / PB replicate).
        # A different kind or fit is non-reproducing: an integrity failure.
        if ($ires -ne $res) {
            Add-Integrity $kk $tag "job $res at unit $us phase $ph, but the isolated rerun ended $ires ($isoRel) -- a different outcome is non-reproducing"
        }
        if ((Test-Path (Join-Path $here $isoRel)) -and $Part -eq "main" -and $ph -eq 1) {
            $idet = ((& $py -I $a2lib --stop-point (Join-Path $here $isoRel)).Trim().Split(" "))[3]
            if ($idet -ne $detail) { Add-Integrity $kk $tag "job $res in the $detail of unit $us, the isolated rerun in the $idet -- non-reproducing" }
        }
        $code = if ($ires -eq "TIMEOUT") { 92 } else { 91 }
        Add-Content $aborts "$Part,$kk,$us,$tag,$ph,$code,$detail"
        Write-Host "A2 $Mode $Part k $kk ${tag}: $res at unit $us phase $ph ($detail) reproduced in isolation ($ires) -- recorded as status $code; continuing from unit $us"
        $segNo += 1; $start = $us; $cont = 1
    }
    $mergeOut = & $py -I $a2lib --merge-segments $final @segs
    if ($LASTEXITCODE -ne 0) { Add-Integrity $kk $tag "segments do not merge: $mergeOut" }
    if ($partial) {
        $cmp = & $py -I $a2lib --compare-partial $partial $final
        if ($LASTEXITCODE -ne 0) { Add-Integrity $kk $tag "resumed unit does not reproduce the partial file: $cmp" }
        & $py -I $a2lib --merge-resume $partial $final | Out-Null
        Write-Host "A2 RESUME CHECK: $cmp"
    }
    Write-Host "A2 $Mode $Part k $kk $tag done ($($segs.Count) segment(s))"
}
Write-Host "A2 RUN COMPLETE: $Mode $Part designs $($K -join ' ')"
