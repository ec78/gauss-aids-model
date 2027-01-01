<#
run_study.ps1 -- the A3 study run (README section 7), in one detached
process: the N = 5 cells at R = 100, then D04 (cell 6) at R = 50. Calls
run_a3.ps1 in-process so that -Cells is passed as an array (powershell
-File does not parse "1,2,3" into one).
  Start-Process powershell -ArgumentList '-ExecutionPolicy','Bypass','-File','run_study.ps1' -WindowStyle Hidden
#>
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $here
& (Join-Path $here "run_a3.ps1") -Cells @(1,2,3,4,5,7,8,9,10,11,12,13,14,15,16,17,18,19,20) -R 100 *> (Join-Path $here "logs\study_console_n5.txt")
& (Join-Path $here "run_a3.ps1") -Cells @(6) -R 50 *> (Join-Path $here "logs\study_console_d04.txt")
"STUDY FINISHED $(Get-Date -Format s)" | Set-Content -Encoding ascii (Join-Path $here "logs\study_finished.txt")
