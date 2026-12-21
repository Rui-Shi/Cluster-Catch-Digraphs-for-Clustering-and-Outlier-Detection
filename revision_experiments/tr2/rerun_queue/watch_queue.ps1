# watch_queue.ps1 -- wait until something in the rerun chain needs attention, then print one line and exit.
#   -Until phase1 : exit when phase 1 has ended (simulation results complete) or the chain finished
#   -Until done   : exit when the chain finished
# Always exits early on a new FAILED/EXCEPTION/NO_DONE_MARKER line in run_queue.log, or when no run_chain.ps1 process
# is alive although the chain has not finished. Polls every 2 minutes.
param([ValidateSet('phase1', 'done')][string]$Until = 'phase1')
$P = $PSScriptRoot
$log = Join-Path $P 'run_queue.log'; $chain = Join-Path $P 'run_chain.log'
$bad0 = @(Select-String -LiteralPath $log -Pattern ',(FAILED|EXCEPTION|NO_DONE_MARKER),' -ErrorAction SilentlyContinue).Count
while ($true) {
  $c = Get-Content -LiteralPath $chain -ErrorAction SilentlyContinue
  $last = $c | Select-Object -Last 1
  if ($c -match 'chain finished') { "DONE: chain finished. $last"; exit 0 }
  if ($Until -eq 'phase1' -and ($c | Select-Object -Last 6) -match 'phase 1 end|phase 2 start|waiting for a quiet machine') { "PHASE1: $last"; exit 0 }
  $bad = @(Select-String -LiteralPath $log -Pattern ',(FAILED|EXCEPTION|NO_DONE_MARKER),' -ErrorAction SilentlyContinue)
  if ($bad.Count -gt $bad0) { "FAILURE: $($bad[-1].Line)"; exit 0 }
  $alive = @(Get-CimInstance Win32_Process -Filter "Name='pwsh.exe'" | Where-Object { $_.CommandLine -like '*run_chain.ps1*' }).Count
  if ($alive -eq 0) { "STOPPED: no run_chain.ps1 process; last chain line: $last"; exit 0 }
  Start-Sleep -Seconds 120
}
