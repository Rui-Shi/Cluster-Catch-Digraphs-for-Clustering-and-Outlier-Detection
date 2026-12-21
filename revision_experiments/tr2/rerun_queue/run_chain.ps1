# run_chain.ps1 -- the rerun queue in two phases (2026-12-19).
#
#   Phase 1  two lanes of run_queue.ps1 side by side:
#              sim     every simulation job and the WP3 synthetic study, -Workers R workers (default 24 = all cores);
#              serial  the single-threaded, untimed scripts (20_wp_collinearity.R ignores its cores argument).
#   Phase 2  the timing lane, alone: WP4 (runtime tables), 06 and 07b (they record wall_seconds; the Supplement
#            prints the Musk and Speech search times), then the scripts that need their output (16, 19, 10).
#            It starts only after no R process has been seen for -QuietMinutes minutes, and a sampler writes the
#            machine load to run_chain_load.csv every minute, so "timed on a quiet machine" can be checked afterwards.
#
#   pwsh -File run_chain.ps1            # run both phases
#   pwsh -File run_chain.ps1 -Check     # only check that the three patterns split the job list, then stop
#
# Batch size: the runner hands the workers -ChunkFactor x Workers replicates at a time and waits for all of them.
# With 2 x Workers the random-cluster jobs sat at about 25% CPU (replicate lengths vary, each batch waits on its
# slowest replicate; measured 2026-12-19 on RK-Matern-d5), hence 10.
# Results do not depend on the worker count: G-d10-n50 rerun with 24 workers equals the 22-worker CSV row for row
# (invariance_test.ps1, invariance_compare.py). The chain is restartable: complete jobs are skipped.
param(
  [int]$Workers = 24,
  [int]$QuietMinutes = 5,
  [int]$ChunkFactor = 10,
  [switch]$Check
)
$ErrorActionPreference = 'Stop'
$P = $PSScriptRoot
$Q = Join-Path $P 'run_queue.ps1'
$SIM    = '^(GATE|RC-|RK-|G-|U-|M-|WP3-09|WP3-11b)'
$SERIAL = '^(WP-20)'
$TIMING = '^(WP4-|WP5-|WP3-10)'
$CHAINLOG = Join-Path $P 'run_chain.log'
function Say([string]$m) { $l = "{0} {1}" -f (Get-Date).ToString('s'), $m; Write-Host $l; Add-Content -LiteralPath $CHAINLOG -Value $l }

# every job must belong to exactly one lane
$jobs = @(Import-Csv -LiteralPath (Join-Path $P 'run_queue_jobs.csv'))
$count = @{ sim = 0; serial = 0; timing = 0 }
foreach ($j in $jobs) {
  $hit = @()
  if ($j.job_id -match $SIM)    { $hit += 'sim' }
  if ($j.job_id -match $SERIAL) { $hit += 'serial' }
  if ($j.job_id -match $TIMING) { $hit += 'timing' }
  if ($hit.Count -ne 1) { throw "job $($j.job_id) is in $($hit.Count) lanes ($($hit -join ','))" }
  $count[$hit[0]]++
}
Say ("lanes: sim {0} jobs, serial {1}, timing {2}; total {3}" -f $count.sim, $count.serial, $count.timing, $jobs.Count)
if ($Check) { return }

function Get-RCount { @(Get-Process Rscript, R, Rterm -ErrorAction SilentlyContinue).Count }

# ---- phase 1 ----
Say "phase 1 start: sim lane with $Workers workers in batches of $($ChunkFactor * $Workers) replicates, serial lane"
$lane = {
  param($q, $name, $w, $only, $out, $cf)
  & pwsh -NoProfile -File $q -Lane $name -Workers $w -ChunkFactor $cf -Only $only *> $out
  $LASTEXITCODE
}
$j1 = Start-ThreadJob -ScriptBlock $lane -ArgumentList $Q, 'sim', $Workers, $SIM, (Join-Path $P 'run_queue_console.sim.txt'), $ChunkFactor
$j2 = Start-ThreadJob -ScriptBlock $lane -ArgumentList $Q, 'serial', 1, $SERIAL, (Join-Path $P 'run_queue_console.serial.txt'), 2
Wait-Job $j1, $j2 | Out-Null
Say ("phase 1 end: sim lane exit {0}, serial lane exit {1}" -f (Receive-Job $j1 | Select-Object -Last 1), (Receive-Job $j2 | Select-Object -Last 1))
Get-Content -LiteralPath (Join-Path $P 'run_queue_console.sim.txt') -Tail 1 | ForEach-Object { Say "sim lane: $_" }
Get-Content -LiteralPath (Join-Path $P 'run_queue_console.serial.txt') -Tail 1 | ForEach-Object { Say "serial lane: $_" }

# ---- phase 2 ----
$quiet = 0; $told = $false
while ($quiet -lt $QuietMinutes * 2) {
  $n = Get-RCount
  if ($n -eq 0) { $quiet++ }
  else {
    if ($quiet -gt 0 -or -not $told) { Say "waiting for a quiet machine: $n R processes running"; $told = $true }
    $quiet = 0
  }
  Start-Sleep -Seconds 30
}
Say "phase 2 start: timing lane, alone (no R process for $QuietMinutes min)"
$LOAD = Join-Path $P 'run_chain_load.csv'
if (-not (Test-Path $LOAD)) { Set-Content -LiteralPath $LOAD -Value 'time,r_processes,cpu_total_pct,current_job' }
$sampler = Start-ThreadJob -ScriptBlock {
  param($load, $cur)
  while ($true) {
    $cpu = [math]::Round((Get-Counter '\Processor(_Total)\% Processor Time' -SampleInterval 5 -MaxSamples 1).CounterSamples[0].CookedValue, 1)
    $n = @(Get-Process Rscript, R, Rterm -ErrorAction SilentlyContinue).Count
    $job = if (Test-Path $cur) { (Get-Content -LiteralPath $cur -ErrorAction SilentlyContinue | Select-Object -First 1) -replace ' .*$', '' } else { '' }
    Add-Content -LiteralPath $load -Value ("{0},{1},{2},{3}" -f (Get-Date).ToString('s'), $n, $cpu, $job)
    Start-Sleep -Seconds 55
  }
} -ArgumentList $LOAD, (Join-Path $P 'run_queue.timing.current')
try {
  & pwsh -NoProfile -File $Q -Lane timing -Workers 22 -Only $TIMING *> (Join-Path $P 'run_queue_console.timing.txt')
  Say "phase 2 end: timing lane exit $LASTEXITCODE"
  Get-Content -LiteralPath (Join-Path $P 'run_queue_console.timing.txt') -Tail 1 | ForEach-Object { Say "timing lane: $_" }
} finally {
  Stop-Job $sampler -ErrorAction SilentlyContinue; Remove-Job $sampler -Force -ErrorAction SilentlyContinue
}
Say 'chain finished'
