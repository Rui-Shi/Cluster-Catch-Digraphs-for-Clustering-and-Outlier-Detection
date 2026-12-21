# Rerun one finished cell with 24 workers into a scratch folder; compare with the queue's CSV (invariance_compare.py).
param([string]$Driver = 'simulations/outlyingness_scores/UNCCD_OOS_IOS/Simulation/Gaussian/10d/10d_2cls_n50_cont5%.R', [int]$Cores = 24)
$ROOT = 'G:\Submissions\TR2\Pattern Recognition (Elsevier) - Resubmit'
$WORK = Join-Path $ROOT 'rerun_plan\wt_rerun'
$OUT  = Join-Path $ROOT 'rerun_plan\work\invariance_w24'
$env:CCD_QUANTILE_GENERATE = 'FALSE'
Set-Location $WORK
$t0 = Get-Date
& 'C:\Program Files\R\R-4.6.1\bin\Rscript.exe' 'revision_experiments/tr2/30_rerun_driver.R' "--driver=$Driver" "--cores=$Cores" "--chunk=$(2 * $Cores)" "--outdir=$OUT" *> (Join-Path $ROOT 'rerun_plan\work\invariance_w24.log')
"exit $LASTEXITCODE in $([int]((Get-Date) - $t0).TotalSeconds) s"
