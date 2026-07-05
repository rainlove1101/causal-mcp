param(
    [ValidateSet("smoke", "offline", "quality", "real", "all")]
    [string]$Profile = "smoke"
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
Set-Location $Root
python reproducibility/run_paper_experiments.py --profile $Profile

