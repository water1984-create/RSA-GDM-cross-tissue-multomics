[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

function Get-Sha256 {
    param([Parameter(Mandatory = $true)][string]$Path)
    return (Get-FileHash -LiteralPath $Path -Algorithm SHA256).Hash.ToUpperInvariant()
}

$projectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$verifier = Join-Path $projectRoot "analysis\08_paper\94_verify_week28_manuscript.ps1"
$generatedPaths = @(
    "results/tables/week28_input_integrity.csv",
    "results/tables/week28_validation.csv",
    "results/tables/week28_run_manifest.csv",
    "results/logs/week28/week28_manuscript_settings.json"
)

$runHashes = @()
for ($run = 1; $run -le 2; $run++) {
    & powershell -NoProfile -ExecutionPolicy Bypass -File $verifier | Out-Null
    if ($LASTEXITCODE -ne 0) {
        throw "Week 28 verifier failed on run $run."
    }
    foreach ($relativePath in $generatedPaths) {
        $fullPath = Join-Path $projectRoot $relativePath
        $runHashes += [pscustomobject][ordered]@{
            run = $run
            path = $relativePath.Replace("\", "/")
            sha256 = Get-Sha256 $fullPath
        }
    }
}

$comparison = foreach ($relativePath in $generatedPaths) {
    $run1 = $runHashes | Where-Object { $_.run -eq 1 -and $_.path -eq $relativePath.Replace("\", "/") } | Select-Object -First 1
    $run2 = $runHashes | Where-Object { $_.run -eq 2 -and $_.path -eq $relativePath.Replace("\", "/") } | Select-Object -First 1
    [pscustomobject][ordered]@{
        path = $relativePath.Replace("\", "/")
        run1_sha256 = $run1.sha256
        run2_sha256 = $run2.sha256
        exact_match = if ($run1.sha256 -eq $run2.sha256) { "pass" } else { "fail" }
    }
}

$comparisonPath = Join-Path $projectRoot "results\tables\week28_reproducibility_check.csv"
$comparison | Export-Csv -LiteralPath $comparisonPath -NoTypeInformation -Encoding UTF8
$failures = @($comparison | Where-Object { $_.exact_match -ne "pass" })
if ($failures.Count -gt 0) {
    $failures | Format-Table -AutoSize | Out-String -Width 260 | Write-Output
    throw "Week 28 reproducibility check failed."
}

Write-Output "Week 28 reproducibility passed: $($comparison.Count)/$($comparison.Count) exact SHA256 matches"
Write-Output "Status: completed_pending_human_review"
Write-Output "Week 29 gate: hold_until_week28_human_confirmation"
