param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/06_integration/71_week21_program_permutation.R"
$checkPath = Join-Path $projectRoot "results\tables\week21_reproducibility_check.csv"

$artifacts = @(
    "analysis/06_integration/71_week21_program_permutation.R",
    "analysis/06_integration/72_verify_week21_reproducibility.ps1",
    "docs/week21_analysis_plan.md",
    "results/tables/week21_input_integrity_audit.csv",
    "results/tables/week21_frozen_program_gene_mapping.csv",
    "results/tables/week21_matching_background.csv",
    "results/tables/week21_program_permutation_results.csv",
    "results/tables/week21_null_coherence_summary.csv",
    "results/tables/week21_convergence_candidates.csv",
    "results/tables/week21_candidate_axis_evidence.csv",
    "results/tables/week21_m5_criterion_audit.csv",
    "results/tables/week21_validation.csv",
    "results/tables/week21_run_manifest.csv",
    "results/logs/week21/week21_analysis_settings.json",
    "figures/week21_permutation_and_m5_audit.png"
)

Set-Location -LiteralPath $projectRoot

if ($RunFirst) {
    & $rscript $analysisScript
    if ($LASTEXITCODE -ne 0) {
        throw "The first Week 21 analysis run failed."
    }
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 21 reproducibility artifact is missing: $path"
        }
        $path
    }
)

$firstHashes = @{}
foreach ($path in $absoluteArtifacts) {
    $firstHashes[$path] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
}

& $rscript $analysisScript
if ($LASTEXITCODE -ne 0) {
    throw "The second Week 21 analysis run failed."
}

$validationPath = Join-Path $projectRoot "results\tables\week21_validation.csv"
$validationFailures = @(
    Import-Csv -LiteralPath $validationPath |
        Where-Object { $_.status -ne "pass" }
)
if ($validationFailures.Count -gt 0) {
    throw "Week 21 technical validation has $($validationFailures.Count) failed checks."
}

$rows = foreach ($path in $absoluteArtifacts) {
    $secondHash = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
    $relativePath = $path.Substring($projectRoot.Length).TrimStart("\", "/") -replace "\\", "/"
    [pscustomobject]@{
        artifact = $relativePath
        bytes = (Get-Item -LiteralPath $path).Length
        sha256_run1 = $firstHashes[$path]
        sha256_run2 = $secondHash
        exact_match = if ($firstHashes[$path] -eq $secondHash) { "pass" } else { "fail" }
        first_run_source = if ($RunFirst) { "clean_script_invocation" } else { "existing_completed_output" }
    }
}

$rows | Export-Csv -LiteralPath $checkPath -NoTypeInformation -Encoding utf8
$failures = @($rows | Where-Object { $_.exact_match -ne "pass" })
if ($failures.Count -gt 0) {
    throw "Week 21 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 21 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Validation: 0 failures."
Write-Output "M5: not_met_no_program_passed_permutation_and_FDR."
Write-Output "Shared axis: not_established."
