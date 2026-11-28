param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/07_genetics/70_week22_genetic_audit.R"
$checkPath = Join-Path $projectRoot "results\tables\week22_reproducibility_check.csv"

$artifacts = @(
    "analysis/07_genetics/70_week22_genetic_audit.R",
    "analysis/07_genetics/71_verify_week22_reproducibility.ps1",
    "docs/week22_analysis_plan.md",
    "docs/week22_gwas_mr_readiness_report.md",
    "docs/week22_human_review_checklist.md",
    "docs/week22_decision_record.md",
    "results/tables/week22_download_manifest.csv",
    "results/tables/week22_evidence_source_manifest.csv",
    "results/tables/week22_gwas_file_integrity.csv",
    "results/tables/week22_gwas_schema_audit.csv",
    "results/tables/week22_gwas_value_audit.csv",
    "results/tables/week22_rpl_remote_archive_inventory.csv",
    "results/tables/week22_trait_ancestry_overlap_audit.csv",
    "results/tables/week22_candidate_instruments_preclump.csv",
    "results/tables/week22_ld_reference_audit.csv",
    "results/tables/week22_ld_reference_files.csv",
    "results/tables/week22_ld_pairwise_audit.csv",
    "results/tables/week22_instruments_clumped.csv",
    "results/tables/week22_allele_harmonisation_audit.csv",
    "results/tables/week22_mr_results.csv",
    "results/tables/week22_mr_sensitivity.csv",
    "results/tables/week22_feasibility_decision.csv",
    "results/tables/week22_validation.csv",
    "results/tables/week22_run_manifest.csv",
    "results/logs/week22/week22_analysis_settings.json",
    "figures/week22_mr_data_audit.png"
)

Set-Location -LiteralPath $projectRoot

if ($RunFirst) {
    & $rscript $analysisScript
    if ($LASTEXITCODE -ne 0) {
        throw "The first Week 22 analysis run failed."
    }
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 22 reproducibility artifact is missing: $path"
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
    throw "The second Week 22 analysis run failed."
}

$validationPath = Join-Path $projectRoot "results/tables/week22_validation.csv"
$validation = @(Import-Csv -LiteralPath $validationPath)
$validationFailures = @($validation | Where-Object { $_.status -ne "pass" })
if ($validationFailures.Count -gt 0) {
    throw "Week 22 technical validation has $($validationFailures.Count) failed checks."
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
    throw "Week 22 reproducibility check failed for $($failures.Count) artifacts."
}

& $rscript "analysis/06_integration/74_verify_week21_signature.R"
if ($LASTEXITCODE -ne 0) {
    throw "Week 21 historical signature verification failed."
}

Write-Output "Week 22 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Technical validation: $($validation.Count) checks, 0 failures."
Write-Output "Feasibility: descriptive_only_insufficient_instruments."
Write-Output "Outcome integrity: blocked_data_integrity."
Write-Output "Primary IVW: not run."
