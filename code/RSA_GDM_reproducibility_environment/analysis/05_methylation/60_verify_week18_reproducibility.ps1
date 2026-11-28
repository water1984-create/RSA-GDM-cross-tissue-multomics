param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = (Get-Command Rscript).Source
$analysisScript = "analysis/05_methylation/59_week18_rpl_methylation_analysis.R"
$checkPath = Join-Path $projectRoot "results\tables\week18_rpl_methylation_reproducibility_check.csv"

$artifacts = @(
    "analysis/05_methylation/57_download_week18_data.ps1",
    "analysis/05_methylation/58_build_week18_sample_maps.py",
    "analysis/05_methylation/59_week18_rpl_methylation_analysis.R",
    "analysis/05_methylation/60_verify_week18_reproducibility.ps1",
    "data/metadata/gse198700_sample_map.csv",
    "data/metadata/gse43256_sample_map.csv",
    "data/metadata/gse113600_sample_map.csv",
    "data/processed/week18/annotation/gpl13534_annotation.tsv.gz",
    "data/processed/week18/annotation/gpl8490_annotation.tsv.gz",
    "data/processed/week18/dmp/week18_villi_dmp_all.tsv.gz",
    "data/processed/week18/dmp/week18_decidua_dmp_all.tsv.gz",
    "data/processed/week18/dmp/week18_paired_dmp_all.tsv.gz",
    "data/processed/week18/dmp/week18_gse43256_dmp_all.tsv.gz",
    "results/tables/week18_download_audit.csv",
    "results/tables/week18_download_manifest.csv",
    "results/tables/week18_gse198700_sample_map_audit.csv",
    "results/tables/week18_gse43256_sample_map_audit.csv",
    "results/tables/week18_gse113600_sample_map_audit.csv",
    "results/tables/week18_platform_annotation_audit.csv",
    "results/tables/week18_gse198700_sample_qc.csv",
    "results/tables/week18_gse198700_dmp_villi.csv",
    "results/tables/week18_gse198700_dmp_villi_sensitivity.csv",
    "results/tables/week18_gse198700_dmp_decidua.csv",
    "results/tables/week18_gse198700_dmp_decidua_sensitivity.csv",
    "results/tables/week18_gse198700_dmp_paired.csv",
    "results/tables/week18_gse198700_dmp_paired_sensitivity.csv",
    "results/tables/week18_gse43256_dmp.csv",
    "results/tables/week18_gse43256_external_direction.csv",
    "results/tables/week18_gse113600_descriptive_direction.csv",
    "results/tables/week18_rpl_methylation_evidence_summary.csv",
    "results/tables/week18_validation.csv",
    "results/tables/week18_run_manifest.csv",
    "results/logs/week18/week18_analysis_settings.json",
    "figures/week18_rpl_methylation_qc.png",
    "figures/week18_rpl_methylation_evidence.png"
)

Set-Location -LiteralPath $projectRoot

if ($RunFirst) {
    & $rscript $analysisScript
    if ($LASTEXITCODE -ne 0) {
        throw "The first Week 18 analysis run failed."
    }
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required reproducibility artifact is missing: $path"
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
    throw "The second Week 18 analysis run failed."
}

$validationPath = Join-Path $projectRoot "results\tables\week18_validation.csv"
$validationFailures = @(
    Import-Csv -LiteralPath $validationPath |
        Where-Object { $_.status -ne "pass" }
)
if ($validationFailures.Count -gt 0) {
    throw "Week 18 technical validation has $($validationFailures.Count) failed checks."
}

$rows = foreach ($path in $absoluteArtifacts) {
    $secondHash = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
    $relativePath = [System.IO.Path]::GetRelativePath($projectRoot, $path) -replace "\\", "/"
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
    throw "Week 18 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 18 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Check: $checkPath"
