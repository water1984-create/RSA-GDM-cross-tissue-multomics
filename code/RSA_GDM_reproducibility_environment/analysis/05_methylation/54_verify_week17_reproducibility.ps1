param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$python = "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
$analysisScript = Join-Path $PSScriptRoot "53_week17_gse200659_analysis.py"
$checkPath = Join-Path $projectRoot "results\tables\week17_gse200659_reproducibility_check.csv"

$artifacts = @(
    "results/tables/week17_gse200659_dmp_all.csv",
    "results/tables/week17_gse200659_dmp_significant.csv",
    "results/tables/week17_gse200659_dmp_sensitivity_significant.csv",
    "results/tables/week17_gse200659_sample_qc.csv",
    "results/tables/week17_gse200659_pca_variance.csv",
    "results/tables/week17_cpg_direction_concordance.csv",
    "results/tables/week17_cpg_replication_summary.csv",
    "results/tables/week17_eqtm_external_evidence.csv",
    "results/tables/week17_eqtm_external_gene_summary.csv",
    "results/tables/week17_program_external_overlap.csv",
    "results/tables/week17_epigenetic_evidence_summary.csv",
    "results/tables/week17_gse200659_validation.csv",
    "results/tables/week17_gse200659_run_manifest.csv",
    "data/processed/week17/gse200659_latent_component_scores.csv",
    "figures/week17_gse200659_external_evidence.png",
    "figures/week17_gse200659_program_overlap.png",
    "results/logs/week17/week17_analysis_settings.json"
)

if ($RunFirst) {
    & $python $analysisScript
    if ($LASTEXITCODE -ne 0) {
        throw "The first Week 17 analysis run failed."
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

& $python $analysisScript
if ($LASTEXITCODE -ne 0) {
    throw "The second Week 17 analysis run failed."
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
    throw "Week 17 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 17 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Check: $checkPath"
