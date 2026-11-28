param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/06_integration/67_week20_program_overlap.R"
$checkPath = Join-Path $projectRoot "results\tables\week20_reproducibility_check.csv"

$artifacts = @(
    "analysis/06_integration/67_week20_program_overlap.R",
    "analysis/06_integration/68_verify_week20_reproducibility.ps1",
    "docs/week20_analysis_plan.md",
    "docs/snapshots/week19_decision_log.md",
    "docs/snapshots/week19_schedule_baseline_30_32w.md",
    "docs/snapshots/week19_signed_live_documents.provenance.csv",
    "results/tables/week20_frozen_program_inventory.csv",
    "results/tables/week20_shared_program_table.csv",
    "results/tables/week20_program_overlap_audit.csv",
    "results/tables/week20_collection_overlap_summary.csv",
    "results/tables/week20_input_integrity_audit.csv",
    "results/tables/week20_week19_signature_snapshot_audit.csv",
    "results/tables/week20_validation.csv",
    "results/tables/week20_run_manifest.csv",
    "results/logs/week20/week20_analysis_settings.json",
    "figures/week20_shared_program_map.png"
)

Set-Location -LiteralPath $projectRoot

if ($RunFirst) {
    & $rscript $analysisScript
    if ($LASTEXITCODE -ne 0) {
        throw "The first Week 20 analysis run failed."
    }
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 20 reproducibility artifact is missing: $path"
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
    throw "The second Week 20 analysis run failed."
}

$validationPath = Join-Path $projectRoot "results\tables\week20_validation.csv"
$validationFailures = @(
    Import-Csv -LiteralPath $validationPath |
        Where-Object { $_.status -ne "pass" }
)
if ($validationFailures.Count -gt 0) {
    throw "Week 20 technical validation has $($validationFailures.Count) failed checks."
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
    throw "Week 20 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 20 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Validation: 0 failures."
Write-Output "Shared axis: descriptive_program_overlap_only_pending_week21."
