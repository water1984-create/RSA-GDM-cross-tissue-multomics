param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/06_integration/63_week19_multimodal_evidence.R"
$checkPath = Join-Path $projectRoot "results\tables\week19_reproducibility_check.csv"

$artifacts = @(
    "analysis/06_integration/63_week19_multimodal_evidence.R",
    "analysis/06_integration/64_verify_week19_reproducibility.ps1",
    "docs/week19_analysis_plan.md",
    "docs/snapshots/week17_schedule_baseline_30_32w.md",
    "docs/snapshots/week18_decision_log.md",
    "docs/snapshots/week18_schedule_baseline_30_32w.md",
    "docs/snapshots/week17_schedule_baseline_30_32w.provenance.csv",
    "docs/snapshots/week18_signed_live_documents.provenance.csv",
    "results/tables/week19_candidate_axis_evidence.csv",
    "results/tables/week19_multimodal_evidence_matrix.csv",
    "results/tables/week19_m4_criterion_audit.csv",
    "results/tables/week19_input_integrity_audit.csv",
    "results/tables/week19_live_document_snapshot_audit.csv",
    "results/tables/week19_week17_signature_snapshot_audit.csv",
    "results/tables/week19_validation.csv",
    "results/tables/week19_run_manifest.csv",
    "results/logs/week19/week19_analysis_settings.json",
    "figures/week19_multimodal_evidence.png"
)

Set-Location -LiteralPath $projectRoot

if ($RunFirst) {
    & $rscript $analysisScript
    if ($LASTEXITCODE -ne 0) {
        throw "The first Week 19 analysis run failed."
    }
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 19 reproducibility artifact is missing: $path"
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
    throw "The second Week 19 analysis run failed."
}

$validationPath = Join-Path $projectRoot "results\tables\week19_validation.csv"
$validationFailures = @(
    Import-Csv -LiteralPath $validationPath |
        Where-Object { $_.status -ne "pass" }
)
if ($validationFailures.Count -gt 0) {
    throw "Week 19 technical validation has $($validationFailures.Count) failed checks."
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
    throw "Week 19 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 19 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Validation: 0 failures."
Write-Output "M4: not_met; shared axis: deferred_to_week20."
