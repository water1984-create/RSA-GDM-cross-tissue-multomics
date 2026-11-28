param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$remoteAuditScript = "analysis/00_setup/00_audit_week23_remote_inputs.ps1"
$candidateMapScript = "analysis/00_setup/00_build_week23_candidate_map.R"
$readinessScript = "analysis/07_genetics/74_week23_coloc_readiness.R"
$checkPath = Join-Path $projectRoot "results\tables\week23_reproducibility_check.csv"

$artifacts = @(
    "analysis/00_setup/00_audit_week23_remote_inputs.ps1",
    "analysis/00_setup/00_build_week23_candidate_map.R",
    "analysis/07_genetics/74_week23_coloc_readiness.R",
    "analysis/07_genetics/75_verify_week23_reproducibility.ps1",
    "docs/week23_analysis_plan.md",
    "docs/week23_coloc_readiness_report.md",
    "docs/week23_human_review_checklist.md",
    "docs/week23_decision_record.md",
    "data/metadata/week23_candidate_gene_grch38.csv",
    "data/metadata/week23_eqtl_dataset_metadata_r7.tsv",
    "data/metadata/week23_gcst011887_harmonised_meta.yaml",
    "data/metadata/week23_gcst011887_harmonised_md5sum.txt",
    "data/raw/eqtl/QTD000346/QTD000346.permuted.tsv.gz",
    "results/tables/week23_eqtl_input_audit.csv",
    "results/tables/week23_gwas_identity_audit.csv",
    "results/tables/week23_remote_endpoint_audit.csv",
    "results/tables/week23_laisk_zip_inventory.csv",
    "results/tables/week23_input_role_decision.csv",
    "results/tables/week23_eqtl_candidate_availability.csv",
    "results/tables/week23_coloc_results.csv",
    "results/tables/week23_coloc_smoke_test.csv",
    "results/tables/week23_software_audit.csv",
    "results/tables/week23_validation.csv",
    "results/tables/week23_run_manifest.csv",
    "results/logs/week23/week23_analysis_settings.json",
    "figures/week23_coloc_readiness.png"
)

Set-Location -LiteralPath $projectRoot

function Invoke-Week23Analysis {
    param(
        [string]$RemoteAuditPath,
        [string]$CandidateMapPath,
        [string]$ReadinessPath
    )

    & $RemoteAuditPath
    if (-not $?) {
        throw "The Week 23 remote input audit failed."
    }

    & $rscript $CandidateMapPath
    if ($LASTEXITCODE -ne 0) {
        throw "The Week 23 candidate mapping run failed."
    }

    & $rscript $ReadinessPath
    if ($LASTEXITCODE -ne 0) {
        throw "The Week 23 colocalization readiness run failed."
    }
}

$remoteAuditFullPath = Join-Path $projectRoot $remoteAuditScript
$candidateMapFullPath = Join-Path $projectRoot $candidateMapScript
$readinessFullPath = Join-Path $projectRoot $readinessScript

if ($RunFirst) {
    Invoke-Week23Analysis `
        -RemoteAuditPath $remoteAuditFullPath `
        -CandidateMapPath $candidateMapFullPath `
        -ReadinessPath $readinessFullPath
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 23 reproducibility artifact is missing: $path"
        }
        $path
    }
)

$firstHashes = @{}
foreach ($path in $absoluteArtifacts) {
    $firstHashes[$path] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
}

Invoke-Week23Analysis `
    -RemoteAuditPath $remoteAuditFullPath `
    -CandidateMapPath $candidateMapFullPath `
    -ReadinessPath $readinessFullPath

$validationPath = Join-Path $projectRoot "results/tables/week23_validation.csv"
$validation = @(Import-Csv -LiteralPath $validationPath)
$validationFailures = @($validation | Where-Object { $_.status -ne "pass" })
if ($validation.Count -ne 18) {
    throw "Week 23 technical validation must contain 18 checks."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 23 technical validation has $($validationFailures.Count) failed checks."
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
    throw "Week 23 reproducibility check failed for $($failures.Count) artifacts."
}

& $rscript "analysis/07_genetics/73_verify_week22_signature.R"
if ($LASTEXITCODE -ne 0) {
    throw "Week 22 historical signature verification failed."
}

Write-Output "Week 23 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Technical validation: $($validation.Count) checks, 0 failures."
Write-Output "Real colocalization: not run."
Write-Output "M6: not_evaluated_week23."
