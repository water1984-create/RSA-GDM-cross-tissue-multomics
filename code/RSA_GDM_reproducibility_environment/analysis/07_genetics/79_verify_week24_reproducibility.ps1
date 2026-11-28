param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/07_genetics/78_week24_coloc_m6_analysis.R"
$checkPath = Join-Path $projectRoot "results\tables\week24_reproducibility_check.csv"

$artifacts = @(
    "analysis/00_setup/00_download_week24_coloc_inputs_segmented.ps1",
    "analysis/00_setup/00_filter_week24_gwas_regions.py",
    "analysis/00_setup/00_fetch_week24_qtd_regions.py",
    "analysis/07_genetics/78_week24_coloc_m6_analysis.R",
    "analysis/07_genetics/79_verify_week24_reproducibility.ps1",
    "docs/week24_analysis_plan.md",
    "docs/week24_coloc_m6_report.md",
    "docs/week24_decision_record.md",
    "docs/week24_human_review_checklist.md",
    "data/processed/week24/GCST011887.candidate_regions.tsv.gz",
    "data/processed/week24/QTD000346.candidate_regions.tsv.gz",
    "data/processed/week24/week24_qtd_fetch_manifest.json",
    "results/logs/week24/week24_gwas_region_filter_manifest.json",
    "results/tables/week24_download_integrity.csv",
    "results/tables/week24_eqtl_header_audit.csv",
    "results/tables/week24_eqtl_region_fetch_audit.csv",
    "results/tables/week24_input_integrity.csv",
    "results/tables/week24_region_input_audit.csv",
    "results/tables/week24_allele_harmonisation_audit.csv",
    "results/tables/week24_coloc_primary.csv",
    "results/tables/week24_coloc_prior_sensitivity.csv",
    "results/tables/week24_coloc_window_sensitivity.csv",
    "results/tables/week24_coloc_mhc_sensitivity.csv",
    "results/tables/week24_m6_decision.csv",
    "results/tables/week24_validation.csv",
    "results/tables/week24_run_manifest.csv",
    "results/logs/week24/week24_analysis_settings.json",
    "figures/week24_coloc_m6_audit.png"
)

Set-Location -LiteralPath $projectRoot

function Invoke-Week24Analysis {
    param([string]$AnalysisPath)

    $process = Start-Process `
        -FilePath $rscript `
        -ArgumentList @($AnalysisPath) `
        -NoNewWindow `
        -PassThru
    try {
        $process.PriorityClass = "High"
    } catch {
        # The child can exit before its priority is raised on very short runs.
    }
    $process.WaitForExit()
    if ($process.ExitCode -ne 0) {
        throw "The Week 24 colocalization and M6 analysis failed."
    }
}

$analysisFullPath = Join-Path $projectRoot $analysisScript

if ($RunFirst) {
    Invoke-Week24Analysis -AnalysisPath $analysisFullPath
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 24 reproducibility artifact is missing: $path"
        }
        $path
    }
)

$firstHashes = @{}
foreach ($path in $absoluteArtifacts) {
    $firstHashes[$path] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
}

Invoke-Week24Analysis -AnalysisPath $analysisFullPath

$validationPath = Join-Path $projectRoot "results/tables/week24_validation.csv"
$validation = @(Import-Csv -LiteralPath $validationPath)
$validationFailures = @($validation | Where-Object { $_.status -ne "pass" })
if ($validation.Count -ne 22) {
    throw "Week 24 technical validation must contain 22 checks."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 24 technical validation has $($validationFailures.Count) failed checks."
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
    throw "Week 24 reproducibility check failed for $($failures.Count) artifacts."
}

& $rscript "analysis/07_genetics/77_verify_week23_signature.R"
if ($LASTEXITCODE -ne 0) {
    throw "Week 23 historical signature verification failed."
}

Write-Output "Week 24 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Technical validation: $($validation.Count) checks, 0 failures."
Write-Output "Week 23 historical signature: pass."
