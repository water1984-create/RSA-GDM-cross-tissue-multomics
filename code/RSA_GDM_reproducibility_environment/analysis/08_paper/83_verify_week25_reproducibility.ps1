param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/08_paper/82_week25_evidence_grading.R"
$checkPath = Join-Path $projectRoot "results\tables\week25_reproducibility_check.csv"

$artifacts = @(
    "analysis/08_paper/82_week25_evidence_grading.R",
    "analysis/08_paper/83_verify_week25_reproducibility.ps1",
    "docs/week25_analysis_plan.md",
    "docs/week25_evidence_grading_report.md",
    "docs/week25_main_figure_design.md",
    "docs/week25_manuscript_outline.md",
    "docs/week25_decision_record.md",
    "docs/week25_human_review_checklist.md",
    "results/tables/week25_input_integrity.csv",
    "results/tables/main_evidence_table.csv",
    "results/tables/week25_evidence_matrix.csv",
    "results/tables/week25_candidate_master.csv",
    "results/tables/week25_claim_boundary_matrix.csv",
    "results/tables/week25_figure_panel_plan.csv",
    "results/tables/week25_publication_readiness.csv",
    "results/tables/week25_validation.csv",
    "results/tables/week25_run_manifest.csv",
    "results/logs/week25/week25_evidence_settings.json",
    "figures/week25_main_figure_map.png"
)

Set-Location -LiteralPath $projectRoot

function Invoke-Week25Analysis {
    param([string]$AnalysisPath)

    $process = Start-Process `
        -FilePath $rscript `
        -ArgumentList @($AnalysisPath) `
        -NoNewWindow `
        -PassThru `
        -Wait
    if ($process.ExitCode -ne 0) {
        throw "The Week 25 evidence-grading analysis failed."
    }
}

$analysisFullPath = Join-Path $projectRoot $analysisScript

if ($RunFirst) {
    Invoke-Week25Analysis -AnalysisPath $analysisFullPath
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 25 reproducibility artifact is missing: $path"
        }
        $path
    }
)

$firstHashes = @{}
foreach ($path in $absoluteArtifacts) {
    $firstHashes[$path] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
}

Invoke-Week25Analysis -AnalysisPath $analysisFullPath

$validationPath = Join-Path $projectRoot "results/tables/week25_validation.csv"
$validation = @(Import-Csv -LiteralPath $validationPath)
$validationFailures = @($validation | Where-Object { $_.status -ne "pass" })
if ($validation.Count -ne 32) {
    throw "Week 25 technical validation must contain 32 checks."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 25 technical validation has $($validationFailures.Count) failed checks."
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
    throw "Week 25 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 25 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Technical validation: $($validation.Count) checks, 0 failures."
