param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/08_paper/86_week26_figures_1_3.R"
$checkPath = Join-Path $projectRoot "results\tables\week26_reproducibility_check.csv"

$artifacts = @(
    "analysis/08_paper/86_week26_figures_1_3.R",
    "analysis/08_paper/87_verify_week26_reproducibility.ps1",
    "docs/week26_analysis_plan.md",
    "docs/week26_figure_generation_report.md",
    "docs/week26_decision_record.md",
    "docs/week26_human_review_checklist.md",
    "figures/week26_fig1_study_design.png",
    "figures/week26_fig2_rpl_discovery.png",
    "figures/week26_fig3_rpl_external_replication.png",
    "results/tables/week26_input_integrity.csv",
    "results/tables/week26_figure_checks.csv",
    "results/tables/week26_panel_completion.csv",
    "results/tables/week26_validation.csv",
    "results/tables/week26_run_manifest.csv",
    "results/logs/week26/week26_figure_settings.json"
)

Set-Location -LiteralPath $projectRoot

function Invoke-Week26Analysis {
    param([string]$AnalysisPath)

    $process = Start-Process `
        -FilePath $rscript `
        -ArgumentList @($AnalysisPath) `
        -NoNewWindow `
        -PassThru `
        -Wait
    if ($process.ExitCode -ne 0) {
        throw "The Week 26 figure analysis failed."
    }
}

if ($RunFirst) {
    Invoke-Week26Analysis -AnalysisPath $analysisScript
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 26 reproducibility artifact is missing: $path"
        }
        $path
    }
)

$firstHashes = @{}
foreach ($path in $absoluteArtifacts) {
    $firstHashes[$path] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
}

Invoke-Week26Analysis -AnalysisPath $analysisScript

$validationPath = Join-Path $projectRoot "results/tables/week26_validation.csv"
$validation = @(Import-Csv -LiteralPath $validationPath)
$validationFailures = @($validation | Where-Object { $_.status -ne "pass" })
if ($validation.Count -ne 19) {
    throw "Week 26 technical validation must contain 19 checks."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 26 technical validation has $($validationFailures.Count) failed checks."
}

$figureChecks = @(Import-Csv -LiteralPath (Join-Path $projectRoot "results/tables/week26_figure_checks.csv"))
if ($figureChecks.Count -ne 3) {
    throw "Week 26 must register exactly three PNG figures."
}
if (@($figureChecks | Where-Object { $_.status -ne "pass" }).Count -gt 0) {
    throw "Week 26 figure checks contain a failed PNG."
}
if (
    @(
        Get-ChildItem -LiteralPath (Join-Path $projectRoot "figures") -File |
            Where-Object { $_.Name -match "week26_fig[4-6]_.*\.png$" }
    ).Count -gt 0
) {
    throw "Week 26 scope violation: Fig. 4-6 PNG files were created."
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
    throw "Week 26 reproducibility check failed for $($failures.Count) artifacts."
}

Write-Output "Week 26 reproducibility passed: $($rows.Count) artifacts with identical SHA256."
Write-Output "Technical validation: $($validation.Count) checks, 0 failures."
Write-Output "Figures: $($figureChecks.Count) PNG files, all checks passed."
