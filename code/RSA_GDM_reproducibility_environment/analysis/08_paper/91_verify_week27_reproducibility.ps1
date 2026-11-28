param(
    [switch]$RunFirst
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$analysisScript = "analysis/08_paper/90_week27_figures_4_6.R"
$pixelCompareScript = "analysis/08_paper/91_compare_week27_png_reproducibility.R"
$checkPath = Join-Path $projectRoot "results\tables\week27_reproducibility_check.csv"
$pixelFractionLimit = 0.001
$pixelMaxAbsLimit = 0.10

$artifacts = @(
    "analysis/08_paper/90_week27_figures_4_6.R",
    "analysis/08_paper/91_verify_week27_reproducibility.ps1",
    "analysis/08_paper/91_compare_week27_png_reproducibility.R",
    "docs/week27_analysis_plan.md",
    "docs/week27_figure_generation_report.md",
    "docs/week27_decision_record.md",
    "docs/week27_human_review_checklist.md",
    "figures/week27_fig4_gdm_discovery.png",
    "figures/week27_fig5_cell_epigenetic_context.png",
    "figures/week27_fig6_parallel_programs.png",
    "figures/week27_fig6d_claim_boundary_supplement.png",
    "results/tables/week27_input_integrity.csv",
    "results/tables/week27_figure_checks.csv",
    "results/tables/week27_panel_completion.csv",
    "results/tables/week27_validation.csv",
    "results/tables/week27_run_manifest.csv",
    "results/logs/week27/week27_figure_settings.json"
)

Set-Location -LiteralPath $projectRoot

function Invoke-Week27Analysis {
    param([string]$AnalysisPath)

    $process = Start-Process `
        -FilePath $rscript `
        -ArgumentList @($AnalysisPath) `
        -NoNewWindow `
        -PassThru `
        -Wait
    if ($process.ExitCode -ne 0) {
        throw "The Week 27 figure analysis failed."
    }
}

if ($RunFirst) {
    Invoke-Week27Analysis -AnalysisPath $analysisScript
}

$absoluteArtifacts = @(
    $artifacts | ForEach-Object {
        $path = Join-Path $projectRoot $_
        if (-not (Test-Path -LiteralPath $path)) {
            throw "Required Week 27 reproducibility artifact is missing: $path"
        }
        $path
    }
)

$baselinePngDir = Join-Path $projectRoot "results/logs/week27/reproducibility_baseline"
New-Item -ItemType Directory -Path $baselinePngDir -Force | Out-Null
$baselinePngs = @{}
foreach ($path in $absoluteArtifacts) {
    if ([IO.Path]::GetExtension($path) -eq ".png") {
        $baselinePath = Join-Path $baselinePngDir (Split-Path -Leaf $path)
        Copy-Item -LiteralPath $path -Destination $baselinePath -Force
        $baselinePngs[$path] = $baselinePath
    }
}

$firstHashes = @{}
foreach ($path in $absoluteArtifacts) {
    $firstHashes[$path] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
}

Invoke-Week27Analysis -AnalysisPath $analysisScript

$validationPath = Join-Path $projectRoot "results/tables/week27_validation.csv"
$validation = @(Import-Csv -LiteralPath $validationPath)
$validationFailures = @($validation | Where-Object { $_.status -ne "pass" })
if ($validation.Count -ne 37) {
    throw "Week 27 technical validation must contain 37 checks."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 27 technical validation has $($validationFailures.Count) failed checks."
}

$figureChecks = @(
    Import-Csv -LiteralPath (
        Join-Path $projectRoot "results/tables/week27_figure_checks.csv"
    )
)
if ($figureChecks.Count -ne 4) {
    throw "Week 27 must register exactly four PNG figures."
}
if (@($figureChecks | Where-Object { $_.status -ne "pass" }).Count -gt 0) {
    throw "Week 27 figure checks contain a failed PNG."
}

$panels = @(
    Import-Csv -LiteralPath (
        Join-Path $projectRoot "results/tables/week27_panel_completion.csv"
    )
)
if ($panels.Count -ne 11) {
    throw "Week 27 must register exactly eleven panel rows."
}
if (@($panels | Where-Object { $_.status -ne "rendered" }).Count -gt 0) {
    throw "Week 27 panel completion contains an unrendered panel."
}
if (@($panels | Where-Object { $_.placement -eq "main" }).Count -ne 10) {
    throw "Week 27 must contain ten main panels."
}
if (@($panels | Where-Object { $_.placement -eq "supplement_ready" }).Count -ne 1) {
    throw "Week 27 must contain one supplement-ready panel."
}
if (@($panels | Where-Object { $_.panel_id -eq "Fig6D" }).Count -ne 1) {
    throw "Week 27 must register Fig. 6D exactly once."
}
if (
    @(
        $panels |
            Where-Object {
                $_.panel_id -eq "Fig6D" -and
                $_.placement -ne "supplement_ready"
            }
    ).Count -gt 0
) {
    throw "Week 27 scope violation: Fig. 6D must remain supplement-ready."
}

$figureFiles = @(
    Get-ChildItem -LiteralPath (Join-Path $projectRoot "figures") -File |
        Where-Object { $_.Name -like "week27_*.png" }
)
if ($figureFiles.Count -ne 4) {
    throw "Week 27 must create exactly four Week 27 PNG files."
}
if (@($figureFiles | Where-Object { $_.Name -match "week27_figS" }).Count -gt 0) {
    throw "Week 27 scope violation: supplemental Fig. S1/S2 were created."
}

$claimRows = @(
    Import-Csv -LiteralPath (
        Join-Path $projectRoot "results/tables/week25_claim_boundary_matrix.csv"
    )
)
$claimCounts = $claimRows | Group-Object status -AsHashTable -AsString
if (
    $claimRows.Count -ne 12 -or
    $claimCounts["allowed"].Count -ne 3 -or
    $claimCounts["conditional"].Count -ne 2 -or
    $claimCounts["prohibited"].Count -ne 7
) {
    throw "Week 27 claim-boundary counts do not match the frozen 3/2/7 matrix."
}

$settings = Get-Content -LiteralPath (
    Join-Path $projectRoot "results/logs/week27/week27_figure_settings.json"
) -Raw | ConvertFrom-Json
if ($settings.status -ne "completed_pending_human_review") {
    throw "Week 27 technical status must remain pending human review."
}
if ($settings.week28_gate -ne "hold_until_week27_human_confirmation") {
    throw "Week 27 scope violation: Week 28 must remain locked."
}
if ($settings.m3_status -ne "not_met" -or $settings.m4_status -ne "not_met") {
    throw "Week 27 evidence boundary violation for M3 or M4."
}
if ($settings.m5_status -ne "not_met_no_program_passed_permutation_and_FDR") {
    throw "Week 27 evidence boundary violation for M5."
}
if ($settings.m6_status -ne "not_met_no_robust_colocalization") {
    throw "Week 27 evidence boundary violation for M6."
}
if ($settings.causal_claim -ne "not_established") {
    throw "Week 27 causal-claim boundary violation."
}
if ($settings.shared_axis_status -ne "not_established") {
    throw "Week 27 shared-axis boundary violation."
}
if ($settings.paper_program_language -ne "parallel_tissue_programs") {
    throw "Week 27 program-language boundary violation."
}

$rows = foreach ($path in $absoluteArtifacts) {
    $secondHash = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash
    $relativePath = $path.Substring($projectRoot.Length).TrimStart("\", "/") -replace "\\", "/"
    $exactMatch = if ($firstHashes[$path] -eq $secondHash) { "pass" } else { "fail" }
    $comparisonMode = "exact_sha256"
    $pixelWidth = $null
    $pixelHeight = $null
    $pixelChanged = $null
    $pixelTotal = $null
    $pixelFraction = $null
    $pixelMaxAbs = $null
    $pixelStatus = "not_applicable"
    $overallStatus = $exactMatch

    if ($baselinePngs.ContainsKey($path)) {
        $pixelResultPath = Join-Path $baselinePngDir (
            (Split-Path -Leaf $path) + ".pixel.csv"
        )
        $baselineRelative = $baselinePngs[$path].Substring(
            $projectRoot.Length
        ).TrimStart("\", "/") -replace "\\", "/"
        $pixelResultRelative = $pixelResultPath.Substring(
            $projectRoot.Length
        ).TrimStart("\", "/") -replace "\\", "/"
        & $rscript $pixelCompareScript $baselineRelative $relativePath $pixelResultRelative
        if ($LASTEXITCODE -ne 0) {
            throw "Pixel-level PNG reproducibility comparison failed for $relativePath"
        }
        $pixelResult = Import-Csv -LiteralPath $pixelResultPath
        $pixelWidth = $pixelResult.width_px
        $pixelHeight = $pixelResult.height_px
        $pixelChanged = $pixelResult.changed_pixels
        $pixelTotal = $pixelResult.total_pixels
        $pixelFraction = [double]$pixelResult.changed_fraction
        $pixelMaxAbs = [double]$pixelResult.max_abs_channel_diff
        $pixelStatus = if (
            $pixelFraction -le $pixelFractionLimit -and
            $pixelMaxAbs -le $pixelMaxAbsLimit
        ) {
            "pass"
        } else {
            "fail"
        }
        $comparisonMode = "exact_sha256_or_pixel_tolerance"
        $overallStatus = $pixelStatus
    }

    [pscustomobject]@{
        artifact = $relativePath
        bytes = (Get-Item -LiteralPath $path).Length
        sha256_run1 = $firstHashes[$path]
        sha256_run2 = $secondHash
        exact_match = $exactMatch
        comparison_mode = $comparisonMode
        pixel_width = $pixelWidth
        pixel_height = $pixelHeight
        pixel_changed = $pixelChanged
        pixel_total = $pixelTotal
        pixel_changed_fraction = $pixelFraction
        pixel_max_abs_channel_diff = $pixelMaxAbs
        pixel_fraction_limit = if ($comparisonMode -eq "exact_sha256") { $null } else { $pixelFractionLimit }
        pixel_max_abs_limit = if ($comparisonMode -eq "exact_sha256") { $null } else { $pixelMaxAbsLimit }
        pixel_status = $pixelStatus
        overall_status = $overallStatus
        first_run_source = if ($RunFirst) { "clean_script_invocation" } else { "existing_completed_output" }
    }
}

$rows | Export-Csv -LiteralPath $checkPath -NoTypeInformation -Encoding utf8
$failures = @($rows | Where-Object { $_.overall_status -ne "pass" })
if ($failures.Count -gt 0) {
    throw "Week 27 reproducibility check failed for $($failures.Count) artifacts."
}

$exactCount = @($rows | Where-Object { $_.exact_match -eq "pass" }).Count
$pixelCount = @($rows | Where-Object { $_.pixel_status -eq "pass" }).Count
Write-Output "Week 27 reproducibility passed: $($rows.Count) artifacts."
Write-Output "Exact SHA256 matches: $exactCount; pixel-equivalent PNGs: $pixelCount."
Write-Output "Technical validation: $($validation.Count) checks, 0 failures."
Write-Output "Panels: 10 main and 1 supplement-ready."
Write-Output "Figures: $($figureChecks.Count) PNG files, all checks passed."
Write-Output "Gate: week28 = hold_until_week27_human_confirmation."
