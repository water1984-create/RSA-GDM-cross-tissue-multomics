[CmdletBinding()]
param(
    [string]$Rscript = $(if ($env:RSCRIPT_BIN) { $env:RSCRIPT_BIN } elseif (Test-Path "C:\R\R-4.5.3\bin\Rscript.exe") { "C:\R\R-4.5.3\bin\Rscript.exe" } else { "Rscript" })
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$script:ProjectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$cleanRoot = Join-Path $script:ProjectRoot "results/logs/week29/clean_room"
$comparisonRoot = Join-Path $cleanRoot "comparisons"
$pixelScript = Join-Path $script:ProjectRoot "analysis/08_paper/91_compare_week27_png_reproducibility.R"
$pixelFractionLimit = 0.001
$pixelMaxAbsLimit = 0.10

function Resolve-ProjectPath {
    param([Parameter(Mandatory = $true)][string]$Path)
    return [System.IO.Path]::GetFullPath((Join-Path $script:ProjectRoot $Path))
}

function Assert-WithinProject {
    param([Parameter(Mandatory = $true)][string]$Path)
    $root = [System.IO.Path]::GetFullPath($script:ProjectRoot).TrimEnd("\") + "\"
    $resolved = [System.IO.Path]::GetFullPath($Path)
    if (-not $resolved.StartsWith($root, [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "Path is outside the project root: $resolved"
    }
}

function Reset-CleanDirectory {
    param([Parameter(Mandatory = $true)][string]$Path)
    Assert-WithinProject $Path
    if (Test-Path -LiteralPath $Path) {
        Remove-Item -LiteralPath $Path -Recurse -Force
    }
    New-Item -ItemType Directory -Path $Path -Force | Out-Null
}

function Copy-ProjectFiles {
    param(
        [Parameter(Mandatory = $true)][string]$DestinationRoot,
        [Parameter(Mandatory = $true)][string[]]$RelativePaths
    )
    foreach ($relativePath in $RelativePaths) {
        $source = Resolve-ProjectPath $relativePath
        if (-not (Test-Path -LiteralPath $source -PathType Leaf)) {
            throw "Required clean-room input is missing: $relativePath"
        }
        $destination = Join-Path $DestinationRoot $relativePath
        New-Item -ItemType Directory -Path (Split-Path -Parent $destination) -Force | Out-Null
        Copy-Item -LiteralPath $source -Destination $destination -Force
    }
}

function Get-Sha256 {
    param([Parameter(Mandatory = $true)][string]$Path)
    return (Get-FileHash -LiteralPath $Path -Algorithm SHA256).Hash.ToUpperInvariant()
}

function Invoke-RStage {
    param(
        [Parameter(Mandatory = $true)][string]$Root,
        [Parameter(Mandatory = $true)][string]$RelativeScript,
        [Parameter(Mandatory = $true)][string]$LogPath
    )
    $scriptPath = Join-Path $Root $RelativeScript
    if (-not (Test-Path -LiteralPath $scriptPath -PathType Leaf)) {
        throw "Clean-room stage script is missing: $RelativeScript"
    }
    Push-Location $Root
    $previousErrorActionPreference = $ErrorActionPreference
    try {
        # R may emit harmless locale warnings on stderr during startup.
        # Keep those warnings in the stage log without treating them as a failed process.
        $ErrorActionPreference = "Continue"
        & $Rscript $RelativeScript *> $LogPath
        $exitCode = $LASTEXITCODE
    } finally {
        $ErrorActionPreference = $previousErrorActionPreference
        Pop-Location
    }
    if ($exitCode -ne 0) {
        throw "Clean-room stage failed ($exitCode): $RelativeScript. See $LogPath"
    }
}

function Get-SemanticManifestText {
    param([Parameter(Mandatory = $true)][string]$Path)
    $rows = @(Import-Csv -LiteralPath $Path)
    $nonPng = @($rows | Where-Object { $_.path -notmatch "\.png$" })
    $pngPaths = @(
        $rows |
            Where-Object { $_.path -match "\.png$" } |
            ForEach-Object { $_.path } |
            Sort-Object
    )
    $nonPngText = if ($nonPng.Count -gt 0) {
        @($nonPng | ConvertTo-Csv -NoTypeInformation) -join "`n"
    } else {
        ""
    }
    return "$nonPngText`nPNG_PATHS:`n$($pngPaths -join "`n")"
}

function Compare-ExactArtifact {
    param(
        [Parameter(Mandatory = $true)][string]$Baseline,
        [Parameter(Mandatory = $true)][string]$RunOne,
        [Parameter(Mandatory = $true)][string]$RunTwo
    )
    return [pscustomobject]@{
        baseline_vs_run1 = (Get-Sha256 $Baseline) -eq (Get-Sha256 $RunOne)
        baseline_vs_run2 = (Get-Sha256 $Baseline) -eq (Get-Sha256 $RunTwo)
        run1_vs_run2    = (Get-Sha256 $RunOne) -eq (Get-Sha256 $RunTwo)
    }
}

function Compare-PixelArtifact {
    param(
        [Parameter(Mandatory = $true)][string]$ArtifactId,
        [Parameter(Mandatory = $true)][string]$Baseline,
        [Parameter(Mandatory = $true)][string]$RunOne,
        [Parameter(Mandatory = $true)][string]$RunTwo
    )
    $checks = @(
        @{ Name = "baseline_vs_run1"; Before = $Baseline; After = $RunOne },
        @{ Name = "baseline_vs_run2"; Before = $Baseline; After = $RunTwo },
        @{ Name = "run1_vs_run2"; Before = $RunOne; After = $RunTwo }
    )
    $result = [ordered]@{}
    foreach ($check in $checks) {
        $before = Get-Sha256 $check.Before
        $after = Get-Sha256 $check.After
        if ($before -eq $after) {
            $result[$check.Name] = $true
            continue
        }
        $pixelCsv = Join-Path $comparisonRoot ("{0}_{1}.pixel.csv" -f $ArtifactId, $check.Name)
        $previousErrorActionPreference = $ErrorActionPreference
        try {
            $ErrorActionPreference = "Continue"
            & $Rscript $pixelScript $check.Before $check.After $pixelCsv *> $null
            $pixelExitCode = $LASTEXITCODE
        } finally {
            $ErrorActionPreference = $previousErrorActionPreference
        }
        if ($pixelExitCode -ne 0) {
            $result[$check.Name] = $false
            continue
        }
        $pixelRow = @(Import-Csv -LiteralPath $pixelCsv)[0]
        $result[$check.Name] = (
            [double]$pixelRow.changed_fraction -le $pixelFractionLimit -and
            [double]$pixelRow.max_abs_channel_diff -le $pixelMaxAbsLimit
        )
    }
    return [pscustomobject]$result
}

function Compare-SemanticManifest {
    param(
        [Parameter(Mandatory = $true)][string]$Baseline,
        [Parameter(Mandatory = $true)][string]$RunOne,
        [Parameter(Mandatory = $true)][string]$RunTwo
    )
    $baseText = Get-SemanticManifestText $Baseline
    $runOneText = Get-SemanticManifestText $RunOne
    $runTwoText = Get-SemanticManifestText $RunTwo
    return [pscustomobject]@{
        baseline_vs_run1 = $baseText -ceq $runOneText
        baseline_vs_run2 = $baseText -ceq $runTwoText
        run1_vs_run2    = $runOneText -ceq $runTwoText
    }
}

$upstreamInputs = @(
    "analysis/00_setup/analysis_lock_v1.md",
    "docs/week25_signature_record.md",
    "analysis/08_paper/82_week25_evidence_grading.R",
    "analysis/08_paper/86_week26_figures_1_3.R",
    "analysis/08_paper/90_week27_figures_4_6.R",
    "results/tables/lock_v1/rpl_candidate_genes.csv",
    "results/tables/lock_v1/gdm_candidate_genes.csv",
    "results/tables/week12_candidate_replication_grades.csv",
    "results/tables/week12_replication_evidence.csv",
    "results/tables/week19_multimodal_evidence_matrix.csv",
    "results/tables/week19_candidate_axis_evidence.csv",
    "results/tables/week20_shared_program_table.csv",
    "results/tables/week21_program_permutation_results.csv",
    "results/tables/week22_feasibility_decision.csv",
    "results/tables/week23_eqtl_candidate_availability.csv",
    "results/tables/week24_coloc_primary.csv",
    "results/tables/week24_coloc_prior_sensitivity.csv",
    "results/tables/week24_coloc_window_sensitivity.csv",
    "results/tables/week24_coloc_mhc_sensitivity.csv",
    "results/tables/week24_m6_decision.csv",
    "results/tables/lock_v1/week9_signature_manifest.csv",
    "results/tables/week12_signature_manifest.csv",
    "results/tables/week19_signature_manifest.csv",
    "results/tables/week20_signature_manifest.csv",
    "results/tables/week21_signature_manifest.csv",
    "results/tables/week22_signature_manifest.csv",
    "results/tables/week23_signature_manifest.csv",
    "results/tables/week24_signature_manifest.csv",
    "results/tables/rpl_de_results.csv",
    "results/tables/rpl_wgcna_modules.csv",
    "results/tables/rpl_pathways_significant.csv",
    "results/tables/week12_rpl_candidate_gene_loo.csv",
    "results/tables/gdm_de_results.csv",
    "results/tables/gdm_pathways_significant.csv",
    "results/tables/week12_program_evidence.csv",
    "results/tables/week14_rpl_celltype_localization.csv",
    "results/tables/week15_gdm_celltype_localization.csv",
    "results/tables/week16_eqtm_gene_summary.csv",
    "results/tables/week17_epigenetic_evidence_summary.csv",
    "results/tables/week17_cpg_replication_summary.csv",
    "results/tables/week21_null_coherence_summary.csv",
    "data/metadata/independence_map.csv",
    "data/metadata/sample_unit_audit.csv"
) | Select-Object -Unique

if (-not (Test-Path -LiteralPath $Rscript) -and $Rscript -ne "Rscript") {
    throw "Rscript not found: $Rscript"
}
if (-not (Test-Path -LiteralPath $pixelScript -PathType Leaf)) {
    throw "PNG comparison script is missing."
}

Reset-CleanDirectory $cleanRoot
New-Item -ItemType Directory -Path $comparisonRoot -Force | Out-Null

$runRoots = @(
    (Join-Path $cleanRoot "run1"),
    (Join-Path $cleanRoot "run2")
)
$stages = @(
    "analysis/08_paper/82_week25_evidence_grading.R",
    "analysis/08_paper/86_week26_figures_1_3.R",
    "analysis/08_paper/90_week27_figures_4_6.R"
)

foreach ($runRoot in $runRoots) {
    Reset-CleanDirectory $runRoot
    New-Item -ItemType Directory -Path (Join-Path $runRoot "figures") -Force | Out-Null
    New-Item -ItemType Directory -Path (Join-Path $runRoot "results/tables") -Force | Out-Null
    foreach ($stageDir in @("week25", "week26", "week27")) {
        New-Item -ItemType Directory -Path (Join-Path $runRoot "results/logs/$stageDir") -Force | Out-Null
    }
    New-Item -ItemType Directory -Path (Join-Path $runRoot "results/logs/week29") -Force | Out-Null
    Copy-ProjectFiles -DestinationRoot $runRoot -RelativePaths $upstreamInputs
    foreach ($stage in $stages) {
        $logName = [System.IO.Path]::GetFileNameWithoutExtension($stage) + ".log"
        $logPath = Join-Path $runRoot ("results/logs/week29/" + $logName)
        Invoke-RStage -Root $runRoot -RelativeScript $stage -LogPath $logPath
    }
}

$exactArtifacts = @(
    "results/tables/main_evidence_table.csv",
    "results/tables/week25_evidence_matrix.csv",
    "results/tables/week25_candidate_master.csv",
    "results/tables/week25_claim_boundary_matrix.csv",
    "results/tables/week25_figure_panel_plan.csv",
    "results/tables/week25_publication_readiness.csv",
    "results/tables/week25_validation.csv",
    "results/tables/week25_input_integrity.csv",
    "results/tables/week25_run_manifest.csv",
    "results/logs/week25/week25_evidence_settings.json",
    "results/tables/week26_input_integrity.csv",
    "results/tables/week26_figure_checks.csv",
    "results/tables/week26_panel_completion.csv",
    "results/tables/week26_validation.csv",
    "results/logs/week26/week26_figure_settings.json",
    "results/tables/week27_input_integrity.csv",
    "results/tables/week27_figure_checks.csv",
    "results/tables/week27_panel_completion.csv",
    "results/tables/week27_validation.csv",
    "results/tables/week27_run_manifest.csv",
    "results/logs/week27/week27_figure_settings.json"
)
$pixelArtifacts = @(
    "figures/week25_main_figure_map.png",
    "figures/week26_fig1_study_design.png",
    "figures/week26_fig2_rpl_discovery.png",
    "figures/week26_fig3_rpl_external_replication.png",
    "figures/week27_fig4_gdm_discovery.png",
    "figures/week27_fig5_cell_epigenetic_context.png",
    "figures/week27_fig6_parallel_programs.png",
    "figures/week27_fig6d_claim_boundary_supplement.png"
)
$manifestArtifacts = @("results/tables/week26_run_manifest.csv")

$comparisonRows = [System.Collections.Generic.List[object]]::new()
$summaryRows = [System.Collections.Generic.List[object]]::new()

foreach ($relativePath in $exactArtifacts) {
    $baseline = Resolve-ProjectPath $relativePath
    $runOne = Join-Path $runRoots[0] $relativePath
    $runTwo = Join-Path $runRoots[1] $relativePath
    $result = Compare-ExactArtifact -Baseline $baseline -RunOne $runOne -RunTwo $runTwo
    foreach ($name in @("baseline_vs_run1", "baseline_vs_run2", "run1_vs_run2")) {
        $comparisonRows.Add([pscustomobject][ordered]@{
            artifact_id = $relativePath.Replace("/", "_").Replace(".", "_")
            path = $relativePath
            category = "exact_sha256"
            comparison = $name
            status = if ($result.$name) { "pass" } else { "fail" }
        })
    }
    $summaryRows.Add([pscustomobject][ordered]@{
        artifact_id = $relativePath.Replace("/", "_").Replace(".", "_")
        path = $relativePath
        category = "exact_sha256"
        baseline_vs_run1 = if ($result.baseline_vs_run1) { "pass" } else { "fail" }
        baseline_vs_run2 = if ($result.baseline_vs_run2) { "pass" } else { "fail" }
        run1_vs_run2 = if ($result.run1_vs_run2) { "pass" } else { "fail" }
        status = if ($result.baseline_vs_run1 -and $result.baseline_vs_run2 -and $result.run1_vs_run2) { "pass" } else { "fail" }
    })
}

foreach ($relativePath in $pixelArtifacts) {
    $baseline = Resolve-ProjectPath $relativePath
    $runOne = Join-Path $runRoots[0] $relativePath
    $runTwo = Join-Path $runRoots[1] $relativePath
    $artifactId = [System.IO.Path]::GetFileNameWithoutExtension($relativePath)
    $result = Compare-PixelArtifact -ArtifactId $artifactId -Baseline $baseline -RunOne $runOne -RunTwo $runTwo
    foreach ($name in @("baseline_vs_run1", "baseline_vs_run2", "run1_vs_run2")) {
        $comparisonRows.Add([pscustomobject][ordered]@{
            artifact_id = $artifactId
            path = $relativePath
            category = "png_pixel_tolerance"
            comparison = $name
            status = if ($result.$name) { "pass" } else { "fail" }
        })
    }
    $summaryRows.Add([pscustomobject][ordered]@{
        artifact_id = $artifactId
        path = $relativePath
        category = "png_pixel_tolerance"
        baseline_vs_run1 = if ($result.baseline_vs_run1) { "pass" } else { "fail" }
        baseline_vs_run2 = if ($result.baseline_vs_run2) { "pass" } else { "fail" }
        run1_vs_run2 = if ($result.run1_vs_run2) { "pass" } else { "fail" }
        status = if ($result.baseline_vs_run1 -and $result.baseline_vs_run2 -and $result.run1_vs_run2) { "pass" } else { "fail" }
    })
}

foreach ($relativePath in $manifestArtifacts) {
    $baseline = Resolve-ProjectPath $relativePath
    $runOne = Join-Path $runRoots[0] $relativePath
    $runTwo = Join-Path $runRoots[1] $relativePath
    $result = Compare-SemanticManifest -Baseline $baseline -RunOne $runOne -RunTwo $runTwo
    foreach ($name in @("baseline_vs_run1", "baseline_vs_run2", "run1_vs_run2")) {
        $comparisonRows.Add([pscustomobject][ordered]@{
            artifact_id = "week26_run_manifest_semantic"
            path = $relativePath
            category = "manifest_semantic_non_png"
            comparison = $name
            status = if ($result.$name) { "pass" } else { "fail" }
        })
    }
    $summaryRows.Add([pscustomobject][ordered]@{
        artifact_id = "week26_run_manifest_semantic"
        path = $relativePath
        category = "manifest_semantic_non_png"
        baseline_vs_run1 = if ($result.baseline_vs_run1) { "pass" } else { "fail" }
        baseline_vs_run2 = if ($result.baseline_vs_run2) { "pass" } else { "fail" }
        run1_vs_run2 = if ($result.run1_vs_run2) { "pass" } else { "fail" }
        status = if ($result.baseline_vs_run1 -and $result.baseline_vs_run2 -and $result.run1_vs_run2) { "pass" } else { "fail" }
    })
}

$comparisonPath = Resolve-ProjectPath "results/tables/week29_clean_room_comparison.csv"
$reproducibilityPath = Resolve-ProjectPath "results/tables/week29_reproducibility_check.csv"
$inputIntegrityPath = Resolve-ProjectPath "results/tables/week29_input_integrity.csv"
$runManifestPath = Resolve-ProjectPath "results/tables/week29_run_manifest.csv"
$settingsPath = Resolve-ProjectPath "results/logs/week29/week29_reproducibility_settings.json"

$comparisonRows | Export-Csv -LiteralPath $comparisonPath -NoTypeInformation -Encoding UTF8
$summaryRows | Export-Csv -LiteralPath $reproducibilityPath -NoTypeInformation -Encoding UTF8

$inputIntegrity = foreach ($relativePath in $upstreamInputs) {
    $fullPath = Resolve-ProjectPath $relativePath
    [pscustomobject][ordered]@{
        path = $relativePath
        bytes = (Get-Item -LiteralPath $fullPath).Length
        sha256 = Get-Sha256 $fullPath
    }
}
$inputIntegrity | Export-Csv -LiteralPath $inputIntegrityPath -NoTypeInformation -Encoding UTF8

$manifestRows = [System.Collections.Generic.List[object]]::new()
foreach ($relativePath in $stages) {
    $fullPath = Resolve-ProjectPath $relativePath
    $manifestRows.Add([pscustomobject][ordered]@{
        role = "script"
        path = $relativePath
        baseline_sha256 = Get-Sha256 $fullPath
        run1_sha256 = Get-Sha256 (Join-Path $runRoots[0] $relativePath)
        run2_sha256 = Get-Sha256 (Join-Path $runRoots[1] $relativePath)
    })
}
foreach ($relativePath in $upstreamInputs) {
    $fullPath = Resolve-ProjectPath $relativePath
    $manifestRows.Add([pscustomobject][ordered]@{
        role = "input"
        path = $relativePath
        baseline_sha256 = Get-Sha256 $fullPath
        run1_sha256 = Get-Sha256 (Join-Path $runRoots[0] $relativePath)
        run2_sha256 = Get-Sha256 (Join-Path $runRoots[1] $relativePath)
    })
}
foreach ($relativePath in ($exactArtifacts + $pixelArtifacts + $manifestArtifacts)) {
    $manifestRows.Add([pscustomobject][ordered]@{
        role = "output"
        path = $relativePath
        baseline_sha256 = Get-Sha256 (Resolve-ProjectPath $relativePath)
        run1_sha256 = Get-Sha256 (Join-Path $runRoots[0] $relativePath)
        run2_sha256 = Get-Sha256 (Join-Path $runRoots[1] $relativePath)
    })
}
$manifestRows | Export-Csv -LiteralPath $runManifestPath -NoTypeInformation -Encoding UTF8

$failures = @($summaryRows | Where-Object { $_.status -ne "pass" })
$settings = [ordered]@{
    week = 29
    analysis_date = "2026-11-21"
    status = "completed_pending_human_review"
    week30_gate = "hold_until_week29_human_confirmation"
    clean_room_runs = 2
    rerun_stages = $stages
    exact_artifacts = $exactArtifacts.Count
    pixel_tolerant_pngs = $pixelArtifacts.Count
    semantic_manifests = $manifestArtifacts.Count
    comparison_rows = $comparisonRows.Count
    artifact_checks = $summaryRows.Count
    artifact_failures = $failures.Count
    pixel_fraction_limit = $pixelFractionLimit
    pixel_max_abs_limit = $pixelMaxAbsLimit
}
$settings | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $settingsPath -Encoding UTF8

if ($failures.Count -gt 0) {
    $failures | Format-Table artifact_id, path, status -AutoSize | Out-String -Width 260 | Write-Output
    throw "Week 29 reproducibility failed for $($failures.Count) artifacts."
}

Write-Output "Week 29 clean-room reproducibility passed: $($summaryRows.Count)/$($summaryRows.Count) artifacts."
Write-Output "Exact SHA256 artifacts: $($exactArtifacts.Count); pixel-equivalent PNGs: $($pixelArtifacts.Count); semantic manifests: $($manifestArtifacts.Count)."
Write-Output "Status: completed_pending_human_review"
Write-Output "Week 30 gate: hold_until_week29_human_confirmation"
