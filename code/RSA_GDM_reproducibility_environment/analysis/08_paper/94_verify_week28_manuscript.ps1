[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

function Resolve-ProjectPath {
    param([Parameter(Mandatory = $true)][string]$Path)
    return [System.IO.Path]::GetFullPath((Join-Path $script:ProjectRoot $Path))
}

function Get-Sha256 {
    param([Parameter(Mandatory = $true)][string]$Path)
    return (Get-FileHash -LiteralPath $Path -Algorithm SHA256).Hash.ToUpperInvariant()
}

function Read-Utf8 {
    param([Parameter(Mandatory = $true)][string]$Path)
    return Get-Content -LiteralPath $Path -Raw -Encoding UTF8
}

function Add-Check {
    param(
        [Parameter(Mandatory = $true)][string]$Check,
        [Parameter(Mandatory = $true)]$Expected,
        [Parameter(Mandatory = $true)]$Observed,
        [Parameter(Mandatory = $true)][string]$Category
    )
    $expectedText = if ($null -eq $Expected) { "" } else { [string]$Expected }
    $observedText = if ($null -eq $Observed) { "" } else { [string]$Observed }
    $status = if ($expectedText -ceq $observedText) { "pass" } else { "fail" }
    $script:Checks.Add([pscustomobject][ordered]@{
        check_id = "W28-CHK-{0:D2}" -f ($script:Checks.Count + 1)
        category = $Category
        check = $Check
        expected = $expectedText
        observed = $observedText
        status = $status
    })
}

function Test-SignedArtifact {
    param(
        [Parameter(Mandatory = $true)][string]$ManifestPath,
        [Parameter(Mandatory = $true)][string]$ArtifactPath
    )
    $manifestFull = Resolve-ProjectPath $ManifestPath
    $artifactFull = Resolve-ProjectPath $ArtifactPath
    if (-not (Test-Path -LiteralPath $manifestFull)) {
        return $false
    }
    if (-not (Test-Path -LiteralPath $artifactFull)) {
        return $false
    }
    $rows = Import-Csv -LiteralPath $manifestFull
    $normalizedArtifact = $ArtifactPath.Replace("\", "/")
    $match = $rows | Where-Object {
        ([string]$_.path).Replace("\", "/") -eq $normalizedArtifact
    } | Select-Object -First 1
    if ($null -eq $match) {
        return $false
    }
    return (Get-Sha256 $artifactFull) -eq ([string]$match.sha256).ToUpperInvariant()
}

$script:ProjectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$script:Checks = [System.Collections.Generic.List[object]]::new()

$requiredPaths = @(
    "docs/week28_analysis_plan.md",
    "manuscript/week28_manuscript_v0.1.md",
    "manuscript/week28_material_inventory.md",
    "manuscript/week28_supplementary_index.md",
    "manuscript/week28_claim_evidence_map.csv",
    "manuscript/week28_reference_placeholders.csv",
    "manuscript/week28_figure_index.csv",
    "results/tables/main_evidence_table.csv",
    "results/tables/week12_replication_evidence.csv",
    "results/tables/week12_candidate_replication_grades.csv",
    "results/tables/week19_multimodal_evidence_matrix.csv",
    "results/tables/week21_program_permutation_results.csv",
    "results/tables/week22_feasibility_decision.csv",
    "results/tables/week24_coloc_primary.csv",
    "results/tables/week24_coloc_prior_sensitivity.csv",
    "results/tables/week25_evidence_matrix.csv",
    "results/tables/week25_claim_boundary_matrix.csv",
    "results/tables/week25_publication_readiness.csv"
)

foreach ($relativePath in $requiredPaths) {
    $fullPath = Resolve-ProjectPath $relativePath
    $exists = (Test-Path -LiteralPath $fullPath -PathType Leaf)
    $nonEmpty = $exists -and ((Get-Item -LiteralPath $fullPath).Length -gt 0)
    Add-Check "required_file_$($relativePath.Replace('/','_').Replace('.','_'))" "True" ([string]$nonEmpty) "required_file"
}

$manuscriptPath = Resolve-ProjectPath "manuscript/week28_manuscript_v0.1.md"
$manuscript = Read-Utf8 $manuscriptPath
$outlinePath = Resolve-ProjectPath "docs/week25_manuscript_outline.md"
$outline = Read-Utf8 $outlinePath

$expectedTitle = "Evidence-graded cross-tissue multi-omics analysis of recurrent pregnancy loss and gestational diabetes reveals parallel rather than shared molecular programs"
$observedTitle = (($manuscript -split "`r?`n")[0]).TrimStart("#").Trim()
Add-Check "manuscript_title_matches_accepted_outline" $expectedTitle $observedTitle "structure"

foreach ($heading in @(
    "## Abstract",
    "## Introduction",
    "## Methods",
    "## Results",
    "## Discussion",
    "## Limitations",
    "## Conclusion",
    "## Data Availability",
    "## Code Availability",
    "## Ethics Statement",
    "## Figure Legends"
)) {
    Add-Check "manuscript_contains_$($heading.Replace(' ','_').Replace('#','').ToLowerInvariant())" "True" ([string]$manuscript.Contains($heading)) "structure"
}

$abstractMatch = [regex]::Match($manuscript, "(?s)## Abstract\s*(.*?)\s*## Introduction")
$abstractText = if ($abstractMatch.Success) { $abstractMatch.Groups[1].Value } else { "" }
$abstractPlain = $abstractText -replace "\*\*", "" -replace "\s+", " "
$abstractWordCount = if ($abstractPlain.Trim().Length -gt 0) { ($abstractPlain.Trim() -split "\s+").Count } else { 0 }
Add-Check "abstract_word_count_between_250_and_450" "True" ([string]($abstractWordCount -ge 250 -and $abstractWordCount -le 450)) "structure"

$requiredBoundaryStrings = @(
    'M3 remained `not_met`',
    'left M4 `not_met`',
    'M6 was therefore `not_met_no_robust_colocalization`',
    '`shared_axis_status = not_established`',
    'parallel tissue programs'
)
foreach ($text in $requiredBoundaryStrings) {
    Add-Check "manuscript_boundary_$($requiredBoundaryStrings.IndexOf($text) + 1)" "True" ([string]$manuscript.Contains($text)) "boundary"
}
Add-Check "m5_status_in_manuscript" "True" ([string]$manuscript.Contains("not_met_no_program_passed_permutation_and_FDR")) "boundary"
Add-Check "causal_claim_in_manuscript" "True" ([string]$manuscript.Contains("causal mechanism")) "boundary"
Add-Check "no_accepted_signature_status_in_manuscript" "False" ([string]$manuscript.Contains("SIGNED_AND_ACCEPTED")) "governance"

$requiredValues = @(
    "950",
    "80 strict-core",
    "9/46",
    "19.6%",
    "38,109",
    "0.6983111",
    "42 exploratory programs",
    "1,092",
    "67 genes",
    "21 exploratory",
    "10 exploratory",
    "268/481",
    "55.7%",
    "P=0.0137",
    "0.629637",
    "three independent",
    "minimum of five",
    "45 colocalization-evaluable",
    "0.047776",
    "0.334104"
)
foreach ($value in $requiredValues) {
    Add-Check "frozen_value_$($requiredValues.IndexOf($value) + 1)" "True" ([string]$manuscript.Contains($value)) "frozen_value"
}

$doiPattern = "10\.[0-9]{4,9}/[^\s\)\]]+"
Add-Check "manuscript_contains_no_unverified_doi" "False" ([string]($manuscript -match $doiPattern)) "reference"

$referenceCsvPath = Resolve-ProjectPath "manuscript/week28_reference_placeholders.csv"
$references = @(Import-Csv -LiteralPath $referenceCsvPath)
Add-Check "reference_placeholder_rows_at_least_18" "True" ([string]($references.Count -ge 18)) "reference"
Add-Check "all_reference_rows_unresolved" "True" ([string]((@($references | Where-Object { $_.status -ne "placeholder_unresolved" }).Count -eq 0))) "reference"
Add-Check "all_references_disallow_doi" "True" ([string]((@($references | Where-Object { $_.doi_allowed_before_verification -ne "FALSE" }).Count -eq 0))) "reference"

$claimMapPath = Resolve-ProjectPath "manuscript/week28_claim_evidence_map.csv"
$claimMap = @(Import-Csv -LiteralPath $claimMapPath)
Add-Check "claim_map_rows_at_least_25" "True" ([string]($claimMap.Count -ge 25)) "claim_map"
Add-Check "claim_map_has_allowed_claims" "True" ([string]((@($claimMap | Where-Object { $_.claim_status -eq "allowed" }).Count -gt 0))) "claim_map"
Add-Check "claim_map_has_conditional_claims" "True" ([string]((@($claimMap | Where-Object { $_.claim_status -eq "conditional" }).Count -gt 0))) "claim_map"
Add-Check "claim_map_has_prohibited_claims" "True" ([string]((@($claimMap | Where-Object { $_.claim_status -eq "prohibited" }).Count -gt 0))) "claim_map"
Add-Check "claim_map_has_critical_reviews" "True" ([string]((@($claimMap | Where-Object { $_.review_risk -eq "critical" }).Count -gt 0))) "claim_map"

$missingSourcePaths = [System.Collections.Generic.List[string]]::new()
foreach ($claim in $claimMap) {
    foreach ($sourcePath in ([string]$claim.source_tables -split ";")) {
        if (-not [string]::IsNullOrWhiteSpace($sourcePath) -and -not (Test-Path -LiteralPath (Resolve-ProjectPath $sourcePath.Trim()))) {
            $missingSourcePaths.Add($sourcePath.Trim())
        }
    }
}
Add-Check "claim_map_source_tables_exist" "0" ([string]$missingSourcePaths.Count) "claim_map"

$figureIndexPath = Resolve-ProjectPath "manuscript/week28_figure_index.csv"
$figureIndex = @(Import-Csv -LiteralPath $figureIndexPath)
Add-Check "figure_index_rows" "9" ([string]$figureIndex.Count) "figures"
Add-Check "figure_index_main_count" "6" ([string]((@($figureIndex | Where-Object { $_.placement -eq "main" }).Count))) "figures"
Add-Check "figure_index_supplement_count" "3" ([string]((@($figureIndex | Where-Object { $_.placement -eq "supplement" }).Count))) "figures"
$missingFigurePaths = @($figureIndex | Where-Object { -not (Test-Path -LiteralPath (Resolve-ProjectPath $_.path) -PathType Leaf) })
Add-Check "figure_index_files_exist" "0" ([string]$missingFigurePaths.Count) "figures"

$signedArtifacts = @(
    @{ manifest = "results/tables/week26_signature_manifest.csv"; path = "figures/week26_fig1_study_design.png" },
    @{ manifest = "results/tables/week26_signature_manifest.csv"; path = "figures/week26_fig2_rpl_discovery.png" },
    @{ manifest = "results/tables/week26_signature_manifest.csv"; path = "figures/week26_fig3_rpl_external_replication.png" },
    @{ manifest = "results/tables/week27_signature_manifest.csv"; path = "figures/week27_fig4_gdm_discovery.png" },
    @{ manifest = "results/tables/week27_signature_manifest.csv"; path = "figures/week27_fig5_cell_epigenetic_context.png" },
    @{ manifest = "results/tables/week27_signature_manifest.csv"; path = "figures/week27_fig6_parallel_programs.png" },
    @{ manifest = "results/tables/week27_signature_manifest.csv"; path = "figures/week27_fig6d_claim_boundary_supplement.png" },
    @{ manifest = "results/tables/week22_signature_manifest.csv"; path = "figures/week22_mr_data_audit.png" },
    @{ manifest = "results/tables/week24_signature_manifest.csv"; path = "figures/week24_coloc_m6_audit.png" }
)
$signedFigurePass = 0
foreach ($item in $signedArtifacts) {
    if (Test-SignedArtifact -ManifestPath $item.manifest -ArtifactPath $item.path) {
        $signedFigurePass++
    }
}
Add-Check "signed_figure_hashes_unchanged" "9" ([string]$signedFigurePass) "figures"

$prohibitedPatterns = @(
    "shared causal mechanism",
    "shared regulatory program",
    "shared molecular axis",
    "shared causal variant",
    "common therapeutic target",
    "validated biomarker",
    "validated drug target",
    "established cell-type mechanism",
    "stable expression-methylation coupling",
    "epigenetic mediation",
    "GDM causes RPL"
)
$negationPattern = "(?i)\b(not|no|rather than|do not|does not|did not|cannot|without|never|not established|not met|insufficient|absence)\b"
$unsupportedLines = [System.Collections.Generic.List[string]]::new()
foreach ($line in ($manuscript -split "`r?`n")) {
    foreach ($pattern in $prohibitedPatterns) {
        if ($line -match [regex]::Escape($pattern) -and $line -notmatch $negationPattern) {
            $unsupportedLines.Add($line.Trim())
            break
        }
    }
}
Add-Check "unsupported_claim_lines" "0" ([string]$unsupportedLines.Count) "claim_boundary"

Add-Check "week28_status_identifier" "True" ([string]$manuscript.Contains("completed_pending_human_review")) "governance"
Add-Check "week28_signature_absent" "False" ([string](Test-Path -LiteralPath (Resolve-ProjectPath "docs/week28_signature_record.md"))) "governance"
$week29Files = @(Get-ChildItem -LiteralPath (Resolve-ProjectPath "docs") -Filter "week29_*" -File -ErrorAction SilentlyContinue)
Add-Check "week29_records_absent" "0" ([string]$week29Files.Count) "governance"

$settings = [ordered]@{
    week = 28
    analysis_date = "2026-11-21"
    status = "completed_pending_human_review"
    signature_status = "not_created_pending_human_confirmation"
    week29_gate = "hold_until_week28_human_confirmation"
    manuscript_version = "v0.1"
    title = $expectedTitle
    m3_status = "not_met"
    m4_status = "not_met"
    m5_status = "not_met_no_program_passed_permutation_and_FDR"
    m6_status = "not_met_no_robust_colocalization"
    causal_claim = "not_established"
    shared_axis_status = "not_established"
    paper_program_language = "parallel_tissue_programs"
    evidence_ceiling = "evidence_graded_descriptive_cross_tissue_study_not_mechanistic_discovery"
    manuscript_sections = "Background;Methods;Results;Discussion;Limitations;Conclusion;Availability;Ethics"
    claim_map_rows = $claimMap.Count
    reference_placeholder_rows = $references.Count
    main_figures = 6
    supplementary_figures = 3
}
$settingsPath = Resolve-ProjectPath "results/logs/week28/week28_manuscript_settings.json"
$settings | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath $settingsPath -Encoding UTF8

$inputPaths = @(
    "docs/week25_manuscript_outline.md",
    "results/tables/main_evidence_table.csv",
    "results/tables/lock_v1/rpl_candidate_genes.csv",
    "results/tables/lock_v1/gdm_candidate_genes.csv",
    "results/tables/rpl_de_summary.csv",
    "results/tables/gdm_de_results.csv",
    "results/tables/week12_replication_evidence.csv",
    "results/tables/week12_candidate_replication_grades.csv",
    "results/tables/week19_multimodal_evidence_matrix.csv",
    "results/tables/week21_program_permutation_results.csv",
    "results/tables/week22_feasibility_decision.csv",
    "results/tables/week24_coloc_primary.csv",
    "results/tables/week24_coloc_prior_sensitivity.csv",
    "results/tables/week24_coloc_window_sensitivity.csv",
    "results/tables/week24_coloc_mhc_sensitivity.csv",
    "results/tables/week25_evidence_matrix.csv",
    "results/tables/week25_claim_boundary_matrix.csv",
    "results/tables/week26_signature_manifest.csv",
    "results/tables/week27_signature_manifest.csv",
    "manuscript/week28_manuscript_v0.1.md",
    "manuscript/week28_material_inventory.md",
    "manuscript/week28_supplementary_index.md",
    "manuscript/week28_claim_evidence_map.csv",
    "manuscript/week28_reference_placeholders.csv",
    "manuscript/week28_figure_index.csv"
)
$inputIntegrity = foreach ($relativePath in $inputPaths) {
    $fullPath = Resolve-ProjectPath $relativePath
    [pscustomobject][ordered]@{
        path = $relativePath.Replace("\", "/")
        bytes = (Get-Item -LiteralPath $fullPath).Length
        sha256 = Get-Sha256 $fullPath
        status = "pass"
    }
}
$inputIntegrityPath = Resolve-ProjectPath "results/tables/week28_input_integrity.csv"
$inputIntegrity | Export-Csv -LiteralPath $inputIntegrityPath -NoTypeInformation -Encoding UTF8

$validationPath = Resolve-ProjectPath "results/tables/week28_validation.csv"
$script:Checks | Export-Csv -LiteralPath $validationPath -NoTypeInformation -Encoding UTF8

$manifestPaths = @("analysis/08_paper/94_verify_week28_manuscript.ps1") + $inputPaths + @(
    "results/tables/week28_input_integrity.csv",
    "results/tables/week28_validation.csv",
    "results/logs/week28/week28_manuscript_settings.json"
)
$manifestPaths = $manifestPaths | Select-Object -Unique
$runManifest = foreach ($relativePath in $manifestPaths) {
    $fullPath = Resolve-ProjectPath $relativePath
    [pscustomobject][ordered]@{
        path = $relativePath.Replace("\", "/")
        bytes = (Get-Item -LiteralPath $fullPath).Length
        sha256 = Get-Sha256 $fullPath
    }
}
$runManifestPath = Resolve-ProjectPath "results/tables/week28_run_manifest.csv"
$runManifest | Export-Csv -LiteralPath $runManifestPath -NoTypeInformation -Encoding UTF8

$failures = @($script:Checks | Where-Object { $_.status -ne "pass" })
if ($failures.Count -gt 0) {
    $failures | Format-Table check_id, check, expected, observed, status -AutoSize | Out-String -Width 260 | Write-Output
    throw "Week 28 manuscript validation failed with $($failures.Count) failure(s)."
}

Write-Output "Week 28 manuscript validation passed: $($script:Checks.Count)/$($script:Checks.Count)"
Write-Output "Abstract words: $abstractWordCount"
Write-Output "Claim-map rows: $($claimMap.Count)"
Write-Output "Reference placeholders: $($references.Count)"
Write-Output "Signed figure hashes: $signedFigurePass/$($signedArtifacts.Count)"
Write-Output "Status: completed_pending_human_review"
Write-Output "Week 29 gate: hold_until_week28_human_confirmation"
