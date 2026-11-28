$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$annotationPreparation = "analysis/03_replication/18_prepare_hta20_annotation.ps1"
$week10SignatureVerifier = "analysis/03_replication/17_verify_week10_signature.R"
$builder = "analysis/03_replication/19_gdm_external_replication.R"
$resultsDirectory = "results/tables"
$runDirectory = "results/logs/week11_reproducibility"
$signatureRecord = "docs/week11_signature_record.md"
New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

$excludedNames = @(
    "gdm_external_reproducibility_check.csv",
    "gdm_external_validation.csv"
)

function Get-ReplicationFiles {
    Get-ChildItem -LiteralPath $resultsDirectory -File -Filter "gdm_external_*.csv" |
        Where-Object { $_.Name -notin $excludedNames } |
        Sort-Object FullName
}

function Get-Hashes {
    param([System.IO.FileInfo[]]$Files)

    foreach ($file in $Files) {
        $relativePath = [string](Resolve-Path -LiteralPath $file.FullName -Relative)
        $relativePath = $relativePath -replace "^\.\\", ""
        [pscustomobject]@{
            path = $relativePath -replace "\\", "/"
            bytes = $file.Length
            sha256 = (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash
        }
    }
}

function Assert-Equal {
    param(
        [string]$Name,
        $Expected,
        $Observed
    )

    if ($Expected -ne $Observed) {
        throw "$Name failed: expected $Expected, observed $Observed."
    }
}

& $annotationPreparation
if ($LASTEXITCODE -ne 0) {
    throw "Week 11 annotation preparation failed."
}

& Rscript $week10SignatureVerifier
if ($LASTEXITCODE -ne 0) {
    throw "The signed Week 10 verification chain failed."
}

& Rscript $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 11 GDM replication failed during run 1."
}
$run1 = @(Get-Hashes -Files @(Get-ReplicationFiles))
$run1 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") `
    -NoTypeInformation `
    -Encoding UTF8

& Rscript $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 11 GDM replication failed during run 2."
}
$run2 = @(Get-Hashes -Files @(Get-ReplicationFiles))
$run2 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run2.csv") `
    -NoTypeInformation `
    -Encoding UTF8

$run1Map = @{}
foreach ($row in $run1) {
    $run1Map[$row.path] = $row.sha256
}
$run2Map = @{}
foreach ($row in $run2) {
    $run2Map[$row.path] = $row.sha256
}
$allPaths = @($run1Map.Keys + $run2Map.Keys | Sort-Object -Unique)
$differences = @(
    foreach ($path in $allPaths) {
        if (
            -not $run1Map.ContainsKey($path) -or
            -not $run2Map.ContainsKey($path) -or
            $run1Map[$path] -ne $run2Map[$path]
        ) {
            $path
        }
    }
)

$annotationMapping = @(Import-Csv "results/tables/gdm_external_annotation_mapping.csv")
$geneEffects = @(Import-Csv "results/tables/gdm_external_gene_effects.csv")
$subjectEffects = @(Import-Csv "results/tables/gdm_external_subject_effects.csv")
$directionSummary = @(Import-Csv "results/tables/gdm_external_direction_summary.csv")
$wholeTranscriptome = @(
    Import-Csv "results/tables/gdm_external_whole_transcriptome_summary.csv"
)
$pathwayScores = @(Import-Csv "results/tables/gdm_external_pathway_scores.csv")
$pathwaySummary = @(Import-Csv "results/tables/gdm_external_pathway_summary.csv")
$pathwayStability = @(Import-Csv "results/tables/gdm_external_pathway_stability.csv")
$audit = @(Import-Csv "results/tables/gdm_external_audit.csv")
$runManifest = @(Import-Csv "results/tables/gdm_external_run_manifest.csv")

$auditMap = @{}
foreach ($row in $audit) {
    $auditMap[$row.check] = $row
}

$requiredAudits = @(
    "week9_signed_artifacts_verified",
    "week10_signed_artifacts_verified",
    "frozen_gdm_candidate_genes",
    "frozen_gdm_candidate_modules",
    "frozen_gdm_candidate_module_genes",
    "frozen_gdm_exploratory_pathways",
    "independent_subjects",
    "control_subjects",
    "gdm_subjects",
    "id3_primary_included",
    "id3_sensitivity_excluded",
    "hgnc_mapped_tc_features",
    "duplicateCorrelation_executed",
    "meta_analysis_executed",
    "leave_one_cohort_out_executed",
    "single_cell_analysis_executed",
    "methylation_analysis_executed",
    "mendelian_randomization_or_colocalization_executed"
)
$missingAudits = @(
    $requiredAudits | Where-Object { -not $auditMap.ContainsKey($_) }
)

$geneFdrAt10 = @(
    $wholeTranscriptome | Where-Object {
        [int]$_.fdr_lt_0.10 -gt 0
    }
).Count
$candidatePromotions = @(
    $directionSummary | Where-Object {
        $_.frozen_candidate_genes -ne "0" -or
            $_.support_call -ne "not_applicable_empty_frozen_candidate_set"
    }
).Count
$allowedPathwayCalls = @(
    "not_evaluable",
    "no_clear_external_program_support",
    "weak_or_mixed_directional_program_signal",
    "exploratory_directional_program_signal_not_stable_replication"
)
$stableReplicationClaims = @(
    $pathwaySummary | Where-Object {
        $_.support_call -notin $allowedPathwayCalls
    }
).Count
$signatureExists = Test-Path -LiteralPath $signatureRecord

$validationRows = @(
    [pscustomobject]@{
        check = "consecutive_full_runs"
        value = "2"
        status = "pass"
    },
    [pscustomobject]@{
        check = "week10_signature_chain_verified"
        value = "W10-ACC-20261116-203853"
        status = "pass"
    },
    [pscustomobject]@{
        check = "replication_files_compared"
        value = $allPaths.Count
        status = "pass"
    },
    [pscustomobject]@{
        check = "sha256_differences"
        value = $differences.Count
        status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "annotation_mapping_rows"
        value = $annotationMapping.Count
        status = $(if ($annotationMapping.Count -eq 67528) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gene_effect_rows"
        value = $geneEffects.Count
        status = $(if ($geneEffects.Count -eq 23248) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "subject_effect_rows"
        value = $subjectEffects.Count
        status = $(if ($subjectEffects.Count -eq 69744) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "frozen_candidate_genes_empty"
        value = $auditMap["frozen_gdm_candidate_genes"].observed
        status = $(if (
            $auditMap["frozen_gdm_candidate_genes"].observed -eq "0"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "frozen_candidate_modules_empty"
        value = $auditMap["frozen_gdm_candidate_modules"].observed
        status = $(if (
            $auditMap["frozen_gdm_candidate_modules"].observed -eq "0"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "frozen_gdm_pathways"
        value = $auditMap["frozen_gdm_exploratory_pathways"].observed
        status = $(if (
            $auditMap["frozen_gdm_exploratory_pathways"].observed -eq "38"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "subject_counts"
        value = "$($auditMap['control_subjects'].observed) Control / $($auditMap['gdm_subjects'].observed) GDM"
        status = $(if (
            $auditMap["control_subjects"].observed -eq "25" -and
                $auditMap["gdm_subjects"].observed -eq "30"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "id3_primary_included_and_sensitivity_excluded"
        value = "TRUE"
        status = $(if (
            $auditMap["id3_primary_included"].observed -eq "TRUE" -and
                $auditMap["id3_sensitivity_excluded"].observed -eq "TRUE"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "duplicateCorrelation_sensitivity"
        value = $auditMap["duplicateCorrelation_executed"].observed
        status = $(if (
            $auditMap["duplicateCorrelation_executed"].observed -eq "TRUE"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pathway_score_rows"
        value = $pathwayScores.Count
        status = $(if ($pathwayScores.Count -eq 114) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pathway_summary_rows"
        value = $pathwaySummary.Count
        status = $(if ($pathwaySummary.Count -eq 3) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pathway_stability_rows"
        value = $pathwayStability.Count
        status = $(if ($pathwayStability.Count -eq 38) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "audit_rows_complete"
        value = $audit.Count
        status = $(if (
            $audit.Count -eq 30 -and $missingAudits.Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "audit_fail_rows"
        value = @($audit | Where-Object { $_.status -eq "fail" }).Count
        status = $(if (
            @($audit | Where-Object { $_.status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "run_manifest_entries"
        value = $runManifest.Count
        status = $(if ($runManifest.Count -ge 40) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "no_candidate_promotion"
        value = $candidatePromotions
        status = $(if ($candidatePromotions -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "no_stable_replication_claim"
        value = $stableReplicationClaims
        status = $(if ($stableReplicationClaims -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gene_level_fdr_lt_0_10_models"
        value = $geneFdrAt10
        status = "recorded"
    },
    [pscustomobject]@{
        check = "formal_acceptance_status"
        value = $(if ($signatureExists) {
            "completed_formally_accepted"
        } else {
            "completed_pending_human_review"
        })
        status = "pass"
    }
)

$validationRows | Export-Csv `
    -LiteralPath "results/tables/gdm_external_validation.csv" `
    -NoTypeInformation `
    -Encoding UTF8

$validationFailures = @(
    $validationRows | Where-Object { $_.status -eq "fail" }
)
$reproducibilityRows = @(
    [pscustomobject]@{
        check = "annotation_preparation"
        value = $annotationPreparation
        status = "completed"
    },
    [pscustomobject]@{
        check = "builder_script"
        value = $builder
        status = "completed"
    },
    [pscustomobject]@{
        check = "consecutive_full_runs"
        value = "2"
        status = "completed"
    },
    [pscustomobject]@{
        check = "files_compared"
        value = $allPaths.Count
        status = "completed"
    },
    [pscustomobject]@{
        check = "sha256_differences"
        value = $differences.Count
        status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "technical_validation"
        value = "gdm_external_validation.csv"
        status = $(if ($validationFailures.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "formal_acceptance_status"
        value = $(if ($signatureExists) {
            "completed_formally_accepted"
        } else {
            "completed_pending_human_review"
        })
        status = "completed"
    }
)

$reproducibilityRows | Export-Csv `
    -LiteralPath "results/tables/gdm_external_reproducibility_check.csv" `
    -NoTypeInformation `
    -Encoding UTF8

if ($differences.Count -gt 0) {
    throw "Week 11 reproducibility failed: $($differences.Count) files differ."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 11 technical validation failed: $($validationFailures.check -join ', ')"
}

Write-Output "Week 11 reproducibility passed: $($allPaths.Count) files, 0 SHA256 differences."
if ($signatureExists) {
    Write-Output "Week 11 status: completed_formally_accepted."
} else {
    Write-Output "Week 11 status: completed_pending_human_review."
}
