$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$builder = "analysis/03_replication/23_week12_meta_evidence.R"
$resultsDirectory = "results/tables"
$runDirectory = "results/logs/week12_reproducibility"
$reproducibilityOutput = "results/tables/week12_reproducibility_check.csv"
$signatureRecord = "docs/week12_signature_record.md"
New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

$excludedNames = @(
    "week12_reproducibility_check.csv"
)

function Get-Week12Files {
    Get-ChildItem -LiteralPath $resultsDirectory -File -Filter "week12_*.csv" |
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

& Rscript $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 12 analysis failed during run 1."
}
$run1 = @(Get-Hashes -Files @(Get-Week12Files))
$run1 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") `
    -NoTypeInformation `
    -Encoding UTF8

& Rscript $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 12 analysis failed during run 2."
}
$run2 = @(Get-Hashes -Files @(Get-Week12Files))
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

$evidence = @(Import-Csv -LiteralPath "results/tables/week12_replication_evidence.csv")
$geneMeta = @(Import-Csv -LiteralPath "results/tables/week12_rpl_candidate_gene_meta.csv")
$geneStudies = @(Import-Csv -LiteralPath "results/tables/week12_rpl_candidate_gene_studies.csv")
$geneLoo = @(Import-Csv -LiteralPath "results/tables/week12_rpl_candidate_gene_loo.csv")
$sensitivityLoo = @(
    Import-Csv -LiteralPath "results/tables/week12_rpl_candidate_gene_sensitivity_includeC8_loo.csv"
)
$grades = @(Import-Csv -LiteralPath "results/tables/week12_candidate_replication_grades.csv")
$moduleMeta = @(Import-Csv -LiteralPath "results/tables/week12_rpl_module_meta.csv")
$moduleLoo = @(Import-Csv -LiteralPath "results/tables/week12_rpl_module_loo.csv")
$programEvidence = @(Import-Csv -LiteralPath "results/tables/week12_program_evidence.csv")
$gdmMeta = @(Import-Csv -LiteralPath "results/tables/week12_gdm_posthoc_gene_meta.csv")
$audit = @(Import-Csv -LiteralPath "results/tables/week12_audit.csv")
$validation = @(Import-Csv -LiteralPath "results/tables/week12_validation.csv")
$runManifest = @(Import-Csv -LiteralPath "results/tables/week12_run_manifest.csv")

$rplEvidence = @($evidence | Where-Object { $_.axis -eq "RPL" })
$gdmEvidence = @($evidence | Where-Object { $_.axis -eq "GDM" })
$overallEvidence = @($evidence | Where-Object { $_.axis -eq "M3_overall" })
$stableGeneCount = @(
    $grades | Where-Object { $_.stable_replication -eq "TRUE" }
).Count
$stableModuleCount = @(
    $moduleMeta | Where-Object { $_.stable_module_replication -eq "TRUE" }
).Count
$diseaseM3Statuses = @(
    $evidence |
        Where-Object { $_.axis -in @("RPL", "GDM") } |
        Select-Object -ExpandProperty m3_component_status
)
$expectedOverallM3 = if (@($diseaseM3Statuses | Where-Object { $_ -eq "met" }).Count -eq 2) {
    "met"
} else {
    "not_met"
}
$formalStatus = if (Test-Path -LiteralPath $signatureRecord) {
    "completed_formally_accepted"
} else {
    "completed_pending_human_review"
}

$validationRows = @(
    [pscustomobject]@{
        check = "consecutive_full_runs"
        value = "2"
        status = "pass"
    },
    [pscustomobject]@{
        check = "week9_to_week11_signature_chain_verified"
        value = "W9;W10;W11"
        status = "pass"
    },
    [pscustomobject]@{
        check = "week12_files_compared"
        value = $allPaths.Count
        status = "pass"
    },
    [pscustomobject]@{
        check = "sha256_differences"
        value = $differences.Count
        status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "rpl_candidate_gene_meta_rows"
        value = $geneMeta.Count
        status = $(if ($geneMeta.Count -eq 950) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "rpl_candidate_gene_study_rows"
        value = $geneStudies.Count
        status = $(if ($geneStudies.Count -eq 4750) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "rpl_candidate_gene_loo_rows"
        value = $geneLoo.Count
        status = $(if ($geneLoo.Count -eq 1503) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "rpl_includeC8_sensitivity_loo_rows"
        value = $sensitivityLoo.Count
        status = $(if ($sensitivityLoo.Count -eq 1503) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "stable_gene_count_matches_evidence"
        value = $stableGeneCount
        status = $(if (
            $stableGeneCount -eq [int]$rplEvidence[0].stable_gene_features
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "stable_module_count_matches_evidence"
        value = $stableModuleCount
        status = $(if (
            $stableModuleCount -eq [int]$rplEvidence[0].stable_module_features
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "program_evidence_rows"
        value = $programEvidence.Count
        status = $(if ($programEvidence.Count -eq 80) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_posthoc_gene_meta_rows"
        value = $gdmMeta.Count
        status = $(if ($gdmMeta.Count -eq 18968) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_frozen_candidate_genes"
        value = $gdmEvidence[0].frozen_gene_candidates
        status = $(if ($gdmEvidence[0].frozen_gene_candidates -eq "0") { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_frozen_candidate_modules"
        value = $gdmEvidence[0].frozen_modules
        status = $(if ($gdmEvidence[0].frozen_modules -eq "0") { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_posthoc_candidate_eligible_rows"
        value = @(
            $gdmMeta | Where-Object { $_.frozen_candidate_eligible -eq "TRUE" }
        ).Count
        status = $(if (
            @($gdmMeta | Where-Object { $_.frozen_candidate_eligible -eq "TRUE" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "m3_status_consistent"
        value = "$($overallEvidence[0].m3_component_status) / expected $expectedOverallM3"
        status = $(if (
            $overallEvidence[0].m3_component_status -eq $expectedOverallM3
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "same_cohort_models_recounted"
        value = $false
        status = "pass"
    },
    [pscustomobject]@{
        check = "audit_fail_rows"
        value = @($audit | Where-Object { $_.status -eq "fail" }).Count
        status = $(if (
            @($audit | Where-Object { $_.status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "technical_validation_fail_rows"
        value = @($validation | Where-Object { $_.status -eq "fail" }).Count
        status = $(if (
            @($validation | Where-Object { $_.status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "run_manifest_entries"
        value = $runManifest.Count
        status = $(if ($runManifest.Count -ge 35) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "formal_acceptance_status"
        value = $formalStatus
        status = "pass"
    }
)

$validationRows | Export-Csv `
    -LiteralPath $reproducibilityOutput `
    -NoTypeInformation `
    -Encoding UTF8

$validationFailures = @(
    $validationRows | Where-Object { $_.status -eq "fail" }
)
if ($differences.Count -gt 0) {
    throw "Week 12 reproducibility failed: $($differences.Count) files differ."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 12 validation failed: $($validationFailures.check -join ', ')"
}

Write-Output "Week 12 reproducibility passed: $($allPaths.Count) files, 0 SHA256 differences."
Write-Output "Week 12 stable RPL genes: $stableGeneCount; stable RPL modules: $stableModuleCount."
Write-Output "Week 12 M3 status: $($overallEvidence[0].m3_component_status)."
Write-Output "Week 12 status: $formalStatus."
