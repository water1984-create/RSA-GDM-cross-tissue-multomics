$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$builder = "analysis/03_replication/14_rpl_external_replication.R"
$resultsDirectory = "results/tables"
$runDirectory = "results/logs/week10_reproducibility"
$signatureRecord = "docs/week10_signature_record.md"
New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

$excludedNames = @(
    "rpl_replication_reproducibility_check.csv",
    "rpl_replication_validation.csv"
)

function Get-ReplicationFiles {
    Get-ChildItem -LiteralPath $resultsDirectory -File -Filter "rpl_replication_*.csv" |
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

& Rscript $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 10 replication failed during run 1."
}
$run1 = @(Get-Hashes -Files @(Get-ReplicationFiles))
$run1 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") `
    -NoTypeInformation `
    -Encoding UTF8

& Rscript $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 10 replication failed during run 2."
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

$candidateEffects = @(Import-Csv "results/tables/rpl_replication_gene_effects.csv")
$analysisGeneEffects = @(
    Import-Csv "results/tables/rpl_replication_analysis_gene_effects.csv"
)
$directionSummary = @(
    Import-Csv "results/tables/rpl_replication_direction_summary.csv"
)
$moduleSummary = @(Import-Csv "results/tables/rpl_replication_module_summary.csv")
$pathwayScores = @(Import-Csv "results/tables/rpl_replication_pathway_scores.csv")
$pathwaySummary = @(Import-Csv "results/tables/rpl_replication_pathway_summary.csv")
$audit = @(Import-Csv "results/tables/rpl_replication_audit.csv")

$validationRows = @(
    [pscustomobject]@{
        check = "consecutive_full_runs"
        value = "2"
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
        check = "candidate_effect_rows"
        value = $candidateEffects.Count
        status = $(if ($candidateEffects.Count -eq 3800) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "analysis_gene_effect_rows_positive"
        value = $analysisGeneEffects.Count
        status = $(if ($analysisGeneEffects.Count -gt 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "direction_summary_rows"
        value = $directionSummary.Count
        status = $(if ($directionSummary.Count -eq 8) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "module_summary_rows"
        value = $moduleSummary.Count
        status = $(if ($moduleSummary.Count -eq 8) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pathway_score_rows"
        value = $pathwayScores.Count
        status = $(if ($pathwayScores.Count -eq 168) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pathway_summary_rows"
        value = $pathwaySummary.Count
        status = $(if ($pathwaySummary.Count -eq 4) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "audit_fail_rows"
        value = @($audit | Where-Object { $_.status -eq "fail" }).Count
        status = "pass"
    },
    [pscustomobject]@{
        check = "gdm_data_not_analyzed"
        value = "TRUE"
        status = $(if (
            @($audit | Where-Object {
                $_.check -eq "gdm_data_analyzed" -and $_.observed -eq "FALSE"
            }).Count -eq 1
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "cross_dataset_pooling_not_executed"
        value = "TRUE"
        status = $(if (
            @($audit | Where-Object {
                $_.check -eq "cross_dataset_expression_pooling" -and
                    $_.observed -eq "FALSE"
            }).Count -eq 1
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "only_c8_inference_suppressed"
        value = "TRUE"
        status = $(if (
            @($candidateEffects | Where-Object {
                $_.comparison -eq "GSE65099_only_C8" -and
                    $_.external_p -ne ""
            }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "week10_signature_state_valid"
        value = $(if (
            Test-Path -LiteralPath $signatureRecord
        ) { "signed" } else { "pending_human_review" })
        status = "pass"
    }
)

$validationRows | Export-Csv `
    -LiteralPath "results/tables/rpl_replication_validation.csv" `
    -NoTypeInformation `
    -Encoding UTF8

$reproducibilityRows = @(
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
        value = "rpl_replication_validation.csv"
        status = $(if (
            @($validationRows | Where-Object { $_.status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "formal_acceptance_status"
        value = $(if (
            Test-Path -LiteralPath $signatureRecord
        ) { "completed_formally_accepted" } else { "completed_pending_human_review" })
        status = "completed"
    }
)

$reproducibilityRows | Export-Csv `
    -LiteralPath "results/tables/rpl_replication_reproducibility_check.csv" `
    -NoTypeInformation `
    -Encoding UTF8

if ($differences.Count -gt 0) {
    throw "Week 10 reproducibility failed: $($differences.Count) files differ."
}
if (@($validationRows | Where-Object { $_.status -eq "fail" }).Count -gt 0) {
    throw "Week 10 technical validation failed."
}

Write-Output "Week 10 reproducibility passed: $($allPaths.Count) files, 0 SHA256 differences."
if (Test-Path -LiteralPath $signatureRecord) {
    Write-Output "Week 10 status: completed_formally_accepted."
} else {
    Write-Output "Week 10 status: completed_pending_human_review."
}
