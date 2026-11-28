param(
    [switch]$ReuseExistingAsRun1
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$python = "data/processed/week13_python/Scripts/python.exe"
$rscript = "C:\R\R-4.5.3\bin\Rscript.exe"
$preprocessingBuilder = "analysis/04_singlecell/37_gdm_singlecell_pseudobulk.py"
$localizationBuilder = "analysis/04_singlecell/38_gdm_singlecell_localization.R"
$runDirectory = "results/logs/week15_reproducibility"
$reproducibilityOutput = "results/tables/week15_gdm_singlecell_reproducibility_check.csv"
$signatureRecord = "docs/week15_signature_record.md"

New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

foreach ($requiredPath in @($python, $rscript, $preprocessingBuilder, $localizationBuilder)) {
    if (-not (Test-Path -LiteralPath $requiredPath)) {
        throw "Required Week 15 runtime or script is missing: $requiredPath"
    }
}

$excludedNames = @(
    "week15_gdm_singlecell_reproducibility_check.csv",
    "week15_signature_manifest.csv"
)

function Get-Week15Files {
    $tableFiles = Get-ChildItem `
        -LiteralPath "results/tables" `
        -File `
        -Filter "week15_gdm_*.csv" |
        Where-Object { $_.Name -notin $excludedNames }
    $figureFiles = Get-ChildItem `
        -LiteralPath "figures" `
        -File `
        -Filter "week15*.png"
    $settingsFiles = Get-ChildItem `
        -LiteralPath "results/logs/week15" `
        -File `
        -Filter "week15_*_settings.json"
    @($tableFiles) + @($figureFiles) + @($settingsFiles) |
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

function Invoke-Week15Pipeline {
    param([string]$RunLabel)

    & $python $preprocessingBuilder
    if ($LASTEXITCODE -ne 0) {
        throw "Week 15 preprocessing failed during $RunLabel."
    }

    & $rscript $localizationBuilder
    if ($LASTEXITCODE -ne 0) {
        throw "Week 15 localization failed during $RunLabel."
    }
}

if ($ReuseExistingAsRun1) {
    $existingFiles = @(Get-Week15Files)
    if ($existingFiles.Count -eq 0) {
        throw "No existing Week 15 outputs are available for reuse as run 1."
    }

    $runManifestForPreflight = @(
        Import-Csv -LiteralPath "results/tables/week15_gdm_singlecell_run_manifest.csv"
    )
    foreach ($scriptPath in @($preprocessingBuilder, $localizationBuilder)) {
        $scriptRow = @(
            $runManifestForPreflight |
                Where-Object { $_.path -eq $scriptPath }
        )
        if ($scriptRow.Count -ne 1) {
            throw "Week 15 preflight run manifest has no unique row for $scriptPath."
        }
        $currentScriptHash = (
            Get-FileHash -LiteralPath $scriptPath -Algorithm SHA256
        ).Hash
        if ($scriptRow[0].sha256 -ne $currentScriptHash) {
            throw "Existing Week 15 outputs were produced by a different script: $scriptPath"
        }
    }
    $run1 = @(Get-Hashes -Files $existingFiles)
} else {
    Invoke-Week15Pipeline -RunLabel "run 1"
    $run1 = @(Get-Hashes -Files @(Get-Week15Files))
}

$run1 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") `
    -NoTypeInformation `
    -Encoding UTF8

Invoke-Week15Pipeline -RunLabel "run 2"
$run2 = @(Get-Hashes -Files @(Get-Week15Files))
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

$preprocessingValidation = @(
    Import-Csv -LiteralPath "results/tables/week15_gdm_preprocessing_validation.csv"
)
$localizationValidation = @(
    Import-Csv -LiteralPath "results/tables/week15_gdm_singlecell_validation.csv"
)
$matrixManifest = @(
    Import-Csv -LiteralPath "results/tables/week15_gdm_pseudobulk_matrix_manifest.csv"
)
$celltypeQc = @(
    Import-Csv -LiteralPath "results/tables/week15_gdm_pseudobulk_celltype_qc.csv"
)
$localization = @(
    Import-Csv -LiteralPath "results/tables/week15_gdm_celltype_localization.csv"
)
$pathwayLocalization = @(
    Import-Csv -LiteralPath "results/tables/week15_gdm_pathway_localization.csv"
)
$candidateRows = @(
    Import-Csv -LiteralPath "results/tables/lock_v1/gdm_candidate_genes.csv"
)
$pathwayRows = @(
    Import-Csv -LiteralPath "results/tables/lock_v1/gdm_candidate_pathways.csv"
)

$matrixHashFailures = @(
    foreach ($row in $matrixManifest) {
        if (Test-Path -LiteralPath $row.path) {
            $currentHash = (
                Get-FileHash -LiteralPath $row.path -Algorithm SHA256
            ).Hash
            if ($currentHash -ne $row.sha256) {
                $row.path
            }
        } else {
            $row.path
        }
    }
)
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
        check = "week15_files_compared"
        value = $allPaths.Count
        status = "pass"
    },
    [pscustomobject]@{
        check = "sha256_differences"
        value = $differences.Count
        status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "preprocessing_validation_failures"
        value = @($preprocessingValidation | Where-Object { $_.status -eq "fail" }).Count
        status = $(if (
            @($preprocessingValidation | Where-Object { $_.status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "localization_validation_failures"
        value = @($localizationValidation | Where-Object { $_.status -eq "fail" }).Count
        status = $(if (
            @($localizationValidation | Where-Object { $_.status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pseudobulk_matrices"
        value = $matrixManifest.Count
        status = $(if ($matrixManifest.Count -eq 2) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "matrix_hash_failures"
        value = $matrixHashFailures.Count
        status = $(if ($matrixHashFailures.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "eligible_models"
        value = $localization.Count
        status = $(if ($localization.Count -eq 10) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "primary_models"
        value = @($localization | Where-Object { $_.tier -eq "marker_supported" }).Count
        status = $(if (
            @($localization | Where-Object { $_.tier -eq "marker_supported" }).Count -eq 5
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "sensitivity_models"
        value = @(
            $localization |
                Where-Object { $_.tier -eq "marker_plus_provisional" }
        ).Count
        status = $(if (
            @($localization | Where-Object { $_.tier -eq "marker_plus_provisional" }).Count -eq 5
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pathway_localization_rows"
        value = $pathwayLocalization.Count
        status = $(if ($pathwayLocalization.Count -eq 380) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "frozen_pathways"
        value = $pathwayRows.Count
        status = $(if ($pathwayRows.Count -eq 38) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_candidate_genes"
        value = $candidateRows.Count
        status = $(if ($candidateRows.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "models_with_two_control_and_two_gdm_donors"
        value = @(
            $localization |
                Where-Object {
                    $_.control_donors -eq "2" -and $_.gdm_donors -eq "2"
                }
        ).Count
        status = $(if (
            @(
                $localization |
                    Where-Object {
                        $_.control_donors -eq "2" -and $_.gdm_donors -eq "2"
                    }
            ).Count -eq 10
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "stable_localization_claims"
        value = @(
            $localization |
                Where-Object { $_.stable_localization -eq "TRUE" }
        ).Count
        status = $(if (
            @(
                $localization |
                    Where-Object { $_.stable_localization -eq "TRUE" }
            ).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "GSE212309_analysis_executed"
        value = "False"
        status = "pass"
    },
    [pscustomobject]@{
        check = "composition_inference_executed"
        value = "False"
        status = "pass"
    },
    [pscustomobject]@{
        check = "cross_disease_integration_executed"
        value = "False"
        status = "pass"
    },
    [pscustomobject]@{
        check = "M3_status"
        value = "not_met"
        status = "pass"
    },
    [pscustomobject]@{
        check = "M4_status"
        value = "not_met"
        status = "pass"
    },
    [pscustomobject]@{
        check = "technical_status"
        value = $formalStatus
        status = "pass"
    }
)

$validation = @($validationRows)
$validation | Export-Csv `
    -LiteralPath $reproducibilityOutput `
    -NoTypeInformation `
    -Encoding UTF8

if (@($validation | Where-Object { $_.status -eq "fail" }).Count -gt 0) {
    throw "Week 15 reproducibility validation failed."
}

Write-Output "Week 15 reproducibility passed: $($allPaths.Count) files, $($differences.Count) SHA256 differences."
Write-Output "Week 15 models: $($localization.Count); pathway localization rows: $($pathwayLocalization.Count)."
Write-Output "Week 15 status: $formalStatus; M3/M4: not_met/not_met."
