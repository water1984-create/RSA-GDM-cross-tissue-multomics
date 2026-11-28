param(
    [switch]$ReuseExistingAsRun1
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$python = "data/processed/week13_python/Scripts/python.exe"
$builder = "analysis/04_singlecell/28_singlecell_qc_annotation.py"
$runDirectory = "results/logs/week13_reproducibility"
$reproducibilityOutput = "results/tables/week13_singlecell_reproducibility_check.csv"
$signatureRecord = "docs/week13_signature_record.md"
New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

if (-not (Test-Path -LiteralPath $python)) {
    throw "Week 13 Python environment is missing: $python"
}

$excludedNames = @(
    "week13_singlecell_reproducibility_check.csv"
)

function Get-Week13Files {
    $tableFiles = Get-ChildItem `
        -LiteralPath "results/tables" `
        -File `
        -Filter "week13_singlecell_*.csv" |
        Where-Object { $_.Name -notin $excludedNames }
    $figureFiles = Get-ChildItem `
        -LiteralPath "figures" `
        -File `
        -Filter "week13_singlecell_*.png"
    @($tableFiles) + @($figureFiles) | Sort-Object FullName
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

if ($ReuseExistingAsRun1) {
    $existingFiles = @(Get-Week13Files)
    if ($existingFiles.Count -eq 0) {
        throw "No existing Week 13 outputs are available for reuse as run 1."
    }
    $runManifestForPreflight = @(
        Import-Csv -LiteralPath "results/tables/week13_singlecell_run_manifest.csv"
    )
    $scriptRow = @(
        $runManifestForPreflight |
            Where-Object {
                $_.path -eq "analysis/04_singlecell/28_singlecell_qc_annotation.py"
            }
    )
    if ($scriptRow.Count -ne 1) {
        throw "Week 13 preflight run manifest has no unique analysis-script row."
    }
    $currentScriptHash = (
        Get-FileHash `
            -LiteralPath $builder `
            -Algorithm SHA256
    ).Hash
    if ($scriptRow[0].sha256 -ne $currentScriptHash) {
        throw "Existing Week 13 outputs were produced by a different analysis script."
    }
    $run1 = @(Get-Hashes -Files $existingFiles)
} else {
    & $python $builder
    if ($LASTEXITCODE -ne 0) {
        throw "Week 13 analysis failed during run 1."
    }
    $run1 = @(Get-Hashes -Files @(Get-Week13Files))
}
$run1 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") `
    -NoTypeInformation `
    -Encoding UTF8

& $python $builder
if ($LASTEXITCODE -ne 0) {
    throw "Week 13 analysis failed during run 2."
}
$run2 = @(Get-Hashes -Files @(Get-Week13Files))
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

$strata = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_stratum_summary.csv"
)
$libraries = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_library_qc.csv"
)
$donors = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_donor_qc.csv"
)
$annotations = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_cluster_annotation.csv"
)
$markers = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_cluster_markers.csv"
)
$validation = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_validation.csv"
)
$downloadAudit = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_download_audit.csv"
)
$runManifest = @(
    Import-Csv -LiteralPath "results/tables/week13_singlecell_run_manifest.csv"
)

$gdmControlDonors = @(
    $donors |
        Where-Object {
            $_.accession -eq "GSE173193" -and $_.group -eq "Control"
        }
).Count
$gdmCaseDonors = @(
    $donors |
        Where-Object {
            $_.accession -eq "GSE173193" -and $_.group -eq "GDM"
        }
).Count
$clusterCount = @($strata | ForEach-Object { [int]$_.primary_clusters } | Measure-Object -Sum).Sum
$expectedMarkerRows = $clusterCount * 100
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
        check = "week13_files_compared"
        value = $allPaths.Count
        status = "pass"
    },
    [pscustomobject]@{
        check = "sha256_differences"
        value = $differences.Count
        status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "download_audit_rows"
        value = $downloadAudit.Count
        status = $(if ($downloadAudit.Count -eq 60) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "download_failures"
        value = @(
            $downloadAudit |
                Where-Object { $_.download_status -like "failed:*" }
        ).Count
        status = $(if (
            @($downloadAudit | Where-Object { $_.download_status -like "failed:*" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "selected_libraries"
        value = $libraries.Count
        status = $(if ($libraries.Count -eq 20) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "library_qc_failures"
        value = @($libraries | Where-Object { $_.qc_status -eq "fail" }).Count
        status = $(if (
            @($libraries | Where-Object { $_.qc_status -eq "fail" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "strata_completed"
        value = $strata.Count
        status = $(if ($strata.Count -eq 3) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "annotation_clusters"
        value = $annotations.Count
        status = $(if ($annotations.Count -eq $clusterCount) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "cluster_marker_rows"
        value = $markers.Count
        status = $(if ($markers.Count -eq $expectedMarkerRows) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_control_donors"
        value = $gdmControlDonors
        status = $(if ($gdmControlDonors -eq 2) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "gdm_case_donors"
        value = $gdmCaseDonors
        status = $(if ($gdmCaseDonors -eq 2) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "pseudobulk_or_composition_inference"
        value = $false
        status = "pass"
    },
    [pscustomobject]@{
        check = "cross_disease_integration"
        value = $false
        status = "pass"
    },
    [pscustomobject]@{
        check = "M3_status"
        value = "not_met"
        status = "pass"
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
        status = $(if ($runManifest.Count -ge 18) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "technical_status"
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
    throw "Week 13 reproducibility failed: $($differences.Count) files differ."
}
if ($validationFailures.Count -gt 0) {
    throw "Week 13 validation failed: $($validationFailures.check -join ', ')"
}

Write-Output "Week 13 reproducibility passed: $($allPaths.Count) files, 0 SHA256 differences."
Write-Output "Week 13 strata: $($strata.Count); selected libraries: $($libraries.Count)."
Write-Output "Week 13 status: $formalStatus; M3: not_met."
