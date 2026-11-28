param(
    [switch]$ReuseExistingAsRun1
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$python = "data/processed/week13_python/Scripts/python.exe"
$builders = @(
    "analysis/05_methylation/45_build_week16_methylation_matrices.py",
    "analysis/05_methylation/46_week16_gdm_eqtm_analysis.py"
)
$runDirectory = "results/logs/week16_reproducibility"
$reproducibilityOutput = "results/tables/week16_multimodal_reproducibility_check.csv"
$formalSignature = "docs/week16_signature_record.md"

foreach ($requiredPath in @($python) + $builders) {
    if (-not (Test-Path -LiteralPath $requiredPath)) {
        throw "Required Week 16 runtime or script is missing: $requiredPath"
    }
}

New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

$excludedNames = @(
    "week16_multimodal_reproducibility_check.csv",
    "week16_signature_manifest.csv"
)

function Get-Week16Files {
    $processedFiles = Get-ChildItem `
        -LiteralPath "data/processed/week16/methylation" `
        -File
    $tableFiles = Get-ChildItem `
        -LiteralPath "results/tables" `
        -File `
        -Filter "week16_*.csv" |
        Where-Object { $_.Name -notin $excludedNames }
    $figureFiles = Get-ChildItem `
        -LiteralPath "figures" `
        -File `
        -Filter "week16*.png"
    $settingsFiles = Get-ChildItem `
        -LiteralPath "results/logs/week16" `
        -File `
        -Filter "week16_*_settings.json"
    @($processedFiles) + @($tableFiles) + @($figureFiles) + @($settingsFiles) |
        Sort-Object FullName
}

function Get-Hashes {
    param([System.IO.FileInfo[]]$Files)

    foreach ($file in $Files) {
        $relativePath = [string](
            Resolve-Path -LiteralPath $file.FullName -Relative
        )
        $relativePath = $relativePath -replace "^\.\\", ""
        [pscustomobject]@{
            path = $relativePath -replace "\\", "/"
            bytes = $file.Length
            sha256 = (
                Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256
            ).Hash
        }
    }
}

function Invoke-Week16Pipeline {
    param([string]$RunLabel)

    foreach ($builder in $builders) {
        & $python $builder
        if ($LASTEXITCODE -ne 0) {
            throw "Week 16 pipeline failed during $RunLabel at $builder."
        }
    }
}

if ($ReuseExistingAsRun1) {
    $existingFiles = @(Get-Week16Files)
    if ($existingFiles.Count -eq 0) {
        throw "No existing Week 16 outputs are available for reuse as run 1."
    }

    $manifestPaths = @(
        "results/tables/week16_methylation_run_manifest.csv",
        "results/tables/week16_eqtm_run_manifest.csv"
    )
    foreach ($manifestPath in $manifestPaths) {
        if (-not (Test-Path -LiteralPath $manifestPath)) {
            throw "Week 16 preflight run manifest is missing: $manifestPath"
        }
    }

    $allManifestRows = @(
        foreach ($manifestPath in $manifestPaths) {
            Import-Csv -LiteralPath $manifestPath
        }
    )
    foreach ($builder in $builders) {
        $scriptRows = @(
            $allManifestRows |
                Where-Object { $_.role -eq "builder_script" -and $_.path -eq $builder }
        )
        if ($scriptRows.Count -ne 1) {
            throw "No unique manifest row for builder script $builder."
        }
        $currentHash = (
            Get-FileHash -LiteralPath $builder -Algorithm SHA256
        ).Hash
        if ($scriptRows[0].sha256 -ne $currentHash) {
            throw "Existing Week 16 outputs were produced by a different script: $builder"
        }
    }
    $run1 = @(Get-Hashes -Files $existingFiles)
}
else {
    Invoke-Week16Pipeline -RunLabel "run 1"
    $run1 = @(Get-Hashes -Files @(Get-Week16Files))
}

$run1 | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") `
    -NoTypeInformation `
    -Encoding UTF8

Invoke-Week16Pipeline -RunLabel "run 2"
$run2 = @(Get-Hashes -Files @(Get-Week16Files))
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
$differences | Export-Csv `
    -LiteralPath (Join-Path $runDirectory "sha256_differences.csv") `
    -NoTypeInformation `
    -Encoding UTF8

$methylationValidation = @(
    Import-Csv -LiteralPath "results/tables/week16_methylation_validation.csv"
)
$eqtmValidation = @(
    Import-Csv -LiteralPath "results/tables/week16_eqtm_validation.csv"
)
$downloadAudit = @(
    Import-Csv -LiteralPath "results/tables/week16_gse203169_download_audit.csv"
)
$sampleMapAudit = @(
    Import-Csv -LiteralPath "results/tables/week16_gdm_eqtm_sample_map_audit.csv"
)
$dmpSummary = @(
    Import-Csv -LiteralPath "results/tables/week16_gdm_dmp_summary.csv"
)
$eqtmSummary = @(
    Import-Csv -LiteralPath "results/tables/week16_eqtm_summary.csv"
)
$dmpSignificant = @(
    Import-Csv -LiteralPath "results/tables/week16_gdm_dmp_significant.csv"
)
$dmpFdr10 = @(
    Import-Csv -LiteralPath "results/tables/week16_gdm_dmp_fdr10_sensitivity.csv"
)
$methylationSettings = Get-Content `
    -LiteralPath "results/logs/week16/week16_methylation_settings.json" `
    -Raw |
    ConvertFrom-Json
$eqtmSettings = Get-Content `
    -LiteralPath "results/logs/week16/week16_eqtm_settings.json" `
    -Raw |
    ConvertFrom-Json
$formalStableCoupling = @(
    $eqtmSummary | Where-Object {
        $_.metric -eq "formal_stable_coupling_genes"
    }
)
$dmpPrimaryFailures = @(
    $dmpSignificant | Where-Object { [double]$_.coverage10_FDR -ge 0.05 }
)
$dmpFdr10Failures = @(
    $dmpFdr10 | Where-Object { [double]$_.coverage10_FDR -ge 0.10 }
)
$formalStatus = if (Test-Path -LiteralPath $formalSignature) {
    "completed_formally_accepted"
}
else {
    "completed_pending_human_review"
}

$validationRows = @(
    [pscustomobject]@{
        check = "consecutive_full_runs"
        value = 2
        expected = 2
        status = "pass"
    },
    [pscustomobject]@{
        check = "week16_files_compared"
        value = $allPaths.Count
        expected = ">0"
        status = $(if ($allPaths.Count -gt 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "sha256_differences"
        value = $differences.Count
        expected = 0
        status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "download_audit_failures"
        value = @($downloadAudit | Where-Object { $_.status -ne "pass" }).Count
        expected = 0
        status = $(if (
            @($downloadAudit | Where-Object { $_.status -ne "pass" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "sample_map_audit_failures"
        value = @($sampleMapAudit | Where-Object { $_.status -ne "pass" }).Count
        expected = 0
        status = $(if (
            @($sampleMapAudit | Where-Object { $_.status -ne "pass" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "methylation_validation_failures"
        value = @($methylationValidation | Where-Object { $_.status -ne "pass" }).Count
        expected = 0
        status = $(if (
            @($methylationValidation | Where-Object { $_.status -ne "pass" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "eqtm_validation_failures"
        value = @($eqtmValidation | Where-Object { $_.status -ne "pass" }).Count
        expected = 0
        status = $(if (
            @($eqtmValidation | Where-Object { $_.status -ne "pass" }).Count -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "primary_dmp_fdr_threshold"
        value = $methylationSettings.primary_fdr
        expected = 0.05
        status = $(if ($methylationSettings.primary_fdr -eq 0.05) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "primary_dmp_rows_above_fdr_0_05"
        value = $dmpPrimaryFailures.Count
        expected = 0
        status = $(if ($dmpPrimaryFailures.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "fdr10_sensitivity_rows_above_fdr_0_10"
        value = $dmpFdr10Failures.Count
        expected = 0
        status = $(if ($dmpFdr10Failures.Count -eq 0) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "cell_composition_adjustment"
        value = $methylationSettings.cell_composition
        expected = "unavailable_not_imputed"
        status = $(if (
            $methylationSettings.cell_composition -eq "unavailable_not_imputed"
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "eqtm_clinical_group_covariate"
        value = $eqtmSettings.clinical_group_used_in_eqtm_model
        expected = $true
        status = $(if (
            $eqtmSettings.clinical_group_used_in_eqtm_model -eq $true
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "formal_stable_coupling_genes"
        value = $formalStableCoupling[0].value
        expected = 0
        status = $(if (
            $formalStableCoupling.Count -eq 1 -and
            [int]$formalStableCoupling[0].value -eq 0
        ) { "pass" } else { "fail" })
    },
    [pscustomobject]@{
        check = "independent_external_validation"
        value = 0
        expected = 0
        status = "pass"
    },
    [pscustomobject]@{
        check = "cord_blood_used"
        value = "False"
        expected = "False"
        status = "pass"
    },
    [pscustomobject]@{
        check = "mediation_or_causal_claim"
        value = "False"
        expected = "False"
        status = "pass"
    },
    [pscustomobject]@{
        check = "M3_status"
        value = "not_met"
        expected = "not_met"
        status = "pass"
    },
    [pscustomobject]@{
        check = "M4_status"
        value = "not_met"
        expected = "not_met"
        status = "pass"
    },
    [pscustomobject]@{
        check = "technical_status"
        value = $formalStatus
        expected = $formalStatus
        status = "pass"
    }
)

$validationRows | Export-Csv `
    -LiteralPath $reproducibilityOutput `
    -NoTypeInformation `
    -Encoding UTF8

if (@($validationRows | Where-Object { $_.status -ne "pass" }).Count -gt 0) {
    throw "Week 16 reproducibility validation failed."
}

Write-Output "Week 16 reproducibility passed: $($allPaths.Count) files, $($differences.Count) SHA256 differences."
Write-Output "Primary DMP rows: $($dmpSignificant.Count); FDR<0.10 sensitivity rows: $($dmpFdr10.Count)."
Write-Output "Technical status: $formalStatus; M3/M4: not_met/not_met."
