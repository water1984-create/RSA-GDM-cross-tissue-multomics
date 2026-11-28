$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$analysisScript = "analysis/02_discovery/08_gdm_discovery_analysis.R"
$runDirectory = "results/logs/week8_reproducibility"
New-Item -ItemType Directory -Path $runDirectory -Force | Out-Null

function Get-Week8OutputFiles {
    @(
        Get-ChildItem -Path "results/tables" -Filter "gdm_*.csv" -File
        Get-ChildItem -Path "results/tables" -Filter "week8_run_manifest.csv" -File
        Get-ChildItem -Path "figures" -Filter "gdm_*.png" -File
        Get-Item -LiteralPath "data/processed/discovery/GSE203346_gdm_primary_gene_matrix.tsv.gz"
    ) | Sort-Object FullName
}

function Get-OutputHashes {
    param([System.IO.FileInfo[]]$Files)

    foreach ($file in $Files) {
        $relativePath = [string](
            Resolve-Path -LiteralPath $file.FullName -Relative
        )
        $relativePath = $relativePath -replace "^\.\\", ""
        if ([string]::IsNullOrWhiteSpace($relativePath)) {
            throw "Could not determine relative path for $($file.FullName)."
        }
        [pscustomobject]@{
            path = $relativePath -replace "\\", "/"
            bytes = $file.Length
            sha256 = (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash
        }
    }
}

& Rscript $analysisScript
if ($LASTEXITCODE -ne 0) {
    throw "Week 8 analysis failed during run 1."
}
$run1 = @(Get-OutputHashes -Files @(Get-Week8OutputFiles))
$run1 | Export-Csv -LiteralPath (Join-Path $runDirectory "sha256_run1.csv") -NoTypeInformation -Encoding UTF8

& Rscript $analysisScript
$run2ExitCode = $LASTEXITCODE
if ($run2ExitCode -ne 0) {
    throw "Week 8 analysis failed during run 2."
}

$run2 = @(Get-OutputHashes -Files @(Get-Week8OutputFiles))
$run2 | Export-Csv -LiteralPath (Join-Path $runDirectory "sha256_run2.csv") -NoTypeInformation -Encoding UTF8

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
        if (-not $run1Map.ContainsKey($path) -or
            -not $run2Map.ContainsKey($path) -or
            $run1Map[$path] -ne $run2Map[$path]) {
            $path
        }
    }
)

$manifestHash = (
    Get-FileHash -LiteralPath "results/tables/week8_run_manifest.csv" -Algorithm SHA256
).Hash
$checks = @(
    [pscustomobject]@{check = "analysis_script"; value = $analysisScript; status = "completed"},
    [pscustomobject]@{check = "random_seed"; value = "20261115"; status = "locked"},
    [pscustomobject]@{check = "consecutive_full_runs"; value = "2"; status = "completed"},
    [pscustomobject]@{check = "output_files_compared"; value = $allPaths.Count; status = "completed"},
    [pscustomobject]@{check = "sha256_differences"; value = $differences.Count; status = $(if ($differences.Count -eq 0) { "pass" } else { "fail" })},
    [pscustomobject]@{check = "rscript_exit_code_run_2"; value = $run2ExitCode; status = $(if ($run2ExitCode -eq 0) { "pass" } else { "fail" })},
    [pscustomobject]@{check = "final_manifest_sha256"; value = $manifestHash; status = "pass"}
)
$checks | Export-Csv `
    -LiteralPath "results/tables/week8_reproducibility_check.csv" `
    -NoTypeInformation `
    -Encoding UTF8

if ($differences.Count -gt 0) {
    throw "Week 8 reproducibility failed: $($differences.Count) output files differ."
}

Write-Output "Week 8 reproducibility passed: $($allPaths.Count) outputs, 0 SHA256 differences."
