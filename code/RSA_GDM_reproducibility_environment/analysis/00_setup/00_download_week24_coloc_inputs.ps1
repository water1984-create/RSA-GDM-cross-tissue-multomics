$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"

$projectRoot = (Get-Location).Path
if (-not (Test-Path (Join-Path $projectRoot "analysis\00_setup\analysis_lock_v1.md"))) {
    throw "Run the Week 24 input download from the RSA_GDM_project root."
}

$curl = "C:\Windows\System32\curl.exe"
$gwasDir = Join-Path $projectRoot "data\raw\gwas\GCST011887"
$eqtlDir = Join-Path $projectRoot "data\raw\eqtl\QTD000346"
$resultsDir = Join-Path $projectRoot "results\tables"
New-Item -ItemType Directory -Force -Path $gwasDir | Out-Null
New-Item -ItemType Directory -Force -Path $eqtlDir | Out-Null
New-Item -ItemType Directory -Force -Path $resultsDir | Out-Null

$downloads = @(
    [pscustomobject]@{
        resource_id = "GCST011887_harmonised"
        url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST011001-GCST012000/GCST011887/harmonised/33239672-GCST011887-EFO_0006923.h.tsv.gz"
        path = Join-Path $gwasDir "33239672-GCST011887-EFO_0006923.h.tsv.gz"
        expected_bytes = [int64]934858965
        expected_md5 = "04589db0976d262d31c54e84f36dcbab"
    },
    [pscustomobject]@{
        resource_id = "QTD000346_all"
        url = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000346/QTD000346.all.tsv.gz"
        path = Join-Path $eqtlDir "QTD000346.all.tsv.gz"
        expected_bytes = [int64]2916333236
        expected_md5 = ""
    },
    [pscustomobject]@{
        resource_id = "QTD000346_all_tbi"
        url = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000346/QTD000346.all.tsv.gz.tbi"
        path = Join-Path $eqtlDir "QTD000346.all.tsv.gz.tbi"
        expected_bytes = [int64]2146754
        expected_md5 = ""
    }
)

foreach ($download in $downloads) {
    $existingBytes = if (Test-Path -LiteralPath $download.path) {
        (Get-Item -LiteralPath $download.path).Length
    } else {
        [int64]0
    }

    if ($existingBytes -eq $download.expected_bytes) {
        Write-Output "$($download.resource_id): existing size matches"
        continue
    }
    if ($existingBytes -gt $download.expected_bytes) {
        throw "$($download.resource_id): local file is larger than the server size."
    }

    Write-Output "$($download.resource_id): downloading from byte $existingBytes"
    & $curl `
        --ssl-no-revoke `
        --location `
        --fail `
        --retry 8 `
        --retry-all-errors `
        --retry-delay 5 `
        --connect-timeout 30 `
        --max-time 14400 `
        --speed-time 300 `
        --speed-limit 1024 `
        --continue-at - `
        --output $download.path `
        $download.url
    if ($LASTEXITCODE -ne 0) {
        throw "$($download.resource_id): curl download failed."
    }

    $actualBytes = (Get-Item -LiteralPath $download.path).Length
    if ($actualBytes -ne $download.expected_bytes) {
        throw "$($download.resource_id): downloaded size does not match server."
    }
}

$auditRows = foreach ($download in $downloads) {
    $actualBytes = (Get-Item -LiteralPath $download.path).Length
    if ($actualBytes -ne $download.expected_bytes) {
        throw "$($download.resource_id): final size check failed."
    }
    $md5 = (Get-FileHash -LiteralPath $download.path -Algorithm MD5).Hash.ToLower()
    if (
        -not [string]::IsNullOrWhiteSpace($download.expected_md5) -and
        $md5 -ne $download.expected_md5
    ) {
        throw "$($download.resource_id): final MD5 check failed."
    }
    $sha256 = (Get-FileHash -LiteralPath $download.path -Algorithm SHA256).Hash
    [pscustomobject]@{
        resource_id = $download.resource_id
        path = Resolve-Path -LiteralPath $download.path -Relative
        url = $download.url
        bytes = $actualBytes
        expected_bytes = $download.expected_bytes
        md5 = $md5
        expected_md5 = $download.expected_md5
        sha256 = $sha256
        size_status = "pass"
        md5_status = if ([string]::IsNullOrWhiteSpace($download.expected_md5)) {
            "not_provided"
        } else {
            "pass"
        }
        audit_date = "2026-11-20"
    }
}

$auditRows |
    Export-Csv `
        -LiteralPath (Join-Path $resultsDir "week24_download_integrity.csv") `
        -NoTypeInformation `
        -Encoding utf8

Write-Output "Week 24 colocalization inputs complete"
Write-Output "Files: $($auditRows.Count)"
