param(
    [switch]$SkipExisting,
    [string[]]$OnlyAccession = @()
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rawRoot = Join-Path $projectRoot "data\raw\genetics"
$accessLog = Join-Path $projectRoot "access_log.csv"

$downloads = @(
    @{
        accession = "GCST90841456"
        role = "GDM_exposure_harmonised"
        url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90841001-GCST90842000/GCST90841456/harmonised/GCST90841456.h.tsv.gz"
        file = "GCST90841456\GCST90841456.h.tsv.gz"
        expected_bytes = 130018550L
        official_md5 = "69b5fab5296736f9f54e70776f6a66fb"
    },
    @{
        accession = "GCST90841456"
        role = "GDM_exposure_harmonised_index"
        url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90841001-GCST90842000/GCST90841456/harmonised/GCST90841456.h.tsv.gz.tbi"
        file = "GCST90841456\GCST90841456.h.tsv.gz.tbi"
        expected_bytes = $null
        official_md5 = $null
    },
    @{
        accession = "hum0197"
        role = "RPL_outcome_gwas_bundle"
        url = "https://humandbs.dbcls.jp/files/hum0197/hum0197.v20.gwas.v1.zip"
        file = "hum0197\hum0197.v20.gwas.v1.zip"
        expected_bytes = 436651520L
        official_md5 = $null
    }
)

$existingLog = @()
if (Test-Path -LiteralPath $accessLog) {
    $existingLog = @(Import-Csv -LiteralPath $accessLog)
}

$nextId = 1
if ($existingLog.Count -gt 0) {
    $ids = $existingLog | ForEach-Object {
        if ($_.log_id -match "^LOG(\d+)$") { [int]$matches[1] }
    }
    if ($ids.Count -gt 0) {
        $nextId = [int]((($ids | Measure-Object -Maximum).Maximum) + 1)
    }
}

foreach ($item in $downloads) {
    if ($OnlyAccession.Count -gt 0 -and $item.accession -notin $OnlyAccession) {
        continue
    }

    $destination = Join-Path $rawRoot $item.file
    $directory = Split-Path -Parent $destination
    New-Item -ItemType Directory -Path $directory -Force | Out-Null

    if ((Test-Path -LiteralPath $destination)) {
        $fileInfo = Get-Item -LiteralPath $destination
        if ($SkipExisting -and $fileInfo.Length -gt 0) {
            Write-Output "Skipping existing non-empty file: $destination"
            continue
        }
        if ($null -ne $item.expected_bytes -and $fileInfo.Length -eq [int64]$item.expected_bytes) {
            Write-Output "Skipping complete file with expected size: $destination"
            continue
        }
    }

    $httpStatus = "ERROR"
    $outcome = "failed"
    $notes = ""
    $started = Get-Date
    try {
        $httpStatus = (& curl.exe -L -C - --fail --ssl-no-revoke --connect-timeout 30 --speed-limit 1024 --speed-time 60 --max-time 1800 --retry 5 --retry-delay 5 -w "%{http_code}" -o $destination $item.url 2>&1 | Select-Object -Last 1)
        if ($LASTEXITCODE -eq 0 -and $httpStatus -match "^(2\d\d|416)$" -and (Test-Path -LiteralPath $destination) -and (Get-Item -LiteralPath $destination).Length -gt 0) {
            $outcome = "downloaded_and_pending_verification"
        }
        else {
            $notes = "curl_exit_$LASTEXITCODE; http_status_$httpStatus"
        }
    }
    catch {
        $notes = $_.Exception.Message
    }

    $bytes = ""
    $sha256 = ""
    if (Test-Path -LiteralPath $destination) {
        $fileInfo = Get-Item -LiteralPath $destination
        $bytes = $fileInfo.Length
        if ($fileInfo.Length -gt 0) {
            $sha256 = (Get-FileHash -LiteralPath $destination -Algorithm SHA256).Hash
        }
        if ($null -ne $item.expected_bytes -and $fileInfo.Length -eq [int64]$item.expected_bytes) {
            $notes = (@($notes, "expected_bytes_match") | Where-Object { $_ }) -join ";"
        }
        elseif ($null -ne $item.expected_bytes) {
            $notes = (@($notes, "expected_bytes_mismatch_$($item.expected_bytes)") | Where-Object { $_ }) -join ";"
        }
    }

    $elapsedSeconds = [math]::Round(((Get-Date) - $started).TotalSeconds, 1)
    [pscustomobject]@{
        log_id = ("LOG{0:D4}" -f $nextId)
        timestamp = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ssK")
        axis = "GENETICS"
        accession = $item.accession
        action = $item.role
        url = $item.url
        http_status = $httpStatus
        bytes = $bytes
        sha256 = $sha256
        outcome = $outcome
        next_action = "verify_hash_schema_and_values"
        operator = "王婧/AI assistant"
        notes = (@($notes, "official_md5=$($item.official_md5)", "elapsed_seconds=$elapsedSeconds") | Where-Object { $_ -and $_ -notlike "official_md5=" }) -join ";"
    } | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8

    $nextId++
}

Write-Output "Week 22 GWAS download finished. See $accessLog"
