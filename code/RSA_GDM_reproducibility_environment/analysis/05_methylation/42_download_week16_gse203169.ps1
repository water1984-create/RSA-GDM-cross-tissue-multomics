param(
    [switch]$Force,
    [switch]$MetadataOnly
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rawRoot = Join-Path $projectRoot "data\raw\GSE203169"
$metadataRoot = Join-Path $projectRoot "data\metadata\raw\GSE203169"
$accessLog = Join-Path $projectRoot "access_log.csv"

$downloads = @(
    @{
        action = "series_metadata"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203169&targ=self&form=text&view=brief"
        file = Join-Path $metadataRoot "GSE203169_series_brief.txt"
        large = $false
    },
    @{
        action = "sample_metadata"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203169&targ=gsm&form=text&view=brief"
        file = Join-Path $metadataRoot "GSE203169_gsm_brief.txt"
        large = $false
    },
    @{
        action = "filelist"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203169/suppl/filelist.txt"
        file = Join-Path $rawRoot "filelist.txt"
        large = $false
    }
)

$existingLog = @()
if (Test-Path -LiteralPath $accessLog) {
    $existingLog = @(Import-Csv -LiteralPath $accessLog)
}

$nextId = 1
if ($existingLog.Count -gt 0) {
    $ids = $existingLog | ForEach-Object {
        if ($_.log_id -match "^LOG(\d+)$") {
            [int]$matches[1]
        }
    }
    if ($ids.Count -gt 0) {
        $nextId = [int]((($ids | Measure-Object -Maximum).Maximum) + 1)
    }
}

foreach ($item in $downloads) {
    if ($MetadataOnly -and $item.large) {
        continue
    }

    $destination = $item.file
    $directory = Split-Path -Parent $destination
    New-Item -ItemType Directory -Path $directory -Force | Out-Null

    if (
        -not $Force -and
        (Test-Path -LiteralPath $destination) -and
        (Get-Item -LiteralPath $destination).Length -gt 0
    ) {
        $fileInfo = Get-Item -LiteralPath $destination
        [pscustomobject]@{
            log_id = ("LOG{0:D4}" -f $nextId)
            timestamp = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ssK")
            axis = "GDM"
            accession = "GSE203169"
            action = $item.action
            url = $item.url
            http_status = "CACHED"
            bytes = $fileInfo.Length
            sha256 = (Get-FileHash -LiteralPath $destination -Algorithm SHA256).Hash
            outcome = "reused_existing_file"
            next_action = "validate_file_and_sample_map"
            operator = "王婧/AI assistant"
            notes = "nonempty local file reused; use -Force to redownload"
        } | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8
        $nextId++
        continue
    }

    $curlArguments = @(
        "-sS",
        "-L",
        "--ssl-no-revoke",
        "--http1.1",
        "--connect-timeout", "30",
        "--max-time", "0",
        "--retry", "5",
        "--retry-delay", "5",
        "--retry-all-errors",
        "-w", "%{http_code}",
        "-o", $destination,
        $item.url
    )
    if ($item.large) {
        $curlArguments = @("-C", "-") + $curlArguments
    }

    $httpStatus = "ERROR"
    $outcome = "failed"
    $notes = ""
    try {
        $curlOutput = @(& curl.exe @curlArguments 2>&1)
        $httpStatus = [string]($curlOutput | Select-Object -Last 1)
        if (
            $LASTEXITCODE -eq 0 -and
            $httpStatus -match "^2\d\d$" -and
            (Test-Path -LiteralPath $destination) -and
            (Get-Item -LiteralPath $destination).Length -gt 0
        ) {
            $outcome = "downloaded_data"
            $notes = "curl byte-range resume enabled for large file"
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
    }

    [pscustomobject]@{
        log_id = ("LOG{0:D4}" -f $nextId)
        timestamp = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ssK")
        axis = "GDM"
        accession = "GSE203169"
        action = $item.action
        url = $item.url
        http_status = $httpStatus
        bytes = $bytes
        sha256 = $sha256
        outcome = $outcome
        next_action = $(if ($outcome -eq "downloaded_data") {
            "validate_file_and_sample_map"
        } else {
            "record_failure_and_retry_later"
        })
        operator = "王婧/AI assistant"
        notes = $notes
    } | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8

    $nextId++
}

Write-Output "Week 16 GSE203169 download finished. See $accessLog"
