param(
    [string[]]$OnlyAccession = @()
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rawRoot = Join-Path $projectRoot "data\raw"
$accessLog = Join-Path $projectRoot "access_log.csv"

$downloads = @(
    @{ axis = "RPL"; accession = "GSE165004"; action = "filelist"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165004/suppl/filelist.txt"; file = "GSE165004\filelist.txt" },
    @{ axis = "RPL"; accession = "GSE165004"; action = "expression_matrix"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165004/matrix/GSE165004_series_matrix.txt.gz"; file = "GSE165004\GSE165004_series_matrix.txt.gz" },
    @{ axis = "RPL"; accession = "GSE183555"; action = "expression_matrix"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183555/matrix/GSE183555_series_matrix.txt.gz"; file = "GSE183555\GSE183555_series_matrix.txt.gz" },
    @{ axis = "RPL"; accession = "GSE183555"; action = "processed_expression"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183555/suppl/GSE183555_endometrial_gland_raw_count_data.csv.gz"; file = "GSE183555\GSE183555_endometrial_gland_raw_count_data.csv.gz" },
    @{ axis = "RPL"; accession = "GSE65099"; action = "expression_matrix"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65099/matrix/GSE65099_series_matrix.txt.gz"; file = "GSE65099\GSE65099_series_matrix.txt.gz" },
    @{ axis = "RPL"; accession = "GSE65099"; action = "processed_expression"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65099/suppl/GSE65099_Lucas-Brosens_Processed_Data_TPMs.txt.gz"; file = "GSE65099\GSE65099_Lucas-Brosens_Processed_Data_TPMs.txt.gz" },
    @{ axis = "GDM"; accession = "GSE203346"; action = "filelist"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203346/suppl/filelist.txt"; file = "GSE203346\filelist.txt" },
    @{ axis = "GDM"; accession = "GSE203346"; action = "expression_matrix"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203346/matrix/GSE203346_series_matrix.txt.gz"; file = "GSE203346\GSE203346_series_matrix.txt.gz" },
    @{ axis = "GDM"; accession = "GSE203346"; action = "processed_expression"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE203nnn/GSE203346/suppl/GSE203346_Normalized_log2TPM_matrix.txt.gz"; file = "GSE203346\GSE203346_Normalized_log2TPM_matrix.txt.gz" },
    @{ axis = "GDM"; accession = "GSE70493"; action = "filelist"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70493/suppl/filelist.txt"; file = "GSE70493\filelist.txt" },
    @{ axis = "GDM"; accession = "GSE70493"; action = "expression_matrix"; url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70493/matrix/GSE70493_series_matrix.txt.gz"; file = "GSE70493\GSE70493_series_matrix.txt.gz" }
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

    $httpStatus = "ERROR"
    $outcome = "failed"
    $notes = ""
    try {
        $httpStatus = (& curl.exe -sS -L --http1.1 --ssl-no-revoke --connect-timeout 20 --max-time 1800 --speed-time 120 --speed-limit 512 --retry 3 --retry-delay 5 --retry-all-errors -w "%{http_code}" -o $destination $item.url 2>&1 | Select-Object -Last 1)
        if ($LASTEXITCODE -eq 0 -and $httpStatus -match "^2\d\d$" -and (Test-Path -LiteralPath $destination) -and (Get-Item -LiteralPath $destination).Length -gt 0) {
            $outcome = "downloaded_data"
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
        axis = $item.axis
        accession = $item.accession
        action = $item.action
        url = $item.url
        http_status = $httpStatus
        bytes = $bytes
        sha256 = $sha256
        outcome = $outcome
        next_action = $(if ($outcome -eq "downloaded_data") { "validate_file_and_matrix" } else { "record_failure_and_retry_later" })
        operator = "王婧/AI assistant"
        notes = $notes
    } | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8

    $nextId++
}

Write-Output "P0 expression download finished. See $accessLog"
