param(
    [string[]]$OnlyAccession = @()
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rawRoot = Join-Path $projectRoot "data\metadata\raw"
$accessLog = Join-Path $projectRoot "access_log.csv"

$downloads = @(
    @{ axis = "RPL"; accession = "GSE165004"; action = "series_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165004&targ=self&form=text&view=brief"; file = "GSE165004\GSE165004_series_brief.txt" },
    @{ axis = "RPL"; accession = "GSE165004"; action = "sample_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165004&targ=gsm&form=text&view=brief"; file = "GSE165004\GSE165004_gsm_brief.txt" },
    @{ axis = "RPL"; accession = "GSE183555"; action = "series_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183555&targ=self&form=text&view=brief"; file = "GSE183555\GSE183555_series_brief.txt" },
    @{ axis = "RPL"; accession = "GSE183555"; action = "sample_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183555&targ=gsm&form=text&view=brief"; file = "GSE183555\GSE183555_gsm_brief.txt" },
    @{ axis = "RPL"; accession = "GSE65099"; action = "series_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65099&targ=self&form=text&view=brief"; file = "GSE65099\GSE65099_series_brief.txt" },
    @{ axis = "RPL"; accession = "GSE65099"; action = "sample_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65099&targ=gsm&form=text&view=brief"; file = "GSE65099\GSE65099_gsm_brief.txt" },
    @{ axis = "GDM"; accession = "GSE203346"; action = "series_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203346&targ=self&form=text&view=brief"; file = "GSE203346\GSE203346_series_brief.txt" },
    @{ axis = "GDM"; accession = "GSE203346"; action = "sample_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203346&targ=gsm&form=text&view=brief"; file = "GSE203346\GSE203346_gsm_brief.txt" },
    @{ axis = "GDM"; accession = "GSE70493"; action = "series_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70493&targ=self&form=text&view=brief"; file = "GSE70493\GSE70493_series_brief.txt" },
    @{ axis = "GDM"; accession = "GSE70493"; action = "sample_metadata"; url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70493&targ=gsm&form=text&view=brief"; file = "GSE70493\GSE70493_gsm_brief.txt" },
    @{ axis = "GENETICS"; accession = "hum0197"; action = "study_metadata"; url = "https://pheweb.jp/pheno/RPL"; file = "hum0197\pheweb_RPL.html" },
    @{ axis = "GENETICS"; accession = "GCST90841456"; action = "study_page"; url = "https://www.ebi.ac.uk/gwas/studies/GCST90841456"; file = "GCST90841456\study_page.html" },
    @{ axis = "GENETICS"; accession = "GCST90841456"; action = "summary_metadata"; url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90841001-GCST90842000/GCST90841456/GCST90841456.tsv.gz-meta.yaml"; file = "GCST90841456\GCST90841456.tsv.gz-meta.yaml" }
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
        $httpStatus = (& curl.exe -sS -L --ssl-no-revoke --max-time 60 --retry 2 --retry-delay 3 -w "%{http_code}" -o $destination $item.url 2>&1 | Select-Object -Last 1)
        if ($LASTEXITCODE -eq 0 -and $httpStatus -match "^2\d\d$" -and (Test-Path -LiteralPath $destination) -and (Get-Item -LiteralPath $destination).Length -gt 0) {
            $outcome = "downloaded_metadata"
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
        next_action = $(if ($outcome -eq "downloaded_metadata") { "parse_and_verify" } else { "record_failure_and_retry_later" })
        operator = "王婧/AI assistant"
        notes = $notes
    } | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8

    $nextId++
}

Write-Output "P0 metadata download finished. See $accessLog"
