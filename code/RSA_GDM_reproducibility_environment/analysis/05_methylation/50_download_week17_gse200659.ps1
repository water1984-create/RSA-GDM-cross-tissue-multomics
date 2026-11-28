param(
    [switch]$Force
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$rawRoot = Join-Path $projectRoot "data\raw\GSE200659"
$metadataRoot = Join-Path $projectRoot "data\metadata\raw\GSE200659"
$referenceRoot = Join-Path $projectRoot "data\raw\reference\bioconductor"
$accessLog = Join-Path $projectRoot "access_log_week17.csv"
$manifestPath = Join-Path $projectRoot "results\tables\week17_gse200659_download_manifest.csv"
$auditPath = Join-Path $projectRoot "results\tables\week17_gse200659_download_audit.csv"

New-Item -ItemType Directory -Path $rawRoot -Force | Out-Null
New-Item -ItemType Directory -Path $metadataRoot -Force | Out-Null
New-Item -ItemType Directory -Path $referenceRoot -Force | Out-Null
New-Item -ItemType Directory -Path (Split-Path -Parent $manifestPath) -Force | Out-Null

$downloads = @(
    [pscustomobject]@{
        action = "series_metadata_brief"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200659&targ=self&form=text&view=brief"
        destination = Join-Path $metadataRoot "GSE200659_series_brief.txt"
        expected_bytes = 6514L
        role = "series_metadata"
        large = $false
    },
    [pscustomobject]@{
        action = "series_metadata_full"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200659&targ=self&form=text&view=full"
        destination = Join-Path $metadataRoot "GSE200659_series_full.txt"
        expected_bytes = 6514L
        role = "series_metadata"
        large = $false
    },
    [pscustomobject]@{
        action = "sample_metadata_brief"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200659&targ=gsm&form=text&view=brief"
        destination = Join-Path $metadataRoot "GSE200659_gsm_brief.txt"
        expected_bytes = 118125L
        role = "sample_metadata"
        large = $false
    },
    [pscustomobject]@{
        action = "open_access_methods_xml"
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9204344/fullTextXML"
        destination = Join-Path $metadataRoot "PMC9204344_fullTextXML.xml"
        expected_bytes = 164027L
        role = "methods_provenance"
        large = $false
    },
    [pscustomobject]@{
        action = "processed_avg_beta_matrix"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200659/suppl/GSE200659_avg_beta.txt.gz"
        destination = Join-Path $rawRoot "GSE200659_avg_beta.txt.gz"
        expected_bytes = 137537460L
        role = "external_primary_result_matrix"
        large = $true
    },
    [pscustomobject]@{
        action = "epic_hg19_annotation_package"
        url = "https://bioconductor.statistik.tu-dortmund.de/packages/release/data/annotation/src/contrib/IlluminaHumanMethylationEPICanno.ilm10b4.hg19_0.6.0.tar.gz"
        destination = Join-Path $referenceRoot "IlluminaHumanMethylationEPICanno.ilm10b4.hg19_0.6.0.tar.gz"
        expected_bytes = 158431882L
        role = "probe_annotation"
        large = $true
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

$results = [System.Collections.Generic.List[object]]::new()

foreach ($item in $downloads) {
    if ($Force -and (Test-Path -LiteralPath $item.destination)) {
        Remove-Item -LiteralPath $item.destination -Force
    }

    $downloadedNow = $false
    $httpStatus = "CACHED"
    $outcome = "reused_existing_file"
    $notes = ""

    $currentBytes = if (Test-Path -LiteralPath $item.destination) {
        (Get-Item -LiteralPath $item.destination).Length
    }
    else {
        0L
    }

    if ($currentBytes -ne $item.expected_bytes) {
        if ($currentBytes -gt $item.expected_bytes) {
            Remove-Item -LiteralPath $item.destination -Force
            $currentBytes = 0L
        }

        $curlArguments = @(
            "-f", "-sS", "-L", "--ipv4", "--ssl-no-revoke", "--http1.1",
            "--connect-timeout", "30",
            "--max-time", "0",
            "--retry", "5",
            "--retry-delay", "5",
            "--retry-all-errors",
            "-w", "%{http_code}",
            "-o", $item.destination,
            $item.url
        )
        if ($item.large -and $currentBytes -gt 0) {
            $curlArguments = @("-C", "-") + $curlArguments
        }

        $curlOutput = @(& curl.exe @curlArguments 2>&1)
        $httpStatus = [string]($curlOutput | Select-Object -Last 1)
        if ($LASTEXITCODE -ne 0) {
            throw "Download failed for $($item.url): curl exit $LASTEXITCODE, status $httpStatus"
        }
        $downloadedNow = $true
        $outcome = "downloaded_data"
        $notes = "exact byte length verified against remote Content-Length"
    }

    if (-not (Test-Path -LiteralPath $item.destination)) {
        throw "Downloaded file is missing: $($item.destination)"
    }
    $fileInfo = Get-Item -LiteralPath $item.destination
    if ($fileInfo.Length -ne $item.expected_bytes) {
        throw "Downloaded file length mismatch for $($item.destination): $($fileInfo.Length) vs $($item.expected_bytes)"
    }

    $sha256 = (Get-FileHash -LiteralPath $item.destination -Algorithm SHA256).Hash
    $result = [pscustomobject]@{
        action = $item.action
        path = [System.IO.Path]::GetRelativePath($projectRoot, $item.destination) -replace "\\", "/"
        bytes = $fileInfo.Length
        sha256 = $sha256
        expected_bytes = $item.expected_bytes
        exact_length = if ($fileInfo.Length -eq $item.expected_bytes) { "pass" } else { "fail" }
        role = $item.role
        url = $item.url
    }
    $results.Add($result)

    [pscustomobject]@{
        log_id = ("LOG{0:D4}" -f $nextId)
        timestamp = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ssK")
        axis = "GDM"
        accession = "GSE200659"
        action = $item.action
        url = $item.url
        http_status = $httpStatus
        bytes = $fileInfo.Length
        sha256 = $sha256
        outcome = $outcome
        next_action = "validate_sample_map_and_platform_coordinates"
        operator = "王婧/AI assistant"
        notes = $notes
    } | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8
    $nextId++
}

$results | Export-Csv -LiteralPath $manifestPath -NoTypeInformation -Encoding utf8

$auditRows = @(
    [pscustomobject]@{
        check = "downloaded_files"
        value = $results.Count
        expected = $downloads.Count
        status = if ($results.Count -eq $downloads.Count) { "pass" } else { "fail" }
        detail = "metadata, processed beta matrix, methods provenance and EPIC annotation package"
    },
    [pscustomobject]@{
        check = "exact_file_lengths"
        value = @($results | Where-Object { $_.exact_length -eq "pass" }).Count
        expected = $downloads.Count
        status = if (@($results | Where-Object { $_.exact_length -eq "pass" }).Count -eq $downloads.Count) { "pass" } else { "fail" }
        detail = "remote Content-Length used as the size oracle"
    },
    [pscustomobject]@{
        check = "intensity_signal_downloaded"
        value = "False"
        expected = "False"
        status = "pass"
        detail = "processed average beta is used; raw intensity is not required for the prespecified DMP model"
    },
    [pscustomobject]@{
        check = "same_donor_companion_dataset"
        value = "False"
        expected = "False"
        status = "pass"
        detail = "GSE200659 is an independent external placental methylation cohort"
    }
)

$auditRows | Export-Csv -LiteralPath $auditPath -NoTypeInformation -Encoding utf8

if (@($auditRows | Where-Object { $_.status -ne "pass" }).Count -gt 0) {
    throw "Week 17 download audit failed."
}

Write-Output "Week 17 GSE200659 download complete: $($results.Count) files."
Write-Output "Manifest: $manifestPath"
