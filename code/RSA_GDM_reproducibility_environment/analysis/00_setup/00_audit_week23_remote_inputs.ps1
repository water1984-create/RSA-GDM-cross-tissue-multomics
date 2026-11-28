$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"

$projectRoot = (Get-Location).Path
if (-not (Test-Path (Join-Path $projectRoot "analysis\00_setup\analysis_lock_v1.md"))) {
    throw "Run the Week 23 remote input audit from the RSA_GDM_project root."
}

$resultsDir = Join-Path $projectRoot "results\tables"
$metadataDir = Join-Path $projectRoot "data\metadata"
New-Item -ItemType Directory -Force -Path $resultsDir | Out-Null
New-Item -ItemType Directory -Force -Path $metadataDir | Out-Null

$gwasCatalogBase = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
$laiskRoot = "$gwasCatalogBase/GCST011001-GCST012000/GCST011887"
$laiskHarmonised = "$laiskRoot/harmonised/33239672-GCST011887-EFO_0006923.h.tsv.gz"
$laiskHarmonisedMeta = "$laiskHarmonised-meta.yaml"
$laiskHarmonisedMd5 = "$laiskRoot/harmonised/md5sum.txt"
$laiskOriginal = "$laiskRoot/RM_sumstats_unfiltered.txt"
$laiskZip = "https://tools.gi.ut.ee/tools/misc_sumstats.zip"
$eqtlAll = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000346/QTD000346.all.tsv.gz"
$eqtlTbi = "$eqtlAll.tbi"
$eqtlCompact = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000346/QTD000346.cc.tsv.gz"
$eqtlCompactTbi = "$eqtlCompact.tbi"
$eqtlPermuted = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000346/QTD000346.permuted.tsv.gz"
$gtexMetadata = "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv"
$mortlock = "http://reproductivegenomics.com.au/shiny/eeqtl2/"
$auditDate = "2026-11-20"

function Get-HeadAudit {
    param(
        [string]$ResourceId,
        [string]$Role,
        [string]$Url
    )

    try {
        $headerLines = @(
            & C:\Windows\System32\curl.exe `
                --ssl-no-revoke `
                --location `
                --silent `
                --show-error `
                --head `
                --retry 5 `
                --retry-all-errors `
                --retry-delay 2 `
                --max-time 45 `
                $Url 2>&1
        )
        if ($LASTEXITCODE -ne 0) {
            throw ($headerLines -join " ")
        }
        $headerText = $headerLines -join "`n"
        $statusMatches = [regex]::Matches(
            $headerText,
            "(?m)^HTTP/\S+\s+(\d{3})"
        )
        if ($statusMatches.Count -eq 0) {
            throw "No HTTP status returned by curl."
        }
        $statusCode = $statusMatches[$statusMatches.Count - 1].Groups[1].Value

        function Get-HeaderValue {
            param(
                [string]$Text,
                [string]$Name
            )
            $matchesForHeader = [regex]::Matches(
                $Text,
                "(?im)^$([regex]::Escape($Name)):\s*(.+?)\s*$"
            )
            if ($matchesForHeader.Count -eq 0) {
                return ""
            }
            return $matchesForHeader[$matchesForHeader.Count - 1].Groups[1].Value
        }

        $contentLength = Get-HeaderValue -Text $headerText -Name "Content-Length"
        $contentType = Get-HeaderValue -Text $headerText -Name "Content-Type"
        $acceptRanges = Get-HeaderValue -Text $headerText -Name "Accept-Ranges"
        [pscustomobject]@{
            resource_id = $ResourceId
            role = $Role
            url = $Url
            status = $statusCode
            content_length = $contentLength
            content_type = $contentType
            accept_ranges = $acceptRanges
            range_supported = if ($acceptRanges -match "bytes") { "TRUE" } else { "not_reported" }
            failure_message = ""
            audit_date = $auditDate
        }
    }
    catch {
        [pscustomobject]@{
            resource_id = $ResourceId
            role = $Role
            url = $Url
            status = "ERROR"
            content_length = ""
            content_type = ""
            accept_ranges = ""
            range_supported = "FALSE"
            failure_message = $_.Exception.Message
            audit_date = $auditDate
        }
    }
}

$endpointAudit = @(
    Get-HeadAudit -ResourceId "GCST011887_harmonised" -Role "European multiple consecutive miscarriage outcome" -Url $laiskHarmonised
    Get-HeadAudit -ResourceId "GCST011887_harmonised_meta" -Role "GWAS Catalog harmonised metadata" -Url $laiskHarmonisedMeta
    Get-HeadAudit -ResourceId "GCST011887_harmonised_md5" -Role "GWAS Catalog official MD5 list" -Url $laiskHarmonisedMd5
    Get-HeadAudit -ResourceId "GCST011887_original_RM" -Role "Original Laisk RM summary statistics" -Url $laiskOriginal
    Get-HeadAudit -ResourceId "Laisk2020_zip" -Role "Original Laisk archive" -Url $laiskZip
    Get-HeadAudit -ResourceId "QTD000346_all" -Role "GTEx v8 uterus cis-eQTL all associations" -Url $eqtlAll
    Get-HeadAudit -ResourceId "QTD000346_all_tbi" -Role "Tabix index for uterus cis-eQTL" -Url $eqtlTbi
    Get-HeadAudit -ResourceId "QTD000346_cc" -Role "GTEx v8 uterus compact cis-eQTL" -Url $eqtlCompact
    Get-HeadAudit -ResourceId "QTD000346_cc_tbi" -Role "Tabix index for compact uterus cis-eQTL" -Url $eqtlCompactTbi
    Get-HeadAudit -ResourceId "QTD000346_permuted" -Role "GTEx v8 uterus permuted top cis-eQTL table" -Url $eqtlPermuted
    Get-HeadAudit -ResourceId "Mortlock2020_eqtl" -Role "Planned endometrial eQTL" -Url $mortlock
)

$requiredEndpointIds = @(
    "GCST011887_harmonised",
    "GCST011887_harmonised_meta",
    "GCST011887_harmonised_md5",
    "GCST011887_original_RM",
    "Laisk2020_zip",
    "QTD000346_all",
    "QTD000346_all_tbi",
    "QTD000346_cc",
    "QTD000346_cc_tbi",
    "QTD000346_permuted"
)
foreach ($resourceId in $requiredEndpointIds) {
    $auditRow = $endpointAudit |
        Where-Object { $_.resource_id -eq $resourceId } |
        Select-Object -First 1
    if (
        $null -eq $auditRow -or
        $auditRow.status -ne "200" -or
        $auditRow.range_supported -ne "TRUE"
    ) {
        throw "Required remote endpoint failed transport audit: $resourceId"
    }
}

$mortlockAudit = $endpointAudit |
    Where-Object { $_.resource_id -eq "Mortlock2020_eqtl" } |
    Select-Object -First 1
if ($null -ne $mortlockAudit -and $mortlockAudit.status -eq "ERROR") {
    $mortlockAudit.failure_message = "dns_resolution_failed"
}

$endpointAudit |
    Export-Csv -Path (Join-Path $resultsDir "week23_remote_endpoint_audit.csv") `
        -NoTypeInformation -Encoding UTF8

$identityMetaPath = Join-Path $metadataDir "week23_gcst011887_harmonised_meta.yaml"
$identityMd5Path = Join-Path $metadataDir "week23_gcst011887_harmonised_md5sum.txt"
& C:\Windows\System32\curl.exe `
    --ssl-no-revoke --location --retry 5 --retry-all-errors --retry-delay 2 `
    --fail --silent --show-error --max-time 60 `
    --output $identityMetaPath $laiskHarmonisedMeta
if ($LASTEXITCODE -ne 0) {
    throw "GCST011887 harmonised metadata download failed."
}
& C:\Windows\System32\curl.exe `
    --ssl-no-revoke --location --retry 5 --retry-all-errors --retry-delay 2 `
    --fail --silent --show-error --max-time 60 `
    --output $identityMd5Path $laiskHarmonisedMd5
if ($LASTEXITCODE -ne 0) {
    throw "GCST011887 official MD5 list download failed."
}
$identityMeta = Get-Content -LiteralPath $identityMetaPath -Raw
$identityMd5 = Get-Content -LiteralPath $identityMd5Path -Raw
$expectedMd5 = "04589db0976d262d31c54e84f36dcbab"
if ($identityMeta -notmatch "gwas_id:\s*GCST011887") {
    throw "GCST011887 metadata accession check failed."
}
if ($identityMeta -notmatch "Multiple consecutive miscarriage") {
    throw "GCST011887 metadata phenotype check failed."
}
if ($identityMeta -notmatch "genome_assembly:\s*GRCh38") {
    throw "GCST011887 metadata genome build check failed."
}
if ($identityMeta -notmatch "sample_size:\s*150965") {
    throw "GCST011887 metadata sample size check failed."
}
if ($identityMeta -notmatch "sample_ancestry_category:\s*\r?\n\s*-\s*European") {
    throw "GCST011887 metadata ancestry check failed."
}
if ($identityMeta -notmatch "data_file_md5sum:\s*$expectedMd5") {
    throw "GCST011887 metadata MD5 check failed."
}
if ($identityMd5 -notmatch "$expectedMd5\s+33239672-GCST011887-EFO_0006923\.h\.tsv\.gz") {
    throw "GCST011887 MD5 list check failed."
}
$harmonisedAudit = $endpointAudit |
    Where-Object { $_.resource_id -eq "GCST011887_harmonised" } |
    Select-Object -First 1
[pscustomobject]@{
    resource_id = "GCST011887_harmonised"
    gwas_accession = "GCST011887"
    pmid = "33239672"
    phenotype = "Multiple consecutive miscarriage"
    ancestry = "European"
    cases = "750"
    controls = "150215"
    total_samples = "150965"
    genome_build = "GRCh38"
    file_name = "33239672-GCST011887-EFO_0006923.h.tsv.gz"
    remote_bytes = $harmonisedAudit.content_length
    range_supported = $harmonisedAudit.range_supported
    official_md5 = $expectedMd5
    full_file_downloaded = "FALSE"
    identity_status = "metadata_and_md5_verified_file_not_fully_downloaded"
    audit_date = $auditDate
} |
    Export-Csv -Path (Join-Path $resultsDir "week23_gwas_identity_audit.csv") `
        -NoTypeInformation -Encoding UTF8

$metadataPath = Join-Path $metadataDir "week23_eqtl_dataset_metadata_r7.tsv"
& C:\Windows\System32\curl.exe `
    --ssl-no-revoke `
    --location `
    --retry 5 `
    --retry-all-errors `
    --retry-delay 2 `
    --fail `
    --silent `
    --show-error `
    --max-time 60 `
    --output $metadataPath `
    $gtexMetadata
if ($LASTEXITCODE -ne 0) {
    throw "eQTL Catalogue metadata download failed."
}
if (
    -not (Test-Path -LiteralPath $metadataPath) -or
    (Get-Item -LiteralPath $metadataPath).Length -lt 1000
) {
    throw "eQTL Catalogue metadata file is empty or unexpectedly small."
}

$eqtlRawDir = Join-Path $projectRoot "data\raw\eqtl\QTD000346"
New-Item -ItemType Directory -Force -Path $eqtlRawDir | Out-Null
$permutedPath = Join-Path $eqtlRawDir "QTD000346.permuted.tsv.gz"
& C:\Windows\System32\curl.exe `
    --ssl-no-revoke `
    --location `
    --retry 5 `
    --retry-all-errors `
    --retry-delay 2 `
    --fail `
    --silent `
    --show-error `
    --max-time 120 `
    --output $permutedPath `
    $eqtlPermuted
if ($LASTEXITCODE -ne 0) {
    throw "Permuted GTEx uterus eQTL table download failed."
}
$permutedAudit = $endpointAudit |
    Where-Object { $_.resource_id -eq "QTD000346_permuted" } |
    Select-Object -First 1
$permutedBytes = (Get-Item -LiteralPath $permutedPath).Length
if ($permutedBytes -lt 1000) {
    throw "Permuted GTEx uterus eQTL table is unexpectedly small."
}
if (
    $null -ne $permutedAudit -and
    -not [string]::IsNullOrWhiteSpace($permutedAudit.content_length) -and
    $permutedBytes -ne [int64]$permutedAudit.content_length
) {
    throw "Permuted GTEx uterus eQTL table size differs from the server."
}
$permutedSha256 = (Get-FileHash -LiteralPath $permutedPath -Algorithm SHA256).Hash
[pscustomobject]@{
    resource_id = "QTD000346_permuted"
    path = "data/raw/eqtl/QTD000346/QTD000346.permuted.tsv.gz"
    bytes = $permutedBytes
    remote_content_length = $permutedAudit.content_length
    sha256 = $permutedSha256
    download_status = "complete_size_matched"
    audit_date = $auditDate
} |
    Export-Csv -Path (Join-Path $resultsDir "week23_eqtl_input_audit.csv") `
        -NoTypeInformation -Encoding UTF8

$zipTailPath = Join-Path $env:TEMP "week23_laisk_zip_tail.bin"
$zipAudit = $endpointAudit |
    Where-Object { $_.resource_id -eq "Laisk2020_zip" } |
    Select-Object -First 1
if ($null -eq $zipAudit -or [string]::IsNullOrWhiteSpace($zipAudit.content_length)) {
    throw "Laisk ZIP content length is unavailable."
}
$zipLength = [int64]$zipAudit.content_length
$tailLength = [int64]131072
$tailStart = $zipLength - $tailLength

& C:\Windows\System32\curl.exe --ssl-no-revoke -L `
    --retry 5 --retry-all-errors --retry-delay 2 `
    --fail --silent --show-error `
    --range "$tailStart-$($zipLength - 1)" `
    -o $zipTailPath $laiskZip
if ($LASTEXITCODE -ne 0) {
    throw "Laisk ZIP tail range request failed."
}

$bytes = [IO.File]::ReadAllBytes($zipTailPath)
$zipRows = @()
for ($index = 0; $index -le $bytes.Length - 46; $index++) {
    if (
        $bytes[$index] -eq 0x50 -and
        $bytes[$index + 1] -eq 0x4b -and
        $bytes[$index + 2] -eq 0x01 -and
        $bytes[$index + 3] -eq 0x02
    ) {
        $method = [BitConverter]::ToUInt16($bytes, $index + 10)
        $compressed = [BitConverter]::ToUInt32($bytes, $index + 20)
        $uncompressed = [BitConverter]::ToUInt32($bytes, $index + 24)
        $nameLength = [BitConverter]::ToUInt16($bytes, $index + 28)
        $extraLength = [BitConverter]::ToUInt16($bytes, $index + 30)
        $commentLength = [BitConverter]::ToUInt16($bytes, $index + 32)
        $localOffset = [BitConverter]::ToUInt32($bytes, $index + 42)
        if ($index + 46 + $nameLength -le $bytes.Length) {
            $name = [Text.Encoding]::UTF8.GetString(
                $bytes,
                $index + 46,
                $nameLength
            )
            $zipRows += [pscustomobject]@{
                archive = "misc_sumstats.zip"
                entry_name = $name
                compression_method = $method
                compressed_bytes = $compressed
                uncompressed_bytes = $uncompressed
                local_header_offset = $localOffset
                archive_bytes = $zipLength
                range_probe_status = "partial_range_only"
                full_archive_downloaded = "FALSE"
            }
            $index += 45 + $nameLength + $extraLength + $commentLength
        }
    }
}

if ($zipRows.Count -lt 3) {
    throw "Laisk ZIP central directory did not expose the expected entries."
}

$zipRows |
    Export-Csv -Path (Join-Path $resultsDir "week23_laisk_zip_inventory.csv") `
        -NoTypeInformation -Encoding UTF8

Write-Output "Week 23 remote input audit completed"
Write-Output "Endpoint rows: $($endpointAudit.Count)"
Write-Output "Laisk ZIP entries: $($zipRows.Count)"
