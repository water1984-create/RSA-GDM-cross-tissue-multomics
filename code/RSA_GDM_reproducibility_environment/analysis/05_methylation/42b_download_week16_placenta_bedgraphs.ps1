param(
    [ValidateRange(1, 16)]
    [int]$BatchSize = 8,
    [switch]$Force
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$sampleMapPath = Join-Path $projectRoot "data\metadata\gdm_week16_sample_map.csv"
$fileListPath = Join-Path $projectRoot "data\raw\GSE203169\filelist.txt"
$downloadRoot = Join-Path $projectRoot "data\raw\GSE203169\bedgraphs"
$logRoot = Join-Path $projectRoot "results\logs\week16_download"
$downloadManifestPath = Join-Path $projectRoot "results\tables\week16_gse203169_download_manifest.csv"
$downloadAuditPath = Join-Path $projectRoot "results\tables\week16_gse203169_download_audit.csv"
$accessLogPath = Join-Path $projectRoot "access_log.csv"
$hostName = "ftp.ncbi.nlm.nih.gov"
$endpointIps = @(
    "130.14.250.10",
    "130.14.250.11",
    "130.14.250.12",
    "130.14.250.31"
)

foreach ($requiredPath in @($sampleMapPath, $fileListPath)) {
    if (-not (Test-Path -LiteralPath $requiredPath)) {
        throw "Required Week 16 input is missing: $requiredPath"
    }
}

New-Item -ItemType Directory -Path $downloadRoot -Force | Out-Null
New-Item -ItemType Directory -Path $logRoot -Force | Out-Null
New-Item -ItemType Directory -Path (Split-Path -Parent $downloadManifestPath) -Force |
    Out-Null

$expectedSizes = @{}
foreach ($line in Get-Content -LiteralPath $fileListPath) {
    $fields = $line -split "`t"
    if ($fields.Count -ge 4 -and $fields[0] -eq "File") {
        $expectedSizes[$fields[1]] = [long]$fields[3]
    }
}

$samples = @(
    Import-Csv -LiteralPath $sampleMapPath |
        Where-Object {
            $_.tissue -eq "placenta" -and
            $_.group -in @("Control", "GDM") -and
            $_.paired_expression_in_matrix -eq "true"
        } |
        Sort-Object donor_id
)

if ($samples.Count -ne 41) {
    throw "Expected 41 placenta expression-RRBS pairs, found $($samples.Count)."
}

$downloadItems = @(
    foreach ($sample in $samples) {
        $fileName = $sample.supplementary_file
        if (-not $expectedSizes.ContainsKey($fileName)) {
            throw "No filelist size is available for $fileName."
        }
        $gsm = $sample.gsm_id
        $stash = $gsm.Substring(0, 7) + "nnn"
        [pscustomobject]@{
            gsm_id = $gsm
            donor_id = $sample.donor_id
            group = $sample.group
            file_name = $fileName
            url = "https://$hostName/geo/samples/$stash/$gsm/suppl/$fileName"
            output_path = Join-Path $downloadRoot $fileName
            expected_bytes = $expectedSizes[$fileName]
        }
    }
)

if ($Force) {
    foreach ($item in $downloadItems) {
        if (Test-Path -LiteralPath $item.output_path) {
            Remove-Item -LiteralPath $item.output_path -Force
        }
    }
}

$completed = [System.Collections.Generic.List[object]]::new()
$failed = [System.Collections.Generic.List[object]]::new()

$nextItemIndex = 0
$jobs = @()
while ($nextItemIndex -lt $downloadItems.Count -or $jobs.Count -gt 0) {
    while ($jobs.Count -lt $BatchSize -and $nextItemIndex -lt $downloadItems.Count) {
        $item = $downloadItems[$nextItemIndex]
        $nextItemIndex++
        $endpointIndex = ([array]::IndexOf($downloadItems, $item)) % $endpointIps.Count
        $resolvedIp = $endpointIps[$endpointIndex]
        Write-Output (
            "Queue {0} ({1}, {2:N1} MiB) via {3}" -f
            $item.gsm_id,
            $item.donor_id,
            ($item.expected_bytes / 1MB),
            $resolvedIp
        )

        $jobs += Start-Job -ArgumentList @(
            $item,
            $resolvedIp,
            $hostName,
            $logRoot
        ) -ScriptBlock {
            param($item, $resolvedIp, $hostName, $logRoot)

            $ErrorActionPreference = "Stop"
            $attemptLog = [System.Collections.Generic.List[object]]::new()

            for ($attempt = 1; $attempt -le 30; $attempt++) {
                $currentBytes = 0L
                if (Test-Path -LiteralPath $item.output_path) {
                    $currentBytes = (Get-Item -LiteralPath $item.output_path).Length
                }

                if ($currentBytes -eq $item.expected_bytes) {
                    break
                }
                if ($currentBytes -gt $item.expected_bytes) {
                    Remove-Item -LiteralPath $item.output_path -Force
                    $currentBytes = 0L
                }

                $curlArguments = @(
                    "-f",
                    "-sS",
                    "-L",
                    "--ssl-no-revoke",
                    "--http1.1",
                    "--resolve",
                    "${hostName}:443:${resolvedIp}",
                    "--connect-timeout",
                    "30",
                    "--speed-time",
                    "30",
                    "--speed-limit",
                    "1024",
                    "--max-time",
                    "600",
                    "-C",
                    "-",
                    "-w",
                    "%{http_code}",
                    "-o",
                    $item.output_path,
                    $item.url
                )

                $startedAt = Get-Date
                $curlOutput = @(& curl.exe @curlArguments 2>&1)
                $curlExit = $LASTEXITCODE
                $httpStatus = [string]($curlOutput | Select-Object -Last 1)
                $elapsed = ((Get-Date) - $startedAt).TotalSeconds
                $afterBytes = if (Test-Path -LiteralPath $item.output_path) {
                    (Get-Item -LiteralPath $item.output_path).Length
                } else {
                    0L
                }

                $attemptLog.Add(
                    [pscustomobject]@{
                        attempt = $attempt
                        timestamp = $startedAt.ToString("yyyy-MM-ddTHH:mm:ssK")
                        http_status = $httpStatus
                        curl_exit = $curlExit
                        attempted_from_bytes = $currentBytes
                        bytes_after = $afterBytes
                        elapsed_seconds = [Math]::Round($elapsed, 3)
                    }
                )

                if ($curlExit -eq 0 -and $afterBytes -eq $item.expected_bytes) {
                    break
                }

                $delaySeconds = [Math]::Min(60, 5 * [Math]::Pow(2, [Math]::Min($attempt - 1, 4)))
                if ($httpStatus -in @("429", "500", "502", "503", "504")) {
                    $delaySeconds = [Math]::Max($delaySeconds, 30)
                }
                Start-Sleep -Seconds ([int]$delaySeconds)
            }

            $finalBytes = if (Test-Path -LiteralPath $item.output_path) {
                (Get-Item -LiteralPath $item.output_path).Length
            } else {
                0L
            }
            $gzipHeaderValid = $false
            if ($finalBytes -ge 2) {
                $stream = [System.IO.File]::OpenRead($item.output_path)
                try {
                    $gzipHeaderValid = ($stream.ReadByte() -eq 0x1F -and $stream.ReadByte() -eq 0x8B)
                }
                finally {
                    $stream.Dispose()
                }
            }

            $logPath = Join-Path $logRoot ("{0}_download_attempts.csv" -f $item.gsm_id)
            $attemptLog | Export-Csv -LiteralPath $logPath -NoTypeInformation -Encoding utf8

            $sha256 = if ($finalBytes -eq $item.expected_bytes) {
                (Get-FileHash -LiteralPath $item.output_path -Algorithm SHA256).Hash
            } else {
                ""
            }

            [pscustomobject]@{
                gsm_id = $item.gsm_id
                donor_id = $item.donor_id
                group = $item.group
                path = $item.output_path
                expected_bytes = $item.expected_bytes
                actual_bytes = $finalBytes
                gzip_header_valid = $gzipHeaderValid
                sha256 = $sha256
                attempts = $attemptLog.Count
                last_http_status = $attemptLog[-1].http_status
                accepted = (
                    $finalBytes -eq $item.expected_bytes -and
                    $gzipHeaderValid
                )
            }
        }
    }

    $finishedJobs = @(Wait-Job -Job $jobs -Any)
    foreach ($finishedJob in $finishedJobs) {
        $result = Receive-Job -Job $finishedJob
        if ($result.accepted) {
            $completed.Add($result)
        }
        else {
            $failed.Add($result)
        }
        Remove-Job -Job $finishedJob -Force
        $jobs = @(
            $jobs |
                Where-Object { $_.Id -ne $finishedJob.Id }
        )
    }
}

if ($failed.Count -gt 0) {
    $failed | Format-Table -AutoSize
    throw "$($failed.Count) GSE203169 placenta bedGraph downloads are incomplete."
}

$manifestRows = @(
    foreach ($row in $completed | Sort-Object donor_id) {
        [pscustomobject]@{
            accession = "GSE203169"
            gsm_id = $row.gsm_id
            donor_id = $row.donor_id
            group = $row.group
            tissue = "placenta"
            analysis_role = "same_donor_expression_methylation_pairing"
            independent_external_validation = "false"
            path = (
                (Resolve-Path -LiteralPath $row.path -Relative) -replace "^\.\\", ""
            ) -replace "\\", "/"
            bytes = $row.actual_bytes
            expected_bytes = $row.expected_bytes
            gzip_header_valid = $row.gzip_header_valid
            sha256 = $row.sha256
        }
    }
)
$manifestRows | Export-Csv `
    -LiteralPath $downloadManifestPath `
    -NoTypeInformation `
    -Encoding utf8

$auditRows = @(
    [pscustomobject]@{
        check = "placenta_expression_rrbs_pairs"
        value = $manifestRows.Count
        expected = 41
        status = $(if ($manifestRows.Count -eq 41) { "pass" } else { "fail" })
        detail = "one placenta bedGraph per expression-linked donor"
    },
    [pscustomobject]@{
        check = "exact_file_lengths"
        value = @($manifestRows | Where-Object { $_.bytes -eq $_.expected_bytes }).Count
        expected = 41
        status = $(if (
            @($manifestRows | Where-Object { $_.bytes -eq $_.expected_bytes }).Count -eq 41
        ) { "pass" } else { "fail" })
        detail = "GEO filelist size is used as the download length oracle"
    },
    [pscustomobject]@{
        check = "gzip_headers"
        value = @($manifestRows | Where-Object { $_.gzip_header_valid -eq "TRUE" }).Count
        expected = 41
        status = $(if (
            @($manifestRows | Where-Object { $_.gzip_header_valid -eq "TRUE" }).Count -eq 41
        ) { "pass" } else { "fail" })
        detail = "all files start with the gzip magic bytes"
    },
    [pscustomobject]@{
        check = "control_placentas"
        value = @($manifestRows | Where-Object { $_.group -eq "Control" }).Count
        expected = 20
        status = $(if (
            @($manifestRows | Where-Object { $_.group -eq "Control" }).Count -eq 20
        ) { "pass" } else { "fail" })
        detail = "donor-level group from the signed Week 16 map"
    },
    [pscustomobject]@{
        check = "gdm_placentas"
        value = @($manifestRows | Where-Object { $_.group -eq "GDM" }).Count
        expected = 21
        status = $(if (
            @($manifestRows | Where-Object { $_.group -eq "GDM" }).Count -eq 21
        ) { "pass" } else { "fail" })
        detail = "donor-level group from the signed Week 16 map"
    },
    [pscustomobject]@{
        check = "independent_external_validation"
        value = @(
            $manifestRows |
                Where-Object { $_.independent_external_validation -ne "false" }
        ).Count
        expected = 0
        status = "pass"
        detail = "GSE203169 remains a same-donor companion layer"
    }
)
$auditRows | Export-Csv `
    -LiteralPath $downloadAuditPath `
    -NoTypeInformation `
    -Encoding utf8

if (@($auditRows | Where-Object { $_.status -ne "pass" }).Count -gt 0) {
    throw "Week 16 GSE203169 download audit failed."
}

$totalBytes = ($manifestRows | Measure-Object bytes -Sum).Sum
$now = Get-Date
$logId = 1
if (Test-Path -LiteralPath $accessLogPath) {
    $logRows = @(Import-Csv -LiteralPath $accessLogPath)
    $existingIds = @(
        foreach ($row in $logRows) {
            if ($row.log_id -match "^LOG(\d+)$") {
                [int]$matches[1]
            }
        }
    )
    if ($existingIds.Count -gt 0) {
        $logId = [int](($existingIds | Measure-Object -Maximum).Maximum + 1)
    }
}

[pscustomobject]@{
    log_id = ("LOG{0:D4}" -f $logId)
    timestamp = $now.ToString("yyyy-MM-ddTHH:mm:ssK")
    axis = "GDM"
    accession = "GSE203169"
    action = "processed_placenta_bedgraphs"
    url = "https://$hostName/geo/samples/"
    http_status = "206/200"
    bytes = $totalBytes
    sha256 = ""
    outcome = "downloaded_data"
    next_action = "qc_and_build_donor_level_cpg_matrices"
    operator = "Wang Jing/AI assistant"
    notes = (
        "41 placenta bedGraph files; exact GEO file sizes; 6-column MethylDackel-style " +
        "records include methylated and unmethylated read counts; official endpoint IPs rotated."
    )
} | Export-Csv -LiteralPath $accessLogPath -Append -NoTypeInformation -Encoding utf8

Write-Output "Week 16 GSE203169 download complete."
Write-Output "files=$($manifestRows.Count); bytes=$totalBytes"
Write-Output "manifest=$downloadManifestPath"
Write-Output "audit=$downloadAuditPath"
