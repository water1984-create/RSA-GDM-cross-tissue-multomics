param(
    [int]$MaxRetries = 8,
    [int]$GwasSegmentCount = 32,
    [int]$BatchSize = 10,
    [int]$StallSeconds = 90
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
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
        segment_count = $GwasSegmentCount
    },
    [pscustomobject]@{
        resource_id = "QTD000346_all_tbi"
        url = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000346/QTD000346.all.tsv.gz.tbi"
        path = Join-Path $eqtlDir "QTD000346.all.tsv.gz.tbi"
        expected_bytes = [int64]2146754
        expected_md5 = ""
        segment_count = 4
    }
)

function Assert-PathWithin {
    param(
        [string]$Path,
        [string]$Parent
    )
    $resolvedPath = (Resolve-Path -LiteralPath $Path).Path
    $resolvedParent = (Resolve-Path -LiteralPath $Parent).Path
    if (-not $resolvedPath.StartsWith(
        $resolvedParent,
        [System.StringComparison]::OrdinalIgnoreCase
    )) {
        throw "Path escaped the intended download directory: $resolvedPath"
    }
}

function Add-FilePrefix {
    param(
        [string]$Source,
        [string]$Destination
    )
    if (-not (Test-Path -LiteralPath $Source)) {
        return
    }
    $sourceBytes = (Get-Item -LiteralPath $Source).Length
    if ($sourceBytes -eq 0) {
        Remove-Item -LiteralPath $Source -Force
        return
    }
    if (-not (Test-Path -LiteralPath $Destination)) {
        Move-Item -LiteralPath $Source -Destination $Destination
        return
    }
    $output = [System.IO.File]::Open(
        $Destination,
        [System.IO.FileMode]::Append,
        [System.IO.FileAccess]::Write,
        [System.IO.FileShare]::None
    )
    $input = [System.IO.File]::OpenRead($Source)
    try {
        $input.CopyTo($output)
    }
    finally {
        $input.Dispose()
        $output.Dispose()
    }
    Remove-Item -LiteralPath $Source -Force
}

function Invoke-SegmentedDownload {
    param(
        [string]$ResourceId,
        [string]$Url,
        [string]$Destination,
        [int64]$ExpectedBytes,
        [int]$SegmentCount
    )

    $destinationParent = Split-Path -Parent $Destination
    if (Test-Path -LiteralPath $Destination) {
        $existingBytes = (Get-Item -LiteralPath $Destination).Length
        if ($existingBytes -eq $ExpectedBytes) {
            Write-Output "$ResourceId`: existing size matches"
            return
        }
        if ($existingBytes -gt $ExpectedBytes) {
            throw "$ResourceId`: local file is larger than expected."
        }
        Remove-Item -LiteralPath $Destination -Force
    }

    $segmentRoot = "$Destination.segments_$SegmentCount"
    New-Item -ItemType Directory -Force -Path $segmentRoot | Out-Null
    Assert-PathWithin -Path $segmentRoot -Parent $destinationParent

    $segmentSize = [int64][math]::Ceiling($ExpectedBytes / $SegmentCount)
    $segments = @()
    for ($index = 0; $index -lt $SegmentCount; $index++) {
        $start = [int64]$index * $segmentSize
        $end = [math]::Min(
            ($start + $segmentSize - 1),
            ($ExpectedBytes - 1)
        )
        $partPath = Join-Path $segmentRoot ("part_{0:D2}.bin" -f $index)
        $segments += [pscustomobject]@{
            index = $index
            start = $start
            end = $end
            path = $partPath
            expected_bytes = [int64]($end - $start + 1)
        }
    }

    foreach ($segment in $segments) {
        $legacyTemp = "$($segment.path).download"
        Add-FilePrefix -Source $legacyTemp -Destination $segment.path
        $chunkTemp = "$($segment.path).chunk"
        Add-FilePrefix -Source $chunkTemp -Destination $segment.path
    }

    for ($attempt = 1; $attempt -le $MaxRetries; $attempt++) {
        $pendingSegments = @(
            foreach ($segment in $segments) {
                $haveBytes = if (Test-Path -LiteralPath $segment.path) {
                    (Get-Item -LiteralPath $segment.path).Length
                } else {
                    [int64]0
                }
                if ($haveBytes -gt $segment.expected_bytes) {
                    throw "$ResourceId`: segment larger than expected."
                }
                if ($haveBytes -lt $segment.expected_bytes) {
                    $segment
                }
            }
        )
        if ($pendingSegments.Count -eq 0) {
            break
        }
        Write-Output "$ResourceId`: attempt $attempt, $($pendingSegments.Count) segments remaining"

        for ($batchStart = 0; $batchStart -lt $pendingSegments.Count; $batchStart += $BatchSize) {
            $batchEnd = [math]::Min(
                ($batchStart + $BatchSize - 1),
                ($pendingSegments.Count - 1)
            )
            $batch = @($pendingSegments[$batchStart..$batchEnd])
            $active = @()

            foreach ($segment in $batch) {
                $haveBytes = if (Test-Path -LiteralPath $segment.path) {
                    (Get-Item -LiteralPath $segment.path).Length
                } else {
                    [int64]0
                }
                if ($haveBytes -ge $segment.expected_bytes) {
                    continue
                }
                $resumeStart = [int64]($segment.start + $haveBytes)
                $chunkPath = "$($segment.path).chunk"
                $errorPath = "$($segment.path).curl.err"
                if (Test-Path -LiteralPath $chunkPath) {
                    Remove-Item -LiteralPath $chunkPath -Force
                }
                if (Test-Path -LiteralPath $errorPath) {
                    Remove-Item -LiteralPath $errorPath -Force
                }
                $arguments = @(
                    "-sS",
                    "-L",
                    "--fail",
                    "--ssl-no-revoke",
                    "--connect-timeout", "30",
                    "--speed-limit", "512",
                    "--speed-time", "$StallSeconds",
                    "--max-time", "3600",
                    "--range", "$resumeStart-$($segment.end)",
                    "-o", $chunkPath,
                    $Url
                )
                $process = Start-Process -FilePath $curl `
                    -ArgumentList $arguments `
                    -WindowStyle Hidden `
                    -RedirectStandardError $errorPath `
                    -PassThru
                $active += [pscustomobject]@{
                    process = $process
                    segment = $segment
                    resume_start = $resumeStart
                    chunk_path = $chunkPath
                    error_path = $errorPath
                    last_bytes = [int64]0
                    last_change = Get-Date
                    stalled = $false
                }
            }

            while (@($active | Where-Object { -not $_.process.HasExited }).Count -gt 0) {
                Start-Sleep -Seconds 5
                foreach ($item in $active) {
                    if ($item.process.HasExited) {
                        continue
                    }
                    $currentBytes = if (Test-Path -LiteralPath $item.chunk_path) {
                        (Get-Item -LiteralPath $item.chunk_path).Length
                    } else {
                        [int64]0
                    }
                    if ($currentBytes -gt $item.last_bytes) {
                        $item.last_bytes = $currentBytes
                        $item.last_change = Get-Date
                    } elseif (
                        ((Get-Date) - $item.last_change).TotalSeconds -ge
                            $StallSeconds
                    ) {
                        Stop-Process -Id $item.process.Id -Force -ErrorAction SilentlyContinue
                        $item.stalled = $true
                    }
                }
            }

            foreach ($item in $active) {
                Add-FilePrefix `
                    -Source $item.chunk_path `
                    -Destination $item.segment.path
                $segmentBytes = if (Test-Path -LiteralPath $item.segment.path) {
                    (Get-Item -LiteralPath $item.segment.path).Length
                } else {
                    [int64]0
                }
                if ($segmentBytes -gt $item.segment.expected_bytes) {
                    throw "$ResourceId`: segment exceeded expected size after append."
                }
                if (Test-Path -LiteralPath $item.error_path) {
                    Remove-Item -LiteralPath $item.error_path -Force
                }
                Write-Output (
                    "{0}: segment {1} progress {2}/{3}" -f `
                        $ResourceId,
                        $item.segment.index,
                        $segmentBytes,
                        $item.segment.expected_bytes
                )
            }
        }

        $remaining = @(
        foreach ($segment in $segments) {
                $haveBytes = if (Test-Path -LiteralPath $segment.path) {
                    (Get-Item -LiteralPath $segment.path).Length
                } else {
                    [int64]0
                }
                if ($haveBytes -lt $segment.expected_bytes) {
                    $segment.index
                }
            }
        )
        if ($remaining.Count -eq 0) {
            break
        }
        if ($attempt -eq $MaxRetries) {
            throw "$ResourceId`: segmented download failed after $MaxRetries attempts."
        }
        Write-Output "$ResourceId`: $($remaining.Count) segments incomplete; retrying"
        Start-Sleep -Seconds ([math]::Min(30, 5 * $attempt))
    }

    $parts = @()
    foreach ($segment in $segments) {
        if (-not (Test-Path -LiteralPath $segment.path)) {
            throw "$ResourceId`: missing segment $($segment.index)"
        }
        $actualBytes = (Get-Item -LiteralPath $segment.path).Length
        if ($actualBytes -ne $segment.expected_bytes) {
            throw "$ResourceId`: segment $($segment.index) size mismatch"
        }
        $parts += $segment.path
    }

    $assemblingPath = "$Destination.assembling"
    if (Test-Path -LiteralPath $assemblingPath) {
        Remove-Item -LiteralPath $assemblingPath -Force
    }
    $output = [System.IO.File]::Open(
        $assemblingPath,
        [System.IO.FileMode]::Create,
        [System.IO.FileAccess]::Write,
        [System.IO.FileShare]::None
    )
    try {
        $buffer = New-Object byte[] (8 * 1024 * 1024)
        foreach ($partPath in $parts) {
            $input = [System.IO.File]::OpenRead($partPath)
            try {
                while (($read = $input.Read($buffer, 0, $buffer.Length)) -gt 0) {
                    $output.Write($buffer, 0, $read)
                }
            }
            finally {
                $input.Dispose()
            }
        }
    }
    finally {
        $output.Dispose()
    }

    $assembledBytes = (Get-Item -LiteralPath $assemblingPath).Length
    if ($assembledBytes -ne $ExpectedBytes) {
        throw "$ResourceId`: assembled size mismatch"
    }
    Move-Item -LiteralPath $assemblingPath -Destination $Destination -Force

    Assert-PathWithin -Path $segmentRoot -Parent $destinationParent
    Remove-Item -LiteralPath $segmentRoot -Recurse -Force
    Write-Output "$ResourceId`: download and assembly complete"
}

$auditRows = @()
foreach ($download in $downloads) {
    Invoke-SegmentedDownload `
        -ResourceId $download.resource_id `
        -Url $download.url `
        -Destination $download.path `
        -ExpectedBytes $download.expected_bytes `
        -SegmentCount $download.segment_count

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
    $auditRows += [pscustomobject]@{
        resource_id = $download.resource_id
        path = $download.path.Substring($projectRoot.Length).TrimStart("\", "/") -replace "\\", "/"
        url = $download.url
        bytes = $actualBytes
        expected_bytes = $download.expected_bytes
        md5 = $md5
        expected_md5 = $download.expected_md5
        sha256 = $sha256
        size_status = "pass"
        md5_status = if (
            [string]::IsNullOrWhiteSpace($download.expected_md5)
        ) {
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
