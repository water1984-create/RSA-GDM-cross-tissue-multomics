param(
    [int]$SegmentCount = 64,
    [int]$MaxRetries = 6
)

$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..\..")).Path
$destination = Join-Path $projectRoot "data\raw\genetics\hum0197\hum0197.v20.gwas.v1.zip"
$segmentRoot = Join-Path $projectRoot "data\raw\genetics\hum0197\segments_$SegmentCount"
$accessLog = Join-Path $projectRoot "access_log.csv"
$url = "https://humandbs.dbcls.jp/files/hum0197/hum0197.v20.gwas.v1.zip"
$expectedBytes = 436651520L

if (Test-Path -LiteralPath $destination) {
    $existing = Get-Item -LiteralPath $destination
    if ($existing.Length -eq $expectedBytes) {
        try {
            Add-Type -AssemblyName System.IO.Compression.FileSystem
            $zip = [System.IO.Compression.ZipFile]::OpenRead($destination)
            $entryCount = $zip.Entries.Count
            $zip.Dispose()
            if ($entryCount -gt 0) {
                Write-Output "Complete hum0197 ZIP already present with $entryCount entries; download skipped."
                exit 0
            }
        }
        catch {
            Write-Output "Existing file has expected size but is not yet a valid ZIP; rebuilding."
        }
    }
}

New-Item -ItemType Directory -Path $segmentRoot -Force | Out-Null
$resolvedSegmentRoot = (Resolve-Path -LiteralPath $segmentRoot).Path
$expectedPrefix = (Join-Path $projectRoot "data\raw\genetics\hum0197")
if (-not $resolvedSegmentRoot.StartsWith($expectedPrefix, [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Segment directory escaped the intended hum0197 data directory."
}

$segmentSize = [int64][math]::Ceiling($expectedBytes / $SegmentCount)
$segments = @()
for ($i = 0; $i -lt $SegmentCount; $i++) {
    $start = [int64]$i * $segmentSize
    $end = [math]::Min(($start + $segmentSize - 1), ($expectedBytes - 1))
    $partPath = Join-Path $segmentRoot ("part_{0:D2}.bin" -f $i)
    $expectedPartBytes = [int64]($end - $start + 1)
    $segments += [pscustomobject]@{
        index = $i
        start = $start
        end = $end
        path = $partPath
        expected_bytes = $expectedPartBytes
    }
}

for ($attempt = 1; $attempt -le $MaxRetries; $attempt++) {
    $active = @()
    foreach ($segment in $segments) {
        $haveBytes = [int64]0
        if (Test-Path -LiteralPath $segment.path) {
            $haveBytes = [int64](Get-Item -LiteralPath $segment.path).Length
        }
        if ($haveBytes -gt $segment.expected_bytes) {
            throw "Segment is larger than expected: $($segment.path)"
        }
        if ($haveBytes -eq $segment.expected_bytes) {
            continue
        }

        $resumeStart = [int64]($segment.start + $haveBytes)
        $tempPath = "$($segment.path).download"
        $logPath = "$($segment.path).curl.log"
        if (Test-Path -LiteralPath $tempPath) {
            Remove-Item -LiteralPath $tempPath -Force
        }
        if (Test-Path -LiteralPath $logPath) {
            Remove-Item -LiteralPath $logPath -Force
        }

        $arguments = @(
            "-sS",
            "-L",
            "--fail",
            "--ssl-no-revoke",
            "--connect-timeout", "30",
            "--speed-limit", "1024",
            "--speed-time", "180",
            "--max-time", "3600",
            "--range", "$resumeStart-$($segment.end)",
            "-o", $tempPath,
            $url
        )
        $process = Start-Process -FilePath "curl.exe" `
            -ArgumentList $arguments `
            -WindowStyle Hidden `
            -RedirectStandardOutput "$logPath.out" `
            -RedirectStandardError $logPath `
            -PassThru
        $active += [pscustomobject]@{
            process = $process
            segment = $segment
            have_bytes = $haveBytes
            resume_start = $resumeStart
            temp_path = $tempPath
            log_path = $logPath
        }
    }

    if ($active.Count -eq 0) {
        break
    }

    Write-Output "Attempt $attempt started $($active.Count) segmented downloads."
    $active | ForEach-Object { Wait-Process -Id $_.process.Id -ErrorAction SilentlyContinue }

    $failures = @()
    foreach ($item in $active) {
        $item.process.Refresh()
        $exitCode = $item.process.ExitCode
        $expectedDownloadBytes = [int64]($item.segment.end - $item.resume_start + 1)
        $downloadBytes = [int64]0
        if (Test-Path -LiteralPath $item.temp_path) {
            $downloadBytes = [int64](Get-Item -LiteralPath $item.temp_path).Length
        }
        if ($exitCode -ne 0 -or $downloadBytes -ne $expectedDownloadBytes) {
            $errorText = ""
            if (Test-Path -LiteralPath $item.log_path) {
                $errorText = (Get-Content -LiteralPath $item.log_path -Raw).Trim()
            }
            $failures += "part_$('{0:D2}' -f $item.segment.index):exit_$exitCode;bytes_${downloadBytes}_of_$expectedDownloadBytes;$errorText"
            continue
        }

        if ($item.have_bytes -gt 0) {
            $output = [System.IO.File]::Open(
                $item.segment.path,
                [System.IO.FileMode]::Append,
                [System.IO.FileAccess]::Write,
                [System.IO.FileShare]::None
            )
            $input = [System.IO.File]::OpenRead($item.temp_path)
            try {
                $input.CopyTo($output)
            }
            finally {
                $input.Dispose()
                $output.Dispose()
            }
            Remove-Item -LiteralPath $item.temp_path -Force
        }
        else {
            Move-Item -LiteralPath $item.temp_path -Destination $item.segment.path -Force
        }
        if (Test-Path -LiteralPath $item.log_path) {
            Remove-Item -LiteralPath $item.log_path -Force
        }
        if (Test-Path -LiteralPath "$($item.log_path).out") {
            Remove-Item -LiteralPath "$($item.log_path).out" -Force
        }
    }

    if ($failures.Count -eq 0) {
        break
    }
    if ($attempt -eq $MaxRetries) {
        throw "Segmented download failed after $MaxRetries attempts: $($failures -join ' | ')"
    }
    Write-Output "$($failures.Count) segments incomplete; retrying with byte-range resume."
    Start-Sleep -Seconds ([math]::Min(30, 5 * $attempt))
}

$parts = @()
for ($i = 0; $i -lt $SegmentCount; $i++) {
    $start = [int64]$i * $segmentSize
    $end = [math]::Min(($start + $segmentSize - 1), ($expectedBytes - 1))
    $partPath = Join-Path $segmentRoot ("part_{0:D2}.bin" -f $i)
    $expectedPartBytes = [int64]($end - $start + 1)
    if (-not (Test-Path -LiteralPath $partPath)) {
        throw "Missing segment: $partPath"
    }
    $actualPartBytes = (Get-Item -LiteralPath $partPath).Length
    if ($actualPartBytes -ne $expectedPartBytes) {
        throw "Segment size mismatch for $partPath`: expected $expectedPartBytes, got $actualPartBytes."
    }
    $parts += $partPath
}

$assemblingPath = "$destination.assembling"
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
    $buffer = New-Object byte[] (4 * 1024 * 1024)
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
if ($assembledBytes -ne $expectedBytes) {
    throw "Assembled ZIP size mismatch: expected $expectedBytes, got $assembledBytes."
}

Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [System.IO.Compression.ZipFile]::OpenRead($assemblingPath)
try {
    if ($zip.Entries.Count -eq 0) {
        throw "Assembled ZIP contains no entries."
    }
    $entryNames = @($zip.Entries | ForEach-Object { $_.FullName })
    $entrySizes = @($zip.Entries | ForEach-Object { $_.Length })
}
finally {
    $zip.Dispose()
}

Move-Item -LiteralPath $assemblingPath -Destination $destination -Force

$fileInfo = Get-Item -LiteralPath $destination
$sha256 = (Get-FileHash -LiteralPath $destination -Algorithm SHA256).Hash
$officialMd5 = (Get-FileHash -LiteralPath $destination -Algorithm MD5).Hash

if ($fileInfo.Length -ne $expectedBytes) {
    throw "Final ZIP size mismatch after assembly."
}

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

[pscustomobject]@{
    log_id = ("LOG{0:D4}" -f $nextId)
    timestamp = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ssK")
    axis = "GENETICS"
    accession = "hum0197"
    action = "RPL_outcome_gwas_bundle_segmented"
    url = $url
    http_status = "206"
    bytes = $fileInfo.Length
    sha256 = $sha256
    outcome = "downloaded_and_verified_zip"
    next_action = "parse_schema_and_values"
    operator = "王婧/AI assistant"
    notes = "expected_bytes_match;segments=$SegmentCount;md5=$officialMd5;entries=$($entryNames.Count);files=$($entryNames -join '|');uncompressed_sizes=$($entrySizes -join '|')"
} | Export-Csv -LiteralPath $accessLog -Append -NoTypeInformation -Encoding utf8

$resolvedSegmentRoot = (Resolve-Path -LiteralPath $segmentRoot).Path
$expectedSegmentPrefix = Join-Path $projectRoot "data\raw\genetics\hum0197"
if (-not $resolvedSegmentRoot.StartsWith($expectedSegmentPrefix, [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "Refusing to remove segment directory outside the intended hum0197 data directory."
}
Remove-Item -LiteralPath $resolvedSegmentRoot -Recurse -Force

Write-Output "Downloaded and assembled $($fileInfo.Length) bytes."
Write-Output "SHA256: $sha256"
Write-Output "Entries: $($entryNames -join ', ')"
