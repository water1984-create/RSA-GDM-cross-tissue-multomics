$ErrorActionPreference = "Stop"
Set-StrictMode -Version Latest

$projectRoot = (Get-Location).Path
$manifestPath = Join-Path $projectRoot "results/tables/week18_download_manifest.csv"
$auditPath = Join-Path $projectRoot "results/tables/week18_download_audit.csv"
$logDir = Join-Path $projectRoot "results/logs/week18"

$downloads = @(
    [pscustomobject]@{
        dataset = "GSE198700"
        kind = "series_matrix"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198700/matrix/GSE198700_series_matrix.txt.gz"
        relative_path = "data/raw/GSE198700/GSE198700_series_matrix.txt.gz"
    },
    [pscustomobject]@{
        dataset = "GSE198700"
        kind = "signal_intensity"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198700/suppl/GSE198700_unmethylated_methylated_signal_intensity.txt.gz"
        relative_path = "data/raw/GSE198700/GSE198700_unmethylated_methylated_signal_intensity.txt.gz"
    },
    [pscustomobject]@{
        dataset = "GSE43256"
        kind = "series_matrix"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43256/matrix/GSE43256_series_matrix.txt.gz"
        relative_path = "data/raw/GSE43256/GSE43256_series_matrix.txt.gz"
    },
    [pscustomobject]@{
        dataset = "GSE43256"
        kind = "signal_intensity"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43256/suppl/GSE43256_methylated_unmethylated_signals.txt.gz"
        relative_path = "data/raw/GSE43256/GSE43256_methylated_unmethylated_signals.txt.gz"
    },
    [pscustomobject]@{
        dataset = "GSE113600"
        kind = "series_matrix"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113600/matrix/GSE113600_series_matrix.txt.gz"
        relative_path = "data/raw/GSE113600/GSE113600_series_matrix.txt.gz"
    },
    [pscustomobject]@{
        dataset = "GSE113600"
        kind = "signals"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113600/suppl/GSE113600_signals.csv.gz"
        relative_path = "data/raw/GSE113600/GSE113600_signals.csv.gz"
    },
    [pscustomobject]@{
        dataset = "GPL13534"
        kind = "platform_annotation"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534&targ=self&form=text&view=brief"
        relative_path = "data/raw/reference/geo/GPL13534_platform.txt"
    },
    [pscustomobject]@{
        dataset = "GPL8490"
        kind = "platform_annotation"
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL8490&targ=self&form=text&view=brief"
        relative_path = "data/raw/reference/geo/GPL8490_platform.txt"
    },
    [pscustomobject]@{
        dataset = "GPL13534"
        kind = "platform_manifest"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13534/suppl/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"
        relative_path = "data/raw/reference/geo/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"
    },
    [pscustomobject]@{
        dataset = "GPL8490"
        kind = "platform_manifest"
        url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL8nnn/GPL8490/suppl/GPL8490_HumanMethylation27_270596_v.1.2.csv.gz"
        relative_path = "data/raw/reference/geo/GPL8490_HumanMethylation27_270596_v.1.2.csv.gz"
    }
)

New-Item -ItemType Directory -Force -Path $logDir | Out-Null
New-Item -ItemType Directory -Force -Path (Split-Path $manifestPath) | Out-Null

$manifestRows = foreach ($item in $downloads) {
    $target = Join-Path $projectRoot $item.relative_path
    New-Item -ItemType Directory -Force -Path (Split-Path $target) | Out-Null

    $attempt = 0
    $downloaded = (Test-Path $target) -and ((Get-Item $target).Length -gt 0)
    while (-not $downloaded -and $attempt -lt 3) {
        $attempt += 1
        try {
            Invoke-WebRequest `
                -UseBasicParsing `
                -Uri $item.url `
                -OutFile $target `
                -TimeoutSec 300
            if ((Test-Path $target) -and ((Get-Item $target).Length -gt 0)) {
                $downloaded = $true
            }
        }
        catch {
            if ($attempt -ge 3) {
                throw "Download failed after 3 attempts: $($item.url)"
            }
            Start-Sleep -Seconds (3 * $attempt)
        }
    }

    $file = Get-Item $target
    [pscustomobject]@{
        dataset = $item.dataset
        kind = $item.kind
        url = $item.url
        relative_path = $item.relative_path
        bytes = $file.Length
        sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $target).Hash
        downloaded_at = (Get-Date).ToString("yyyy-MM-ddTHH:mm:ssK")
    }
}

$manifestRows |
    Export-Csv -LiteralPath $manifestPath -NoTypeInformation -Encoding utf8

$auditRows = foreach ($row in $manifestRows) {
    [pscustomobject]@{
        dataset = $row.dataset
        check = "download_nonempty_sha256"
        value = "$($row.bytes):$($row.sha256)"
        status = if ($row.bytes -gt 0 -and $row.sha256.Length -eq 64) { "pass" } else { "fail" }
    }
}

$auditRows |
    Export-Csv -LiteralPath $auditPath -NoTypeInformation -Encoding utf8

$failed = @($auditRows | Where-Object { $_.status -ne "pass" })
if ($failed.Count -gt 0) {
    throw "Week 18 download audit failed."
}

Write-Output "Week 18 downloads completed: $($manifestRows.Count) files"
Write-Output "Manifest: $manifestPath"
