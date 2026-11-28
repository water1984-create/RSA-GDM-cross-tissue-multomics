param(
    [string]$OutputDirectory = "data/raw/reference/msigdb/2023.2.Hs"
)

$ErrorActionPreference = "Stop"

$baseUrl = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs"
$files = @(
    "h.all.v2023.2.Hs.symbols.gmt",
    "c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt",
    "c5.go.bp.v2023.2.Hs.symbols.gmt"
)

$resolvedDirectory = [System.IO.Path]::GetFullPath(
    (Join-Path (Get-Location) $OutputDirectory)
)

if (-not (Test-Path -LiteralPath $resolvedDirectory)) {
    New-Item -ItemType Directory -Path $resolvedDirectory | Out-Null
}

$manifest = foreach ($file in $files) {
    $url = "$baseUrl/$file"
    $output = Join-Path $resolvedDirectory $file
    $elapsed = [System.Diagnostics.Stopwatch]::StartNew()
    Invoke-WebRequest -Uri $url -OutFile $output -UseBasicParsing -TimeoutSec 180
    $elapsed.Stop()

    $item = Get-Item -LiteralPath $output
    [pscustomobject]@{
        file = $file
        url = $url
        bytes = $item.Length
        sha256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $output).Hash
        elapsed_seconds = [math]::Round($elapsed.Elapsed.TotalSeconds, 3)
    }
}

$manifest | Format-Table -AutoSize
