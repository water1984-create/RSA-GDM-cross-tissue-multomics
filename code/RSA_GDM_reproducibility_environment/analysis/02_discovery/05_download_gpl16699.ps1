param(
    [string]$OutputPath = "data/raw/GSE165004/GPL16699_platform_full.txt"
)

$ErrorActionPreference = "Stop"

$url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL16699&targ=self&form=text&view=full"
$resolvedOutput = [System.IO.Path]::GetFullPath((Join-Path (Get-Location) $OutputPath))
$parent = Split-Path -Parent $resolvedOutput

if (-not (Test-Path -LiteralPath $parent)) {
    New-Item -ItemType Directory -Path $parent | Out-Null
}

$handler = [System.Net.Http.HttpClientHandler]::new()
$client = [System.Net.Http.HttpClient]::new($handler)
$client.Timeout = [TimeSpan]::FromMinutes(8)

try {
    $response = $client.GetAsync(
        $url,
        [System.Net.Http.HttpCompletionOption]::ResponseHeadersRead
    ).GetAwaiter().GetResult()
    $response.EnsureSuccessStatusCode()

    $stream = $response.Content.ReadAsStreamAsync().GetAwaiter().GetResult()
    $reader = [System.IO.StreamReader]::new($stream, [System.Text.Encoding]::UTF8)
    $writer = [System.IO.StreamWriter]::new(
        $resolvedOutput,
        $false,
        [System.Text.UTF8Encoding]::new($false)
    )

    $lineCount = 0
    $foundTable = $false
    $foundEnd = $false

    try {
        while ($null -ne ($line = $reader.ReadLine())) {
            $writer.WriteLine($line)
            $lineCount++

            if ($line -eq "!platform_table_begin") {
                $foundTable = $true
            }
            if ($line -eq "!platform_table_end") {
                $foundEnd = $true
                break
            }
        }
    }
    finally {
        $writer.Dispose()
        $reader.Dispose()
        $stream.Dispose()
    }

    if (-not $foundTable -or -not $foundEnd) {
        throw "Platform table markers were not found in the downloaded response."
    }

    $item = Get-Item -LiteralPath $resolvedOutput
    [pscustomobject]@{
        Url = $url
        Output = $item.FullName
        Bytes = $item.Length
        Lines = $lineCount
        TableBegin = $foundTable
        TableEnd = $foundEnd
        SHA256 = (Get-FileHash -Algorithm SHA256 -LiteralPath $resolvedOutput).Hash
    } | Format-List
}
finally {
    $response.Dispose()
    $client.Dispose()
}
