$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
Set-Location $projectRoot

$packageName = "hta20transcriptcluster.db"
$packageVersion = "8.8.0"
$packageUrl = "https://mirrors.westlake.edu.cn/bioconductor/packages/3.22/data/annotation/src/contrib/$packageName`_$packageVersion.tar.gz"
$expectedBytes = 3330598
$expectedSha256 = "70680AB930D4290431C312449E0AB6B46F933D55C61012E903BAEFBAAE07A92F"
$archivePath = "data/raw/reference/bioconductor/$packageName`_$packageVersion.tar.gz"

function Assert-Equal {
    param(
        [string]$Name,
        $Expected,
        $Observed
    )

    if ($Expected -ne $Observed) {
        throw "$Name failed: expected $Expected, observed $Observed."
    }
}

$archiveDirectory = Split-Path -Parent $archivePath
if (-not (Test-Path -LiteralPath $archiveDirectory)) {
    New-Item -ItemType Directory -Path $archiveDirectory | Out-Null
}

if (-not (Test-Path -LiteralPath $archivePath)) {
    & curl.exe `
        --fail `
        --location `
        --ssl-no-revoke `
        --retry 3 `
        --retry-delay 2 `
        --connect-timeout 30 `
        --max-time 300 `
        --output $archivePath `
        $packageUrl

    if ($LASTEXITCODE -ne 0) {
        throw "curl failed while downloading $packageName`: exit code $LASTEXITCODE"
    }
}

$archive = Get-Item -LiteralPath $archivePath
Assert-Equal "Archive bytes" $expectedBytes $archive.Length
$archiveSha256 = (Get-FileHash -LiteralPath $archivePath -Algorithm SHA256).Hash
Assert-Equal "Archive SHA256" $expectedSha256 $archiveSha256

$installedVersion = (& Rscript -e "if (requireNamespace('$packageName', quietly = TRUE)) cat(as.character(packageVersion('$packageName'))) else cat('')").Trim()
if ([string]::IsNullOrWhiteSpace($installedVersion)) {
    $libraryPath = (& Rscript -e "cat(.libPaths()[1])").Trim()
    & Rscript -e "install.packages('$($archive.FullName -replace '\\','/')', repos = NULL, type = 'source', lib = '$($libraryPath -replace '\\','/')')"
    if ($LASTEXITCODE -ne 0) {
        throw "Installation failed for $packageName."
    }
    $installedVersion = (& Rscript -e "cat(as.character(packageVersion('$packageName')))").Trim()
}

Assert-Equal "Installed package version" $packageVersion $installedVersion

[pscustomobject]@{
    Package = $packageName
    Version = $installedVersion
    Archive = $archive.FullName
    Bytes = $archive.Length
    SHA256 = $archiveSha256
    Url = $packageUrl
    Status = "ready"
} | Format-List
