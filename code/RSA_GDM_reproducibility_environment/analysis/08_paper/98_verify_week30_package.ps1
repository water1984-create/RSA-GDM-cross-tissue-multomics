[CmdletBinding()]
param(
    [string]$Python = $(if ($env:PYTHON_BIN) {
        $env:PYTHON_BIN
    } elseif (Test-Path "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe") {
        "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
    } else {
        "python"
    }),
    [string]$Node = $(if ($env:NODE_BIN) {
        $env:NODE_BIN
    } elseif (Test-Path "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\node\bin\node.exe") {
        "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\node\bin\node.exe"
    } else {
        "node"
    })
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$projectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$auditScript = Join-Path $projectRoot "analysis\08_paper\100_audit_week30_historical_signatures.ps1"
$renderScript = Join-Path $projectRoot "analysis\08_paper\97_verify_week30_xlsx_render.mjs"
$packageVerifier = Join-Path $projectRoot "analysis\08_paper\99_verify_week30_package.py"

foreach ($requiredPath in @($auditScript, $renderScript, $packageVerifier)) {
    if (-not (Test-Path -LiteralPath $requiredPath -PathType Leaf)) {
        throw "Required Week 30 verifier is missing: $requiredPath"
    }
}

& powershell -NoProfile -ExecutionPolicy Bypass -File $auditScript
if ($LASTEXITCODE -ne 0) {
    throw "Week 30 historical signature audit failed."
}

$nodeFull = (Get-Command $Node -ErrorAction Stop).Source
$nodeRoot = Split-Path -Parent (Split-Path -Parent $nodeFull)
$loaderModules = Join-Path $nodeRoot "node_modules"
$projectModules = Join-Path $projectRoot "node_modules"
$createdJunction = $false
if (-not (Test-Path -LiteralPath $loaderModules -PathType Container)) {
    throw "Artifact-tool dependency directory is missing: $loaderModules"
}
if (-not (Test-Path -LiteralPath $projectModules)) {
    New-Item -ItemType Junction -Path $projectModules -Target $loaderModules | Out-Null
    $createdJunction = $true
} else {
    $existingModules = Get-Item -LiteralPath $projectModules -Force
    if (-not ($existingModules.Attributes -band [System.IO.FileAttributes]::ReparsePoint)) {
        throw "Project node_modules exists but is not the expected temporary junction."
    }
}

try {
    & $Node --max-old-space-size=12288 $renderScript --reuse-previews
    if ($LASTEXITCODE -ne 0) {
        throw "Week 30 saved-workbook render verification failed."
    }
} finally {
    if ($createdJunction -and (Test-Path -LiteralPath $projectModules)) {
        [System.IO.Directory]::Delete($projectModules, $false)
    }
}

& $Python $packageVerifier
if ($LASTEXITCODE -ne 0) {
    throw "Week 30 package verification failed."
}

Write-Output "Week 30 package verification passed."
Write-Output "Status: completed_pending_human_review"
Write-Output "Week 31 gate: hold_until_week30_human_confirmation"
