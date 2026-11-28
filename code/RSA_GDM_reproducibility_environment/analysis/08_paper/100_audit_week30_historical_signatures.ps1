[CmdletBinding()]
param()

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$projectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$manifestDir = Join-Path $projectRoot "results\tables"
$outputPath = Join-Path $manifestDir "week30_historical_signature_audit.csv"
$mutablePaths = @(
    ".gitignore",
    "README.md",
    "access_log.csv",
    "docs/decision_log.md",
    "docs/schedule_baseline_30_32w.md"
)
$rows = [System.Collections.Generic.List[object]]::new()

for ($week = 10; $week -le 29; $week++) {
    $manifestName = "week{0}_signature_manifest.csv" -f $week
    $manifestPath = Join-Path $manifestDir $manifestName
    if (-not (Test-Path -LiteralPath $manifestPath -PathType Leaf)) {
        throw "Historical signature manifest is missing: $manifestPath"
    }
    $entries = @(Import-Csv -LiteralPath $manifestPath)
    foreach ($entry in $entries) {
        $relativePath = ([string]$entry.path).Replace("\", "/")
        $fullPath = [System.IO.Path]::GetFullPath(
            (Join-Path $projectRoot $relativePath.Replace("/", "\"))
        )
        if (-not $fullPath.StartsWith($projectRoot, [System.StringComparison]::OrdinalIgnoreCase)) {
            throw "Historical manifest path escapes project root: $relativePath"
        }
        $isMutable = $mutablePaths -contains $relativePath
        $auditClass = if ($isMutable) {
            "mutable_governance"
        } else {
            "protected_analysis_artifact"
        }
        $reason = if ($isMutable) {
            "Governance file updated by later accepted weekly signatures"
        } else {
            "Current file must match the historical signature manifest"
        }
        $expected = ([string]$entry.sha256).ToUpperInvariant()
        if (-not (Test-Path -LiteralPath $fullPath -PathType Leaf)) {
            $rows.Add([pscustomobject][ordered]@{
                manifest = $manifestName
                path = $relativePath
                audit_class = $auditClass
                expected_sha256 = $expected
                observed_sha256 = ""
                status = "fail_missing"
                reason = $reason
            })
            continue
        }
        $observed = (Get-FileHash -LiteralPath $fullPath -Algorithm SHA256).Hash.ToUpperInvariant()
        $status = if ($isMutable) {
            if ($observed -eq $expected) { "pass" } else { "exempt_by_design" }
        } else {
            if ($observed -eq $expected) { "pass" } else { "fail_hash" }
        }
        $rows.Add([pscustomobject][ordered]@{
            manifest = $manifestName
            path = $relativePath
            audit_class = $auditClass
            expected_sha256 = $expected
            observed_sha256 = $observed
            status = $status
            reason = $reason
        })
    }
}

$rows | Export-Csv -LiteralPath $outputPath -NoTypeInformation -Encoding UTF8
$protected = @($rows | Where-Object { $_.audit_class -eq "protected_analysis_artifact" })
$mutable = @($rows | Where-Object { $_.audit_class -eq "mutable_governance" })
$failures = @($rows | Where-Object { $_.status -in @("fail_missing", "fail_hash") })

Write-Output "Historical signature audit rows: $($rows.Count)"
Write-Output "Protected analysis artifact rows: $($protected.Count)"
Write-Output "Mutable governance rows: $($mutable.Count)"
Write-Output "Protected failures: $($failures.Count)"

if ($rows.Count -ne 628 -or $protected.Count -ne 611 -or $mutable.Count -ne 17) {
    throw "Historical signature audit counts differ from the Week 30 contract."
}
if ($failures.Count -ne 0) {
    throw "One or more protected historical artifacts changed."
}
