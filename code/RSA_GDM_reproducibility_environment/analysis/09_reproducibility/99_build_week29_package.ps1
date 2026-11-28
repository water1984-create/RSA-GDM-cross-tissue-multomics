[CmdletBinding()]
param(
    [string]$Rscript = $(if ($env:RSCRIPT_BIN) { $env:RSCRIPT_BIN } elseif (Test-Path "C:\R\R-4.5.3\bin\Rscript.exe") { "C:\R\R-4.5.3\bin\Rscript.exe" } else { "Rscript" }),
    [string]$Python = $(if ($env:PYTHON_BIN) { $env:PYTHON_BIN } elseif (Test-Path "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe") { "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe" } else { "python" }),
    [switch]$AcceptedArtifactMode
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$script:ProjectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$script:Checks = [System.Collections.Generic.List[object]]::new()

function Resolve-ProjectPath {
    param([Parameter(Mandatory = $true)][string]$Path)
    return [System.IO.Path]::GetFullPath((Join-Path $script:ProjectRoot $Path))
}

function Get-RelativeProjectPath {
    param([Parameter(Mandatory = $true)][string]$Path)
    $root = $script:ProjectRoot.TrimEnd("\") + "\"
    $fullPath = [System.IO.Path]::GetFullPath($Path)
    if (-not $fullPath.StartsWith($root, [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "Path is outside the project root: $fullPath"
    }
    return $fullPath.Substring($root.Length).Replace("\", "/")
}

function Get-Sha256 {
    param([Parameter(Mandatory = $true)][string]$Path)
    return (Get-FileHash -LiteralPath $Path -Algorithm SHA256).Hash.ToUpperInvariant()
}

function Read-Utf8 {
    param([Parameter(Mandatory = $true)][string]$Path)
    return Get-Content -LiteralPath $Path -Raw -Encoding UTF8
}

function Add-Check {
    param(
        [Parameter(Mandatory = $true)][string]$Check,
        [Parameter(Mandatory = $true)]$Expected,
        [Parameter(Mandatory = $true)]$Observed,
        [Parameter(Mandatory = $true)][string]$Category
    )
    $expectedText = if ($null -eq $Expected) { "" } else { [string]$Expected }
    $observedText = if ($null -eq $Observed) { "" } else { [string]$Observed }
    $status = if ($expectedText -ceq $observedText) { "pass" } else { "fail" }
    $script:Checks.Add([pscustomobject][ordered]@{
        check_id = "W29-PKG-{0:D2}" -f ($script:Checks.Count + 1)
        category = $Category
        check = $Check
        expected = $expectedText
        observed = $observedText
        status = $status
    })
}

function Invoke-VersionCommand {
    param(
        [Parameter(Mandatory = $true)][string]$Executable,
        [Parameter(Mandatory = $true)][string[]]$Arguments
    )
    if (-not (Test-Path -LiteralPath $Executable) -and $Executable -notin @("Rscript", "python", "git")) {
        return @("NOT_AVAILABLE")
    }
    $previousErrorActionPreference = $ErrorActionPreference
    try {
        $ErrorActionPreference = "Continue"
        $output = @(& $Executable @Arguments 2>&1 | ForEach-Object { [string]$_ })
        return $output
    } catch {
        return @("NOT_AVAILABLE")
    } finally {
        $ErrorActionPreference = $previousErrorActionPreference
    }
}

function Get-CodeRole {
    param([Parameter(Mandatory = $true)][string]$RelativePath)
    $name = [System.IO.Path]::GetFileName($RelativePath)
    if ($RelativePath -eq "analysis/09_reproducibility/98_verify_week29_reproducibility.ps1") {
        return "week29_clean_room_verifier"
    }
    if ($RelativePath -eq "analysis/09_reproducibility/99_build_week29_package.ps1") {
        return "week29_package_builder"
    }
    if ($name -match "^82_") { return "week25_evidence_grading_stage" }
    if ($name -match "^86_") { return "week26_figure_stage_1_3" }
    if ($name -match "^90_") { return "week27_figure_stage_4_6" }
    if ($name -match "91_compare_week27_png") { return "png_pixel_comparison_tool" }
    if ($name -match "download|fetch|acquisition") { return "data_acquisition" }
    if ($name -match "build_.*signature|build_.*lock") { return "signature_builder" }
    if ($name -match "verify_.*signature") { return "signature_verifier" }
    if ($name -match "verify_.*reproducibility") { return "reproducibility_verifier" }
    return "analysis_script"
}

function Get-StageName {
    param([Parameter(Mandatory = $true)][string]$RelativePath)
    $parts = $RelativePath.Split("/")
    if ($parts.Length -lt 2) { return "unknown" }
    switch ($parts[1]) {
        "00_setup" { return "setup" }
        "01_qc" { return "qc" }
        "02_discovery" { return "discovery" }
        "03_replication" { return "replication" }
        "04_singlecell" { return "singlecell" }
        "05_methylation" { return "methylation" }
        "06_integration" { return "integration" }
        "07_genetics" { return "genetics" }
        "08_paper" { return "paper" }
        "09_reproducibility" { return "reproducibility" }
        default { return $parts[1] }
    }
}

$requiredPaths = @(
    "analysis/09_reproducibility/98_verify_week29_reproducibility.ps1",
    "analysis/09_reproducibility/99_build_week29_package.ps1",
    "analysis/09_reproducibility/100_build_week29_signature.R",
    "analysis/09_reproducibility/101_verify_week29_signature.R",
    "docs/week29_analysis_plan.md",
    "docs/week29_reproducibility_report.md",
    "docs/week29_decision_record.md",
    "docs/week29_human_review_checklist.md",
    "docs/week29_software_environment.md",
    "reproducibility/week29/README.md",
    "reproducibility/week29/run_all.ps1",
    "results/tables/week29_clean_room_comparison.csv",
    "results/tables/week29_reproducibility_check.csv",
    "results/tables/week29_input_integrity.csv",
    "results/tables/week29_run_manifest.csv",
    "results/logs/week29/week29_reproducibility_settings.json"
)

foreach ($relativePath in $requiredPaths) {
    $fullPath = Resolve-ProjectPath $relativePath
    Add-Check "required_file_$($relativePath.Replace('/','_').Replace('.','_'))" "True" ([string](Test-Path -LiteralPath $fullPath -PathType Leaf)) "required_file"
}

$settingsPath = Resolve-ProjectPath "results/logs/week29/week29_reproducibility_settings.json"
$settings = Get-Content -LiteralPath $settingsPath -Raw -Encoding UTF8 | ConvertFrom-Json
$reproducibility = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/week29_reproducibility_check.csv"))
$comparison = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/week29_clean_room_comparison.csv"))
$inputs = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/week29_input_integrity.csv"))
$runManifest = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/week29_run_manifest.csv"))

$exactRows = @($reproducibility | Where-Object { $_.category -eq "exact_sha256" })
$pixelRows = @($reproducibility | Where-Object { $_.category -eq "png_pixel_tolerance" })
$semanticRows = @($reproducibility | Where-Object { $_.category -eq "manifest_semantic_non_png" })
$failedRows = @($reproducibility | Where-Object { $_.status -ne "pass" })
$failedComparisons = @($comparison | Where-Object { $_.status -ne "pass" })

Add-Check "clean_room_runs" "2" ([string]$settings.clean_room_runs) "reproducibility"
Add-Check "artifact_checks" "30" ([string]$reproducibility.Count) "reproducibility"
Add-Check "artifact_failures" "0" ([string]$failedRows.Count) "reproducibility"
Add-Check "comparison_rows" "90" ([string]$comparison.Count) "reproducibility"
Add-Check "comparison_failures" "0" ([string]$failedComparisons.Count) "reproducibility"
Add-Check "exact_artifact_category" "21" ([string]$exactRows.Count) "reproducibility"
Add-Check "pixel_tolerance_category" "8" ([string]$pixelRows.Count) "reproducibility"
Add-Check "semantic_manifest_category" "1" ([string]$semanticRows.Count) "reproducibility"
Add-Check "input_integrity_rows" "43" ([string]$inputs.Count) "provenance"
Add-Check "run_manifest_rows" "76" ([string]$runManifest.Count) "provenance"
Add-Check "pending_review_status" "completed_pending_human_review" ([string]$settings.status) "governance"
Add-Check "week30_gate" "hold_until_week29_human_confirmation" ([string]$settings.week30_gate) "governance"

$evidence = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/main_evidence_table.csv"))
$m3Row = $evidence | Where-Object { $_.evidence_level -eq "E2_INDEPENDENT_DIRECTIONAL_REPLICATION" } | Select-Object -First 1
$m4Row = $evidence | Where-Object { $_.evidence_level -eq "E3_RELIABLE_MECHANISTIC_CONTEXT" } | Select-Object -First 1
$m6Row = $evidence | Where-Object { $_.evidence_level -eq "E4_EXPLORATORY_GENETIC_SUPPORT" } | Select-Object -First 1
$sRow = $evidence | Where-Object { $_.evidence_level -eq "S_CROSS_DISEASE_SHARED_AXIS" } | Select-Object -First 1
$permutation = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/week21_program_permutation_results.csv"))
$m6Decision = @(Import-Csv -LiteralPath (Resolve-ProjectPath "results/tables/week24_m6_decision.csv"))[0]
Add-Check "m3_frozen" "not_met" ([string]$m3Row.overall_status) "evidence_boundary"
Add-Check "m4_frozen" "not_met" ([string]$m4Row.overall_status) "evidence_boundary"
Add-Check "m5_no_passing_program" "0" ([string](@($permutation | Where-Object { ([string]$_.passes_permutation_and_fdr).ToUpperInvariant() -eq "TRUE" }).Count)) "evidence_boundary"
Add-Check "m6_frozen" "not_met_no_robust_colocalization" ([string]$m6Decision.m6_status) "evidence_boundary"
Add-Check "causal_claim_frozen" "not_established" ([string]$m6Decision.causal_claim) "evidence_boundary"
Add-Check "shared_axis_frozen" "not_established" ([string]$sRow.overall_status) "evidence_boundary"

$signatureManifests = @(
    Get-ChildItem -LiteralPath (Resolve-ProjectPath "results/tables") -File -Filter "*_signature_manifest.csv" |
        Where-Object { $_.Name -ne "week29_signature_manifest.csv" } |
        Sort-Object Name
)
$signedRows = 0
$protectedSignedRows = 0
$mutableGovernanceRows = 0
$signedFailures = [System.Collections.Generic.List[string]]::new()
$signatureAuditRows = [System.Collections.Generic.List[object]]::new()
$mutableGovernancePaths = [System.Collections.Generic.HashSet[string]]::new([System.StringComparer]::OrdinalIgnoreCase)
foreach ($mutablePath in @(
    ".gitignore",
    "README.md",
    "access_log.csv",
    "docs/decision_log.md",
    "docs/schedule_baseline_30_32w.md"
)) {
    [void]$mutableGovernancePaths.Add($mutablePath)
}
foreach ($manifest in $signatureManifests) {
    foreach ($row in @(Import-Csv -LiteralPath $manifest.FullName)) {
        $signedRows++
        $manifestPath = ([string]$row.path).Replace("\", "/")
        $artifactPath = Resolve-ProjectPath $manifestPath
        if ($mutableGovernancePaths.Contains($manifestPath)) {
            $mutableGovernanceRows++
            $signatureAuditRows.Add([pscustomobject][ordered]@{
                manifest = $manifest.Name
                path = $manifestPath
                audit_class = "mutable_governance"
                expected_sha256 = [string]$row.sha256
                observed_sha256 = if (Test-Path -LiteralPath $artifactPath -PathType Leaf) { Get-Sha256 $artifactPath } else { "" }
                status = "exempt_by_design"
                reason = "Governance file updated by later accepted weekly signatures"
            })
            continue
        }
        $protectedSignedRows++
        if (-not (Test-Path -LiteralPath $artifactPath -PathType Leaf)) {
            $signedFailures.Add("missing:$($row.path)")
            $signatureAuditRows.Add([pscustomobject][ordered]@{
                manifest = $manifest.Name
                path = $manifestPath
                audit_class = "protected_analysis_artifact"
                expected_sha256 = [string]$row.sha256
                observed_sha256 = ""
                status = "fail_missing"
                reason = "Protected signed artifact is missing"
            })
            continue
        }
        $observedHash = Get-Sha256 $artifactPath
        $hashMatches = $observedHash -eq ([string]$row.sha256).ToUpperInvariant()
        if (-not $hashMatches) {
            $signedFailures.Add("hash:$($row.path)")
        }
        $signatureAuditRows.Add([pscustomobject][ordered]@{
            manifest = $manifest.Name
            path = $manifestPath
            audit_class = "protected_analysis_artifact"
            expected_sha256 = [string]$row.sha256
            observed_sha256 = $observedHash
            status = if ($hashMatches) { "pass" } else { "fail_hash" }
            reason = "Current file must match the historical signature manifest"
        })
    }
}
Add-Check "historical_signed_artifact_rows" "True" ([string]($signedRows -ge 1)) "signature_integrity"
Add-Check "historical_protected_artifact_rows" "583" ([string]$protectedSignedRows) "signature_integrity"
Add-Check "historical_mutable_governance_rows" "14" ([string]$mutableGovernanceRows) "signature_integrity"
Add-Check "historical_protected_artifact_failures" "0" ([string]$signedFailures.Count) "signature_integrity"
$signatureAuditPath = Resolve-ProjectPath "results/tables/week29_historical_signature_audit.csv"
$signatureAuditRows | Export-Csv -LiteralPath $signatureAuditPath -NoTypeInformation -Encoding UTF8

$week29SignatureExists = Test-Path -LiteralPath (Resolve-ProjectPath "docs/week29_signature_record.md")
$week29AcceptanceExists = Test-Path -LiteralPath (Resolve-ProjectPath "docs/week29_acceptance.md")
if ($AcceptedArtifactMode) {
    Add-Check "week29_signature_present" "True" ([string]$week29SignatureExists) "governance"
    Add-Check "week29_acceptance_present" "True" ([string]$week29AcceptanceExists) "governance"
} else {
    Add-Check "week29_signature_absent" "False" ([string]$week29SignatureExists) "governance"
    Add-Check "week29_acceptance_absent" "False" ([string]$week29AcceptanceExists) "governance"
}
$week30Files = @(Get-ChildItem -LiteralPath (Resolve-ProjectPath "docs") -Filter "week30_*" -File -ErrorAction SilentlyContinue)
Add-Check "week30_records_absent" "0" ([string]$week30Files.Count) "governance"

$environmentRows = [System.Collections.Generic.List[object]]::new()
function Add-EnvironmentRow {
    param(
        [string]$Component,
        [string]$Item,
        [string]$Version,
        [string]$PathOrValue,
        [string]$Role,
        [string]$Status,
        [string]$Notes
    )
    $environmentRows.Add([pscustomobject][ordered]@{
        component = $Component
        item = $Item
        version = $Version
        path_or_value = $PathOrValue
        role_in_week29 = $Role
        status = $Status
        notes = $Notes
    })
}

$os = Get-CimInstance Win32_OperatingSystem
$computer = Get-CimInstance Win32_ComputerSystem
$cpu = Get-CimInstance Win32_Processor | Select-Object -First 1
$osBuild = [int]([string]$os.Version).Split(".")[-1]
$osFamily = if ($osBuild -ge 22000) { "Windows 11" } else { "Windows 10" }
Add-EnvironmentRow "operating_system" "Windows" ([string]$os.Version) $osFamily "runtime_host" "observed" "OSArchitecture=$($os.OSArchitecture); localized_caption_excluded"
Add-EnvironmentRow "hardware" "computer_model" "" ([string]$computer.Model) "runtime_host" "observed" "Manufacturer=$($computer.Manufacturer)"
Add-EnvironmentRow "hardware" "physical_memory_bytes" "" ([string]$computer.TotalPhysicalMemory) "runtime_host" "observed" "Read from Win32_ComputerSystem"
Add-EnvironmentRow "hardware" "cpu" "" ([string]$cpu.Name) "runtime_host" "observed" "Cores=$($cpu.NumberOfCores);LogicalProcessors=$($cpu.NumberOfLogicalProcessors)"
Add-EnvironmentRow "powershell" "PowerShell" ([string]$PSVersionTable.PSVersion) ([System.Diagnostics.Process]::GetCurrentProcess().Path) "orchestration" "used" "Runs the clean-room and package scripts"

$rVersionLines = @(Invoke-VersionCommand -Executable $Rscript -Arguments @("-e", "cat(R.version.string)"))
$rVersion = @($rVersionLines | Where-Object { $_ -match "^R version " } | Select-Object -Last 1)
$rPlatformLines = @(Invoke-VersionCommand -Executable $Rscript -Arguments @("-e", "cat(R.version`$platform)"))
$rPlatform = @($rPlatformLines | Where-Object { $_ -match "x86_64|aarch64|i386" } | Select-Object -Last 1)
Add-EnvironmentRow "r" "R" ([string]$rVersion) ([string]$Rscript) "analysis_runtime" "used" "Platform=$rPlatform"

foreach ($rPackageName in @("digest", "jsonlite", "ggplot2", "patchwork", "ggrepel", "scales", "png", "grid", "utils")) {
    $rPackageExpression = "cat(as.character(packageVersion('$rPackageName')))"
    $rPackageLines = @(Invoke-VersionCommand -Executable $Rscript -Arguments @("-e", $rPackageExpression))
    $rPackageVersion = @($rPackageLines | Where-Object { $_ -match "^[0-9][0-9A-Za-z.-]*$" } | Select-Object -Last 1)
    if ($rPackageVersion.Count -eq 0) {
        $rPackageVersion = "NOT_INSTALLED"
    }
    Add-EnvironmentRow "r_package" $rPackageName ([string]$rPackageVersion) "" "analysis_dependency" "observed" "Version read with packageVersion()"
}
Add-Check "r_package_version_rows" "9" ([string](@($environmentRows | Where-Object { $_.component -eq "r_package" }).Count)) "environment"
Add-Check "r_package_missing_versions" "0" ([string](@($environmentRows | Where-Object { $_.component -eq "r_package" -and $_.version -eq "NOT_INSTALLED" }).Count)) "environment"

$pythonVersionLines = @(Invoke-VersionCommand -Executable $Python -Arguments @("-c", "import sys; print(sys.version.split()[0]); print(sys.executable)"))
$pythonVersion = if ($pythonVersionLines.Count -ge 2) { $pythonVersionLines[0] } else { "NOT_AVAILABLE" }
$pythonPath = if ($pythonVersionLines.Count -ge 2) { $pythonVersionLines[1] } else { $Python }
Add-EnvironmentRow "python" "Python" $pythonVersion $pythonPath "provenance_only" $(if ($pythonVersion -eq "NOT_AVAILABLE") { "unavailable" } else { "observed" }) "Not invoked by the final R clean-room chain"

$gitVersionLines = @(Invoke-VersionCommand -Executable "git" -Arguments @("--version"))
$gitVersion = if ($gitVersionLines.Count -gt 0) { $gitVersionLines[-1] } else { "NOT_AVAILABLE" }
Add-EnvironmentRow "git" "Git" $gitVersion "" "version_control" $(if ($gitVersion -eq "NOT_AVAILABLE") { "unavailable" } else { "observed" }) "Repository provenance"
Add-EnvironmentRow "locale" "R_startup_locale_warning" "LC_COLLATE/LC_CTYPE/LC_MONETARY/LC_TIME" "" "diagnostic" "known_nonfatal" "R startup warnings are retained in stage logs; process exit codes remain zero"
Add-EnvironmentRow "scope" "reproduction_scope" "single_machine" $script:ProjectRoot "limitation" "declared" "No independent third-party machine reproduction is claimed"

$environmentPath = Resolve-ProjectPath "results/tables/week29_environment.csv"
$environmentRows | Export-Csv -LiteralPath $environmentPath -NoTypeInformation -Encoding UTF8

$signaturePaths = [System.Collections.Generic.HashSet[string]]::new([System.StringComparer]::OrdinalIgnoreCase)
foreach ($manifest in $signatureManifests) {
    foreach ($row in @(Import-Csv -LiteralPath $manifest.FullName)) {
        [void]$signaturePaths.Add(([string]$row.path).Replace("\", "/"))
    }
}

$codeFiles = @(
    Get-ChildItem -LiteralPath (Resolve-ProjectPath "analysis") -Recurse -File |
        Where-Object { $_.Extension -in @(".R", ".r", ".ps1", ".py") } |
        Sort-Object FullName
)
$codeInventory = foreach ($file in $codeFiles) {
    $relativePath = Get-RelativeProjectPath $file.FullName
    $role = Get-CodeRole $relativePath
    $notes = switch ($role) {
        "week29_clean_room_verifier" { "Week 29 entrypoint; runs 82 -> 86 -> 90 twice in isolated directories" }
        "week29_package_builder" { "Builds environment, inventory, package manifests and package validation" }
        "week25_evidence_grading_stage" { "Frozen clean-room stage 1 of 3" }
        "week26_figure_stage_1_3" { "Frozen clean-room stage 2 of 3" }
        "week27_figure_stage_4_6" { "Frozen clean-room stage 3 of 3" }
        default { "" }
    }
    [pscustomobject][ordered]@{
        path = $relativePath
        stage = Get-StageName $relativePath
        language = switch ($file.Extension.ToLowerInvariant()) { ".r" { "R" } ".ps1" { "PowerShell" } ".py" { "Python" } default { $file.Extension } }
        role = $role
        bytes = $file.Length
        sha256 = Get-Sha256 $file.FullName
        signed_artifact = if ($signaturePaths.Contains($relativePath)) { "TRUE" } else { "FALSE" }
        executable_entrypoint = "TRUE"
        notes = $notes
    }
}
$codeInventoryPath = Resolve-ProjectPath "results/tables/week29_code_inventory.csv"
$codeInventory | Export-Csv -LiteralPath $codeInventoryPath -NoTypeInformation -Encoding UTF8
Add-Check "code_inventory_rows" "True" ([string]($codeInventory.Count -ge 100)) "code_cleanup"

$cacheRows = [System.Collections.Generic.List[object]]::new()
$cacheDirs = @(Get-ChildItem -LiteralPath (Resolve-ProjectPath "analysis") -Recurse -Directory -Filter "__pycache__")
foreach ($cacheDir in $cacheDirs) {
    $cacheFiles = @(Get-ChildItem -LiteralPath $cacheDir.FullName -Recurse -File)
    $cacheRows.Add([pscustomobject][ordered]@{
        path = Get-RelativeProjectPath $cacheDir.FullName
        category = "python_cache"
        file_count = $cacheFiles.Count
        total_bytes = ($cacheFiles | Measure-Object -Property Length -Sum).Sum
        repository_tracking = "ignored_by_gitignore"
        package_action = "excluded_from_reproducibility_package"
        action_reason = "Generated cache, not an analysis input or signed artifact"
    })
}
$cleanupPath = Resolve-ProjectPath "results/tables/week29_cleanup_audit.csv"
$cacheRows | Export-Csv -LiteralPath $cleanupPath -NoTypeInformation -Encoding UTF8
Add-Check "analysis_cache_dirs_not_packaged" "0" ([string](@($cacheRows | Where-Object { $_.package_action -ne "excluded_from_reproducibility_package" }).Count)) "code_cleanup"

$outputManifest = foreach ($row in $reproducibility) {
    $artifactPath = Resolve-ProjectPath ([string]$row.path)
    [pscustomobject][ordered]@{
        artifact_id = $row.artifact_id
        path = $row.path
        comparison_policy = $row.category
        bytes = (Get-Item -LiteralPath $artifactPath).Length
        sha256 = Get-Sha256 $artifactPath
        baseline_vs_run1 = $row.baseline_vs_run1
        baseline_vs_run2 = $row.baseline_vs_run2
        run1_vs_run2 = $row.run1_vs_run2
        status = $row.status
    }
}
$outputManifestPath = Resolve-ProjectPath "reproducibility/week29/outputs_manifest.csv"
$outputManifest | Export-Csv -LiteralPath $outputManifestPath -NoTypeInformation -Encoding UTF8

$inputManifest = foreach ($row in $inputs) {
    [pscustomobject][ordered]@{
        path = $row.path
        role = if ($row.path -match "\.R$") { "stage_script" } else { "frozen_input" }
        bytes = $row.bytes
        sha256 = $row.sha256
        clean_room_required = "TRUE"
    }
}
$inputManifestPath = Resolve-ProjectPath "reproducibility/week29/inputs_manifest.csv"
$inputManifest | Export-Csv -LiteralPath $inputManifestPath -NoTypeInformation -Encoding UTF8

$packageEnvironmentPath = Resolve-ProjectPath "reproducibility/week29/environment/software_versions.csv"
New-Item -ItemType Directory -Path (Split-Path -Parent $packageEnvironmentPath) -Force | Out-Null
$environmentRows | Export-Csv -LiteralPath $packageEnvironmentPath -NoTypeInformation -Encoding UTF8

$packageFiles = @(
    "analysis/09_reproducibility/98_verify_week29_reproducibility.ps1",
    "analysis/09_reproducibility/99_build_week29_package.ps1",
    "analysis/09_reproducibility/100_build_week29_signature.R",
    "analysis/09_reproducibility/101_verify_week29_signature.R",
    "docs/week29_analysis_plan.md",
    "docs/week29_reproducibility_report.md",
    "docs/week29_decision_record.md",
    "docs/week29_human_review_checklist.md",
    "docs/week29_software_environment.md",
    "reproducibility/week29/README.md",
    "reproducibility/week29/run_all.ps1",
    "reproducibility/week29/inputs_manifest.csv",
    "reproducibility/week29/outputs_manifest.csv",
    "reproducibility/week29/environment/software_versions.csv",
    "results/tables/week29_clean_room_comparison.csv",
    "results/tables/week29_reproducibility_check.csv",
    "results/tables/week29_input_integrity.csv",
    "results/tables/week29_run_manifest.csv",
    "results/tables/week29_environment.csv",
    "results/tables/week29_code_inventory.csv",
    "results/tables/week29_cleanup_audit.csv",
    "results/tables/week29_historical_signature_audit.csv",
    "results/logs/week29/week29_reproducibility_settings.json"
)
if ($AcceptedArtifactMode) {
    $packageFiles += @(
        "docs/week29_signature_record.md",
        "docs/week29_acceptance.md"
    )
}
$packageManifest = foreach ($relativePath in $packageFiles) {
    $fullPath = Resolve-ProjectPath $relativePath
    [pscustomobject][ordered]@{
        path = $relativePath
        bytes = (Get-Item -LiteralPath $fullPath).Length
        sha256 = Get-Sha256 $fullPath
    }
}
$packageManifestPath = Resolve-ProjectPath "results/tables/week29_package_manifest.csv"
$packageManifest | Export-Csv -LiteralPath $packageManifestPath -NoTypeInformation -Encoding UTF8

$report = Read-Utf8 (Resolve-ProjectPath "docs/week29_reproducibility_report.md")
Add-Check "report_records_30_of_30" "True" ([string]$report.Contains("30/30")) "documentation"
Add-Check "report_records_21_exact_category" "True" ([string]$report.Contains("21")) "documentation"
Add-Check "report_records_8_png_category" "True" ([string]$report.Contains("8")) "documentation"
Add-Check "report_records_semantic_manifest" "True" ([string]$report.Contains("semantic_manifest_category = 1")) "documentation"
Add-Check "report_records_week30_hold" "True" ([string]$report.Contains("week30 = hold_until_week29_human_confirmation")) "documentation"
Add-Check "report_preserves_m3" "True" ([string]$report.Contains("M3 = not_met")) "documentation"

$validationPath = Resolve-ProjectPath "results/tables/week29_package_validation.csv"
$script:Checks | Export-Csv -LiteralPath $validationPath -NoTypeInformation -Encoding UTF8

$packageSettings = [ordered]@{
    week = 29
    analysis_date = "2026-11-21"
    status = if ($AcceptedArtifactMode) { "completed_formally_accepted" } else { "completed_pending_human_review" }
    week30_gate = if ($AcceptedArtifactMode) { "unlocked_after_week29_acceptance" } else { "hold_until_week29_human_confirmation" }
    reproducibility_artifacts = $reproducibility.Count
    exact_sha256_category = $exactRows.Count
    pixel_tolerance_category = $pixelRows.Count
    semantic_manifest_category = $semanticRows.Count
    actual_exact_sha256_artifacts = @($reproducibility | Where-Object { $_.baseline_vs_run1 -eq "pass" -and $_.baseline_vs_run2 -eq "pass" -and $_.run1_vs_run2 -eq "pass" }).Count
    comparison_rows = $comparison.Count
    input_rows = $inputs.Count
    run_manifest_rows = $runManifest.Count
    code_inventory_rows = $codeInventory.Count
    historical_signed_manifest_rows = $signedRows
    historical_protected_artifact_rows = $protectedSignedRows
    historical_mutable_governance_rows = $mutableGovernanceRows
    historical_protected_artifact_failures = $signedFailures.Count
    package_manifest_rows = $packageManifest.Count
    package_checks = $script:Checks.Count
    package_check_failures = @($script:Checks | Where-Object { $_.status -ne "pass" }).Count
    reproduction_scope = "single_machine_clean_room"
    third_party_reproduction_claimed = $false
}
$packageSettingsPath = Resolve-ProjectPath "results/logs/week29/week29_package_settings.json"
$packageSettings | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $packageSettingsPath -Encoding UTF8

$failures = @($script:Checks | Where-Object { $_.status -ne "pass" })
if ($failures.Count -gt 0) {
    $failures | Format-Table check_id, check, expected, observed -AutoSize | Out-String -Width 260 | Write-Output
    throw "Week 29 package validation failed with $($failures.Count) failure(s)."
}

Write-Output "Week 29 package validation passed: $($script:Checks.Count)/$($script:Checks.Count)"
Write-Output "Code inventory rows: $($codeInventory.Count)"
Write-Output "Historical signed manifest rows verified: $signedRows"
Write-Output "Package manifest rows: $($packageManifest.Count)"
if ($AcceptedArtifactMode) {
    Write-Output "Status: completed_formally_accepted"
    Write-Output "Week 30 gate: unlocked_after_week29_acceptance"
} else {
    Write-Output "Status: completed_pending_human_review"
    Write-Output "Week 30 gate: hold_until_week29_human_confirmation"
}
