$ErrorActionPreference = "Stop"

$projectRoot = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$python = "C:\Users\86155\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
$verifier = Join-Path $PSScriptRoot "102_verify_week31_submission.py"

Push-Location $projectRoot
try {
    & $python $verifier
    if ($LASTEXITCODE -ne 0) {
        throw "Week 31 package verification failed with exit code $LASTEXITCODE."
    }
}
finally {
    Pop-Location
}
