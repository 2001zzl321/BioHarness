param(
    [int] $Port = 8766,
    [string] $CellWorkbench,
    [string] $StateDirectory,
    [switch] $NoBrowser
)

$ErrorActionPreference = 'Stop'
if ($Port -lt 1024 -or $Port -gt 65535) { throw 'Choose a local port from 1024 through 65535.' }
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
$baseUri = "http://127.0.0.1:$Port"
$state = if ($StateDirectory) { [IO.Path]::GetFullPath($StateDirectory) } else { Join-Path $env:LOCALAPPDATA 'BioHarness' }
New-Item -ItemType Directory -Path $state -Force | Out-Null
$state = (Resolve-Path -LiteralPath $state).Path

function Test-WorkBench {
    try { Invoke-RestMethod -Uri "$baseUri/api/health" -TimeoutSec 3 } catch { $null }
}

$existing = Test-WorkBench
if ($existing -and $existing.application -ne 'BioHarness') { throw "The local port $Port belongs to another service." }
if (!$existing) {
    $env:BIOHARNESS_STATE = $state
    $env:BIOHARNESS_PORT = $Port.ToString()
    if (!$CellWorkbench) { $CellWorkbench = $env:BIOHARNESS_CELLWORKBENCH }
    if (!$CellWorkbench) { $CellWorkbench = Join-Path (Split-Path -Parent $root) 'CellWorkbench_v0.11' }
    if (Test-Path -LiteralPath (Join-Path $CellWorkbench 'app/runner.py')) {
        $env:BIOHARNESS_RNA_RUNNER = (Resolve-Path -LiteralPath (Join-Path $CellWorkbench 'app/runner.py')).Path
        $env:BIOHARNESS_PYTHON = (Resolve-Path -LiteralPath (Join-Path $CellWorkbench 'runtime/python.exe')).Path
    }
    $runtime = Join-Path $state 'web-python312'
    $python = if ($env:BIOHARNESS_APP_PYTHON) { $env:BIOHARNESS_APP_PYTHON } else { Join-Path $runtime 'Scripts/python.exe' }
    $lock = Join-Path $root 'requirements.lock'
    $stamp = Join-Path $runtime 'requirements.sha256'
    $expected = (Get-FileHash -LiteralPath $lock -Algorithm SHA256).Hash
    if (!(Test-Path -LiteralPath $python)) {
        & py -3.12 -m venv $runtime
        if ($LASTEXITCODE -ne 0) { throw 'Install Python 3.12 x64 and run BioHarness again.' }
    }
    if (!$env:BIOHARNESS_APP_PYTHON -and (!(Test-Path -LiteralPath $stamp) -or
        (Get-Content -LiteralPath $stamp -Raw).Trim() -ne $expected)) {
        & $python -m pip --disable-pip-version-check --timeout 45 --retries 2 install -r $lock
        if ($LASTEXITCODE -ne 0) { throw 'The locked web dependencies could not be installed.' }
        $expected | Set-Content -LiteralPath $stamp -Encoding ascii
    }
    $logs = Join-Path $state 'logs'
    New-Item -ItemType Directory -Path $logs -Force | Out-Null
    Start-Process -FilePath $python -ArgumentList @('-B', '-X', 'utf8', '-m', 'backend.cli', '--port', $Port.ToString()) `
        -WorkingDirectory $root -WindowStyle Hidden -RedirectStandardOutput (Join-Path $logs 'server.stdout.log') `
        -RedirectStandardError (Join-Path $logs 'server.stderr.log') | Out-Null
    $deadline = (Get-Date).AddSeconds(25)
    do {
        Start-Sleep -Milliseconds 400
        $existing = Test-WorkBench
    } while (!$existing -and (Get-Date) -lt $deadline)
    if (!$existing -or $existing.application -ne 'BioHarness') { throw "BioHarness did not start. See $logs." }
}

if (!$NoBrowser) { Start-Process -FilePath $baseUri }
$existing | ConvertTo-Json
