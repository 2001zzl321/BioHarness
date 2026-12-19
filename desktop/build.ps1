[CmdletBinding()]
param([string]$OutputDirectory = (Join-Path $PSScriptRoot 'build'))

$ErrorActionPreference = 'Stop'
$sdk = '1.0.4370.26'
$expectedHash = '1C0DACAC84B70109B3FD42F90C53A0BA942ABC3A87590D7A4E0CCD86E4A06CF4'
$vendor = Join-Path $PSScriptRoot 'vendor'
$package = Join-Path $vendor "Microsoft.Web.WebView2.$sdk.nupkg"
$packageUrl = "https://api.nuget.org/v3-flatcontainer/microsoft.web.webview2/$sdk/microsoft.web.webview2.$sdk.nupkg"
$compiler = Join-Path $env:WINDIR 'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
if (!(Test-Path -LiteralPath $compiler -PathType Leaf)) { throw '需要 Windows 的 x64 .NET Framework C# 编译器。' }
New-Item -ItemType Directory -Path $vendor,$OutputDirectory -Force | Out-Null
$OutputDirectory = (Resolve-Path -LiteralPath $OutputDirectory).Path
if (!(Test-Path -LiteralPath $package -PathType Leaf)) {
    Invoke-WebRequest -Uri $packageUrl -OutFile $package -TimeoutSec 60
}
if ((Get-FileHash -LiteralPath $package -Algorithm SHA256).Hash -ne $expectedHash) {
    throw 'WebView2 SDK archive SHA-256 did not match the pinned release.'
}

Add-Type -AssemblyName System.IO.Compression.FileSystem
$files = [ordered]@{
    'lib/net462/Microsoft.Web.WebView2.Core.dll' = 'Microsoft.Web.WebView2.Core.dll'
    'lib/net462/Microsoft.Web.WebView2.WinForms.dll' = 'Microsoft.Web.WebView2.WinForms.dll'
    'runtimes/win-x64/native/WebView2Loader.dll' = 'WebView2Loader.dll'
    'LICENSE.txt' = 'WebView2-LICENSE.txt'
    'NOTICE.txt' = 'WebView2-NOTICE.txt'
}
$archive = [IO.Compression.ZipFile]::OpenRead($package)
try {
    foreach ($entryName in $files.Keys) {
        $entry = $archive.GetEntry($entryName)
        if (!$entry) { throw "SDK archive is missing $entryName" }
        [IO.Compression.ZipFileExtensions]::ExtractToFile($entry, (Join-Path $OutputDirectory $files[$entryName]), $true)
    }
} finally { $archive.Dispose() }

$exe = Join-Path $OutputDirectory 'BioHarness.exe'
$manifest = Join-Path $PSScriptRoot 'BioHarness.manifest'
$source = Join-Path $PSScriptRoot 'BioHarnessHost.cs'
$core = Join-Path $OutputDirectory 'Microsoft.Web.WebView2.Core.dll'
$winForms = Join-Path $OutputDirectory 'Microsoft.Web.WebView2.WinForms.dll'
$compilerArgs = @('/nologo', '/target:winexe', '/platform:x64', '/optimize+', '/codepage:65001',
    '/r:System.Drawing.dll', '/r:System.Windows.Forms.dll', '/r:System.Web.Extensions.dll',
    "/r:$core", "/r:$winForms", "/win32manifest:$manifest", "/out:$exe", $source)
& $compiler @compilerArgs
if ($LASTEXITCODE -ne 0) { throw "BioHarness native host compilation failed ($LASTEXITCODE)." }

$metadata = [ordered]@{
    sdk = $sdk; source = $packageUrl; sdk_sha256 = $expectedHash.ToLowerInvariant(); platform = 'Windows x64'
}
$metadata | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $OutputDirectory 'WebView2-provenance.json') -Encoding utf8
Get-Item -LiteralPath $exe
