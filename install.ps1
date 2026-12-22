# Installs the latest knomes release on Windows.
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'

$baseUrl = 'https://github.com/Lai-es/Knomes/releases/latest/download'
$appDir = Join-Path $env:LOCALAPPDATA 'knomes'
New-Item -ItemType Directory -Force -Path $appDir | Out-Null

foreach ($file in 'knomes.jar', 'knomes.bat') {
    Write-Host "Downloading $file ..."
    Invoke-WebRequest -UseBasicParsing -Uri "$baseUrl/$file" -OutFile (Join-Path $appDir $file)
}

$userPath = [Environment]::GetEnvironmentVariable('Path', 'User')
if (($userPath -split ';') -notcontains $appDir) {
    $newPath = (@($userPath, $appDir) | Where-Object { $_ }) -join ';'
    [Environment]::SetEnvironmentVariable('Path', $newPath, 'User')
    Write-Host "Added $appDir to your PATH. Open a new terminal."
}
Write-Host "Installed knomes to $appDir"
