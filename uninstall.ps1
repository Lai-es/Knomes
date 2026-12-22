# Uninstalls the knomes release installed on Windows.
$ErrorActionPreference = 'Stop'

$appDir = Join-Path $env:LOCALAPPDATA 'knomes'
$userPath = [Environment]::GetEnvironmentVariable('Path', 'User')

if ($userPath) {
    $pathEntries = @($userPath -split ';' | Where-Object { $_ -ine $appDir })
    $newPath = $pathEntries -join ';'
    if ($newPath -cne $userPath) {
        [Environment]::SetEnvironmentVariable('Path', $newPath, 'User')
    }
}

if (Test-Path -LiteralPath $appDir) {
    Remove-Item -LiteralPath $appDir -Recurse -Force
}

Write-Host "Uninstalled knomes"
