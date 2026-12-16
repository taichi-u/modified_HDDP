[CmdletBinding()]
param(
    [string]$JuliaExecutable = ''
)

$ErrorActionPreference = 'Stop'
$projectDirectory = Split-Path -Parent $PSScriptRoot

if (-not $JuliaExecutable) {
    $juliaCommand = Get-Command julia -CommandType Application -ErrorAction SilentlyContinue
    if ($juliaCommand) {
        $JuliaExecutable = $juliaCommand.Source
    } else {
        $juliaupDirectory = Join-Path $env:USERPROFILE '.julia\juliaup'
        $juliaCandidates = @(Get-ChildItem -Path (Join-Path $juliaupDirectory 'julia-*\bin\julia.exe') -ErrorAction SilentlyContinue)
        if ($juliaCandidates.Count -eq 1) {
            $JuliaExecutable = $juliaCandidates[0].FullName
        } else {
            throw 'Specify the Julia executable with -JuliaExecutable (Julia was not found on PATH, or multiple installations exist).'
        }
    }
}

if (-not (Test-Path -LiteralPath $JuliaExecutable -PathType Leaf)) {
    throw "Julia executable not found: $JuliaExecutable"
}
if (-not (Test-Path -LiteralPath (Join-Path $projectDirectory 'Manifest.toml'))) {
    throw 'Resolve this project first with Julia --compiled-modules=no --pkgimages=no --project=. -e "using Pkg; Pkg.instantiate(; allow_autoprecomp=false)".'
}

$previousAutoPrecompile = $env:JULIA_PKG_PRECOMPILE_AUTO
$testExitCode = 1
Push-Location -LiteralPath $projectDirectory
try {
    $env:JULIA_PKG_PRECOMPILE_AUTO = '0'
    Write-Host "Julia: $JuliaExecutable"
    Write-Host 'Running tests without incremental precompilation or native package caches.'
    # Keep Julia's normal numerical compilation settings. Windows security is unchanged.
    & $JuliaExecutable --startup-file=no --compiled-modules=no --pkgimages=no --project=. (Join-Path $PSScriptRoot 'test-windows.jl')
    $testExitCode = $LASTEXITCODE
} finally {
    $env:JULIA_PKG_PRECOMPILE_AUTO = $previousAutoPrecompile
    Pop-Location
}
exit $testExitCode
