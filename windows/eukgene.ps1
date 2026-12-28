<#
Runs the workflow on native Windows after windows\setup.ps1. All arguments go to
Snakemake, for example:

  powershell -ExecutionPolicy Bypass -File windows\eukgene.ps1 --cores 8 annotate

Set EUKGENE_DIR if you installed somewhere other than %LOCALAPPDATA%\eukgene.
#>
$Dir = if ($env:EUKGENE_DIR) { $env:EUKGENE_DIR } else { "$env:LOCALAPPDATA\eukgene" }
if (-not (Test-Path -LiteralPath "$Dir\tiberius.txt")) { Write-Error "Not installed in $Dir. Run windows\setup.ps1 first."; exit 1 }
$env:PATH = "$Dir\bin;$Dir\env\Scripts;$Dir\vipsania\Scripts;$env:PATH"
$env:PYTHONUTF8 = '1'  # the default encoding of Korean Windows is not UTF-8
# Not through --configfile: Snakemake would drop it when you pass your own.
$env:TIBERIUS_HOME = [IO.File]::ReadAllText("$Dir\tiberius.txt")
$env:VIPSANIA_CACHE = "$Dir\vipsania"  # its models, about 100 MB each
Set-Location -LiteralPath (Split-Path $PSScriptRoot)
& "$Dir\env\Scripts\snakemake.exe" @args
exit $LASTEXITCODE
