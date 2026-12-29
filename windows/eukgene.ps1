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
# Python only knows the certificate authorities that this Windows has met before.
# The server of the Vipsania models may not be among them. These come on top.
if (-not $env:SSL_CERT_FILE) { $env:SSL_CERT_FILE = "$Dir\env\Lib\site-packages\certifi\cacert.pem"; $env:OPENSSL_WIN32_UTF8 = '1' }
Set-Location -LiteralPath (Split-Path $PSScriptRoot)
& "$Dir\env\Scripts\snakemake.exe" @args
exit $LASTEXITCODE
