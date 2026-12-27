<#
Installs everything eukgene needs on native Windows, without WSL and without
administrator rights. Everything goes into one folder; delete it to uninstall.

  powershell -ExecutionPolicy Bypass -File windows\setup.ps1 -Tools FOLDER

-Tools  folder with the .exe files from windows/native (the "windows-tools"
        artifact of the "Windows tools" workflow)
-Dir    where to install; default %LOCALAPPDATA%\eukgene

Run it again to repair or update. Then use windows\eukgene.ps1.
#>
param(
    [Parameter(Mandatory)] [string]$Tools,
    [string]$Dir = "$env:LOCALAPPDATA\eukgene"
)
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'  # the progress bar slows downloads tenfold in PowerShell 5.1
$UvVersion = '0.14.0'
$UvSha256 = '4599e5fcab7f4eb1c1524c2ead0a95f825971b5d32015cdc22477193b4b7e27f'

function Check($what) { if ($LASTEXITCODE -ne 0) { throw "$what failed with code $LASTEXITCODE" } }
function Get-Archive($url, $to) {
    [Net.ServicePointManager]::SecurityProtocol = 'Tls12'
    Invoke-WebRequest $url -OutFile $to -UseBasicParsing
}

$needed = 'minimap2', 'miniprot', 'samtools', 'stringtie', 'gffcompare', 'gffread', 'Red', 'fastp'
$missing = $needed | Where-Object { -not (Test-Path -LiteralPath (Join-Path $Tools "$_.exe")) }
if ($missing) { throw "Not found in ${Tools}: $($missing -join ', ')" }

New-Item -ItemType Directory -Force "$Dir\bin" | Out-Null
$Dir = (Resolve-Path -LiteralPath $Dir).ProviderPath

Write-Host '1/4 Tools'
foreach ($t in $needed) { Copy-Item -LiteralPath (Join-Path $Tools "$t.exe") "$Dir\bin\" -Force }

Write-Host '2/4 Python'
# uv brings its own Python, so an installed one is neither needed nor changed.
$env:UV_PYTHON_INSTALL_DIR = "$Dir\python"
$env:UV_CACHE_DIR = "$Dir\cache"
$uv = "$Dir\uv\uv.exe"
if (-not (Test-Path -LiteralPath $uv)) {
    $zip = "$Dir\uv.zip"
    Get-Archive "https://github.com/astral-sh/uv/releases/download/$UvVersion/uv-x86_64-pc-windows-msvc.zip" $zip
    if ((Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash -ne $UvSha256) { throw 'uv: the download is damaged' }
    Expand-Archive -LiteralPath $zip "$Dir\uv" -Force
    Remove-Item -LiteralPath $zip
}
$py = "$Dir\env\Scripts\python.exe"
if (-not (Test-Path -LiteralPath $py)) { & $uv venv --python 3.12 --managed-python "$Dir\env"; Check 'Creating the Python environment' }

Write-Host '3/4 Python packages (about 2 GB)'
& $uv pip install --python $py -r "$PSScriptRoot\requirements.txt"; Check 'Installing packages'
& $uv pip install --python $py --no-deps bricks2marble==0.2.0 hidten==1.0.0; Check 'Installing Tiberius libraries'

Write-Host '4/4 Tiberius'
$commit = (Select-String -LiteralPath "$PSScriptRoot\..\config\fork.yaml" -Pattern '^\s+commit:\s*([0-9a-f]{40})').Matches[0].Groups[1].Value
$home_ = "$Dir\Tiberius-$commit"
if (-not (Test-Path -LiteralPath "$home_\tiberius.py")) {
    $zip = "$Dir\tiberius.zip"
    Get-Archive "https://github.com/Gaius-Augustus/Tiberius/archive/$commit.zip" $zip
    Expand-Archive -LiteralPath $zip $Dir -Force
    Remove-Item -LiteralPath $zip
}
# ConvertTo-Json quotes the path and escapes its backslashes, which YAML reads too.
$yaml = "predictors:`n  tiberius:`n    home: $(ConvertTo-Json $home_)`n"
[IO.File]::WriteAllText("$Dir\local.yaml", $yaml)  # UTF-8 without a byte order mark

# Its code runs from the folder, but it looks up its own version as a package.
& $uv pip install --python $py --no-deps $home_; Check 'Installing Tiberius'

$env:PYTHONUTF8 = '1'
& $py "$home_\tiberius.py" --help | Out-Null; Check 'Starting Tiberius'
& $py -c "import tensorflow, bricks2marble, hidten, snakemake; print('TensorFlow', tensorflow.__version__)"; Check 'The test import'
Write-Host "Installed in $Dir"
