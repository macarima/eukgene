<#
Installs everything eukgene needs on native Windows, without WSL and without
administrator rights. Everything goes into one folder; delete it to uninstall.

  powershell -ExecutionPolicy Bypass -File windows\setup.ps1 -Tools FOLDER

-Tools  folder with the .exe files from windows/native (the "windows-tools"
        artifact of the "Windows tools" workflow)
-Dir    where to install; default %LOCALAPPDATA%\eukgene

Needs a 64-bit Windows computer with at least 16 GB of memory.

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

$needed = 'minimap2', 'miniprot', 'samtools', 'stringtie', 'gffcompare', 'gffread', 'fastp'
$missing = $needed | Where-Object { -not (Test-Path -LiteralPath (Join-Path $Tools "$_.exe")) }
if ($missing) { throw "Not found in ${Tools}: $($missing -join ', ')" }

# The size of the modules: Windows itself reports less than is installed.
$ram = (Get-CimInstance Win32_PhysicalMemory | Measure-Object Capacity -Sum).Sum / 1GB
if ($ram -and $ram -lt 16) { Write-Warning "This computer has $ram GB of memory. eukgene is made for 16 GB or more, so runs may be slow or fail." }

New-Item -ItemType Directory -Force "$Dir\bin" | Out-Null
$Dir = (Resolve-Path -LiteralPath $Dir).ProviderPath

Write-Host '1/5 Tools'
foreach ($t in $needed + 'diamond', 'augustus', 'etraining', 'Red' | Where-Object { Test-Path -LiteralPath (Join-Path $Tools "$_.exe") }) { Copy-Item -LiteralPath (Join-Path $Tools "$t.exe") "$Dir\bin\" -Force }

# Beside bin, where train_augustus.py looks for it.
if (Test-Path -LiteralPath (Join-Path $Tools 'config')) { Copy-Item -LiteralPath (Join-Path $Tools 'config') $Dir -Recurse -Force }

Write-Host '2/5 Python'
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

Write-Host '3/5 Python packages (about 2 GB)'
& $uv pip install --python $py -r "$PSScriptRoot\requirements.txt"; Check 'Installing packages'
& $uv pip install --python $py --no-deps bricks2marble==0.2.0 hidten==1.0.0; Check 'Installing Tiberius libraries'

Write-Host '4/5 Tiberius'
$commit = (Select-String -LiteralPath "$PSScriptRoot\..\config\fork.yaml" -Pattern '^\s+commit:\s*([0-9a-f]{40})').Matches[0].Groups[1].Value
$home_ = "$Dir\Tiberius-$commit"
if (-not (Test-Path -LiteralPath "$home_\tiberius.py")) {
    $zip = "$Dir\tiberius.zip"
    Get-Archive "https://github.com/Gaius-Augustus/Tiberius/archive/$commit.zip" $zip
    Expand-Archive -LiteralPath $zip $Dir -Force
    Remove-Item -LiteralPath $zip
}

# Its code runs from the folder, but it looks up its own version as a package.
& $uv pip install --python $py --no-deps $home_; Check 'Installing Tiberius'

$env:PYTHONUTF8 = '1'
& $py "$home_\tiberius.py" --help | Out-Null; Check 'Starting Tiberius'
& $py -c "import tensorflow, bricks2marble, hidten, snakemake; print('TensorFlow', tensorflow.__version__)"; Check 'The test import'

Write-Host '5/5 Vipsania, for runs with RNA-seq'
$vpy = "$Dir\vipsania\Scripts\python.exe"
if (-not (Test-Path -LiteralPath $vpy)) { & $uv venv --python 3.12 --managed-python "$Dir\vipsania"; Check 'Creating the Vipsania environment' }
& $uv pip install --python $vpy -r "$PSScriptRoot\requirements-vipsania.txt"; Check 'Installing packages for Vipsania'
& $uv pip install --python $vpy --no-deps bricks2marble==0.2.0 hidten==1.0.0 vipsania==1.1.0; Check 'Installing Vipsania'
& "$Dir\vipsania\Scripts\vipsania.exe" annotate --help | Out-Null; Check 'Starting Vipsania'

# Last, so that it only exists when everything above worked.
[IO.File]::WriteAllText("$Dir\tiberius.txt", $home_)
& $uv cache clean --quiet  # 3 GB that only a reinstall would use
Write-Host "Installed in $Dir"
