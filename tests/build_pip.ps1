$ErrorActionPreference = "Stop"

# Build and upload the Windows stable ABI wheel (cp312-abi3, runs on CPython >= 3.12).
#
# We build directly against the python.org installation (C:\Python312) rather
# than via cibuildwheel: NGSolve/Netgen's GUI needs Tcl/Tk + the tcl/tk stub
# libraries and tkinter, none of which are available in the cibuildwheel environments.
function Invoke-Step([scriptblock]$Block) {
    & $Block
    if ($LASTEXITCODE -ne 0) {
        throw "Command failed with exit code ${LASTEXITCODE}: $Block"
    }
}

if (test-path wheelhouse) {
    cmd.exe /c rd /s /q wheelhouse
}

$env:NETGEN_ARCH = "avx2"

$env:CCACHE_BASEDIR = (Get-Location).Path
if (-not $env:CCACHE_DIR) { $env:CCACHE_DIR = "C:\ccache" }

# Netgen version this NGSolve build links against (matching wheel from PyPI)
$netgen_version = (& C:\Python312\python.exe external_dependencies\netgen\tests\utils.py --get-version --dir=.\external_dependencies\netgen)
Write-Host "Netgen version: $netgen_version"

# build with the oldest supported CPython, the wheel works with all newer ones
$pydir = "C:\Python312"
$python = Join-Path $pydir "python.exe"
Invoke-Step { & $python --version }
Invoke-Step { & $python -m pip install -U pip requests packaging }
# nothing to do if this version is already published on PyPI (non-zero = skip)
& $python tests\utils.py --check-pip --package ngsolve
if ($LASTEXITCODE -ne 0) { exit 0 }

# build netgen in place if this version is not on PyPI, pip picks it up via PIP_FIND_LINKS
$netgen_wheelhouse = Join-Path (Get-Location).Path "external_dependencies\netgen\wheelhouse"
if (test-path $netgen_wheelhouse) { cmd.exe /c rd /s /q $netgen_wheelhouse }
& $python external_dependencies\netgen\tests\utils.py --check-pip --dir=.\external_dependencies\netgen
if ($LASTEXITCODE -eq 0) {
    $env:NETGEN_SKIP_UPLOAD = "1"
    Push-Location external_dependencies\netgen
    try { & .\tests\build_pip.ps1 } finally { Pop-Location }
    Remove-Item Env:NETGEN_SKIP_UPLOAD
    $env:PIP_FIND_LINKS = $netgen_wheelhouse
}

# Works around broken packages or dependencies
& $python -m pip uninstall -y bleach requests-toolbelt

Invoke-Step { & $python -m pip install -U build delvewheel "scikit-build-core>=0.10" ninja cmake }
Invoke-Step { & $python -m pip install -U "netgen-mesher==$netgen_version" "ngsolve-openblas==$env:OPENBLAS_VERSION_PIP" }

if (test-path dist) { cmd.exe /c rd /s /q dist }

$prefix = $pydir -replace '\\', '/'
$env:CMAKE_ARGS = "-DCMAKE_PREFIX_PATH=$prefix -DPython3_ROOT_DIR=$prefix"

Invoke-Step { & $python -m build --wheel --no-isolation --outdir dist . }

if (Get-Command ccache -ErrorAction SilentlyContinue) { & ccache -s }

New-Item -ItemType Directory -Force -Path wheelhouse | Out-Null
Get-ChildItem dist\*.whl | ForEach-Object {
    Invoke-Step { & $python -m delvewheel repair --ignore-existing --namespace-pkg "netgen;netgen.libs;netgen.include" --exclude "nglib.dll" --exclude "ngcore.dll" --exclude "nanobind.dll" --exclude "TK*.dll" --exclude "libopenblas*.dll" --exclude "openblas*.dll" -w wheelhouse $_.FullName }
}

# the same wheel must work with every supported CPython
$wheel = (Get-ChildItem wheelhouse\ngsolve*-cp312-abi3-*.whl).FullName
foreach ($testdir in @("C:\Python312", "C:\Python313", "C:\Python314", "C:\Python315")) {
    $testpython = Join-Path $testdir "python.exe"
    if (-not (Test-Path $testpython)) { continue }
    Invoke-Step { & $testpython -m pip install "netgen-mesher==$netgen_version" }
    Invoke-Step { & $testpython -m pip install --force-reinstall --no-deps $wheel }
    Invoke-Step { & $testpython -m pip install $wheel }
    Invoke-Step { & $testpython -c "import sys, ngsolve; print(sys.version, ngsolve.__version__)" }
}

Invoke-Step { & $python -m pip install -U twine requests-toolbelt urllib3 }
# netgen first since ngsolve pins it, --skip-existing ignores netgen wheels uploaded meanwhile by a netgen pipeline
# (no netgen wheelhouse if netgen's build script found its version on PyPI)
# TWINE_PASSWORD is scoped to ngsolve, netgen-mesher needs its own token (CI variable PYPI_TOKEN_NETGEN)
if (test-path $netgen_wheelhouse) {
    if (-not $env:PYPI_TOKEN_NETGEN) { throw "PYPI_TOKEN_NETGEN not set" }
    $twine_username, $twine_password = $env:TWINE_USERNAME, $env:TWINE_PASSWORD
    $env:TWINE_USERNAME, $env:TWINE_PASSWORD = "__token__", $env:PYPI_TOKEN_NETGEN
    try { Invoke-Step { & $python -m twine upload --skip-existing "$netgen_wheelhouse\*.whl" } }
    finally { $env:TWINE_USERNAME, $env:TWINE_PASSWORD = $twine_username, $twine_password }
}
Invoke-Step { & $python -m twine upload --skip-existing wheelhouse\*.whl }
