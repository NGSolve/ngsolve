set -e

# Build and upload the macOS stable ABI wheel (cp312-abi3) using cibuildwheel
# (it downloads the CPython runtimes, runs delocate and tests the wheel with all
# CPython versions listed in pyproject.toml).
rm -rf wheelhouse dist

export PATH=/Applications/CMake.app/Contents/bin:$PATH

export CCACHE_BASEDIR=$(pwd)
export CCACHE_NOHASHDIR=1
export CCACHE_DIR=${CCACHE_DIR:-$HOME/.cache/ccache}
# Bound the cache and reset stats; cibuildwheel
# inherits the environment on macOS so these reach the actual build.
if command -v ccache >/dev/null 2>&1; then
  ccache -M ${CCACHE_MAXSIZE:-25G}
  ccache -z
fi

# Netgen version this NGSolve build links against (matching wheel from PyPI).
# Exported so the cibuildwheel before-build step can pin netgen-mesher to it.
export NETGEN_VERSION=`python3 external_dependencies/netgen/tests/utils.py --get-version --dir=./external_dependencies/netgen`
echo "Netgen version: $NETGEN_VERSION"

python3 -m pip install -U pip cibuildwheel twine requests packaging

# build netgen in place if this version is not on PyPI, pip picks it up via PIP_FIND_LINKS
# (cibuildwheel passes the host environment to before-build and the tests on macOS)
NETGEN_WHEELHOUSE=$(pwd)/external_dependencies/netgen/wheelhouse
rm -rf $NETGEN_WHEELHOUSE
if python3 external_dependencies/netgen/tests/utils.py --check-pip --dir=./external_dependencies/netgen; then
    (cd external_dependencies/netgen && NETGEN_SKIP_UPLOAD=1 ./tests/build_pip_mac.sh)
    export PIP_FIND_LINKS=$NETGEN_WHEELHOUSE
fi

CIBW_ENVIRONMENT_PASS_MACOS="NETGEN_VERSION" python3 -m cibuildwheel --platform macos --output-dir wheelhouse
command -v ccache >/dev/null 2>&1 && ccache -s
# netgen first since ngsolve pins it, --skip-existing ignores netgen wheels uploaded meanwhile by a netgen pipeline
# TWINE_PASSWORD is scoped to ngsolve, netgen-mesher needs its own token (CI variable PYPI_TOKEN_NETGEN)
if [ -d $NETGEN_WHEELHOUSE ]; then
    TWINE_USERNAME=__token__ TWINE_PASSWORD="${PYPI_TOKEN_NETGEN:?not set}" python3 -m twine upload --skip-existing $NETGEN_WHEELHOUSE/*.whl
fi
python3 -m twine upload --skip-existing wheelhouse/*.whl
