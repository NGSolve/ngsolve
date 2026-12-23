#! /bin/bash
set -e
ulimit -n 1024000 # lower open file limit, seems to affect performance

# This script runs *inside* the manylinux build image (see pip_linux in
# tests/gitlab-ci/pip.yml) and builds one stable ABI wheel (cp312-abi3, runs on
# CPython >= 3.12).

export NETGEN_VERSION=`/opt/python/cp312-cp312/bin/python external_dependencies/netgen/tests/utils.py --get-version --dir=./external_dependencies/netgen`
echo "Netgen version: $NETGEN_VERSION"

rm -rf wheelhouse dist
mkdir -p wheelhouse
export NETGEN_ARCH=avx2

export CCACHE_BASEDIR=$(pwd)
export CCACHE_NOHASHDIR=1
export CCACHE_DIR=${CCACHE_DIR:-$HOME/.ccache}

# build with the oldest supported CPython, the wheel works with all newer ones
export PYDIR="/opt/python/cp312-cp312/bin"
$PYDIR/pip install -U pip requests packaging
# nothing to do if this version is already published on PyPI
$PYDIR/python3 ./tests/utils.py --check-pip --package ngsolve || exit 0

# build netgen in place if this version is not on PyPI, pip picks it up via PIP_FIND_LINKS
NETGEN_WHEELHOUSE=$(pwd)/external_dependencies/netgen/wheelhouse
rm -rf $NETGEN_WHEELHOUSE
if $PYDIR/python3 external_dependencies/netgen/tests/utils.py --check-pip --dir=./external_dependencies/netgen; then
    (cd external_dependencies/netgen && NETGEN_SKIP_UPLOAD=1 ./tests/build_pip.sh)
    export PIP_FIND_LINKS=$NETGEN_WHEELHOUSE
fi

$PYDIR/pip install -U build twine ninja cmake "scikit-build-core>=0.10"
$PYDIR/pip install -U netgen-mesher==$NETGEN_VERSION "ngsolve-openblas==$OPENBLAS_VERSION_PIP"

# Point CMake at the Python prefix for Tcl/Tk discovery and pin the python root
PYPREFIX=$($PYDIR/python3 -c 'import sys; print(sys.prefix)')
export CMAKE_ARGS="-DCMAKE_PREFIX_PATH=${PYPREFIX} -DPython3_ROOT_DIR=${PYPREFIX}"

$PYDIR/python3 -m build --wheel --no-isolation --outdir dist .

ccache -s

# relabel linux_x86_64 -> manylinux (libraries come from the netgen-mesher and ngsolve-openblas wheels)
rename linux_ manylinux_2_28_ dist/ngsolve*-cp312-abi3-*.whl
mv dist/ngsolve*-cp312-abi3-*manylinux*.whl wheelhouse/

# the same wheel must work with every supported CPython
for pyversion in 312 313 314 315
do
    PY="/opt/python/cp${pyversion}-cp${pyversion}/bin/python3"
    [ -x $PY ] || continue
    $PY -m pip install netgen-mesher==$NETGEN_VERSION
    $PY -m pip install --force-reinstall --no-deps wheelhouse/ngsolve*.whl
    $PY -m pip install wheelhouse/ngsolve*.whl
    $PY -c 'import sys, ngsolve; print(sys.version, ngsolve.__version__)'
done

# netgen first since ngsolve pins it, --skip-existing ignores netgen wheels uploaded meanwhile by a netgen pipeline
# (no netgen wheelhouse if netgen's build script found its version on PyPI)
# TWINE_PASSWORD is scoped to ngsolve, netgen-mesher needs its own token (CI variable PYPI_TOKEN_NETGEN)
if [ -d $NETGEN_WHEELHOUSE ]; then
    TWINE_USERNAME=__token__ TWINE_PASSWORD="${PYPI_TOKEN_NETGEN:?not set}" $PYDIR/twine upload --skip-existing $NETGEN_WHEELHOUSE/netgen_mesher*manylinux*.whl
fi
$PYDIR/twine upload --skip-existing wheelhouse/ngsolve*manylinux*.whl
