# syntax=docker/dockerfile:1.7-labs
FROM ubuntu:25.10 AS builder
ENV DEBIAN_FRONTEND=noninteractive
ENV PYODIDE_VERSION=314.0.8
ENV EMSDK_VERSION=5.0.3
ENV PYTHON_MAJOR=3
ENV PYTHON_MINOR=14
ENV PYTHON_PATCH=2
ENV PYTHON_VERSION=${PYTHON_MAJOR}.${PYTHON_MINOR}.${PYTHON_PATCH}
ARG NJOBS=9
ENV NJOBS=${NJOBS}
RUN apt-get update && apt-get -y upgrade
RUN apt-get update && apt-get -y install \
        nodejs \
        ccache \
        python3-pip \
        python3 \
        git \
        make \
        pkg-config \
        g++ \
        lbzip2 \
        xz-utils \
        autoconf \
        libtool \
        unzip \
        zip \
        xxd \
        wget

WORKDIR /root
RUN git clone https://github.com/emscripten-core/emsdk.git
RUN cd emsdk && ./emsdk install ${EMSDK_VERSION} && ./emsdk activate ${EMSDK_VERSION}
RUN wget https://github.com/pyodide/pyodide/releases/download/${PYODIDE_VERSION}/xbuildenv-${PYODIDE_VERSION}.tar.bz2
RUN tar xvf xbuildenv-${PYODIDE_VERSION}.tar.bz2
RUN ls
RUN mkdir /root/output
WORKDIR /root/output
RUN wget https://github.com/pyodide/pyodide/releases/download/${PYODIDE_VERSION}/pyodide-${PYODIDE_VERSION}.tar.bz2
RUN tar xvf pyodide-${PYODIDE_VERSION}.tar.bz2
# the distribution ships more than one libopenblas archive, extract the one
# referenced by the lock file (that's the one loaded at runtime)
RUN cd pyodide && unzip $(python3 -c "import json; print(json.load(open('pyodide-lock.json'))['packages']['libopenblas']['file_name'])")
RUN cd pyodide && rm -rf *.whl* *.tar
RUN ls pyodide/*.zip | grep -v python_stdlib.zip | xargs rm -f --
RUN ln -s /usr/bin/python3 /usr/bin/python
RUN pip install --break-system-packages "cmake<4" uv
# host python matching the pyodide python, with nanobind for the cross build
RUN uv venv --python ${PYTHON_VERSION} /root/hostpython && uv pip install --python /root/hostpython nanobind==3.1.0

FROM builder AS build_occ
ENV OCC_VERSION 8_0_1
ADD ./tests/gitlab-ci/pyodide/build_opencascade.sh /root/
ADD ./tests/gitlab-ci/pyodide/occ.patch /root/
RUN bash /root/build_opencascade.sh

FROM builder AS build_ngsolve
# the python package version (.devN suffix) depends on the branch name
ARG CI_COMMIT_REF_NAME
COPY --from=build_occ /opt/opencascade /opt/opencascade
RUN mkdir /root/ngsolve_build
WORKDIR /root/ngsolve_build
COPY . /root/ngsolve
COPY tests/gitlab-ci/pyodide/build_in_docker.sh /root/ngsolve/tests/gitlab-ci/pyodide/
RUN --mount=type=cache,target=/ccache/ bash /root/ngsolve/tests/gitlab-ci/pyodide/build_in_docker.sh
RUN rm -f /opt/netgen/python/*/*.a
WORKDIR /opt/netgen/python
RUN zip -r pyngcore.zip pyngcore
RUN zip -r netgen.zip netgen
RUN zip -r ngsolve.zip ngsolve
RUN zip libnanobind.zip libnanobind.so
RUN zip libngcore.zip libngcore.so
RUN zip libnglib.zip libnglib.so

FROM builder
RUN uv tool install twine
ENV PATH=/root/.local/bin:$PATH
COPY --from=build_ngsolve /opt/netgen/python/*.zip /root/output/pyodide
COPY --from=build_ngsolve /opt/netgen/python /root/install
COPY --from=build_ngsolve /root/*.log /root/output/pyodide
COPY --from=build_occ /root/*.log /root/output/pyodide
WORKDIR /root/output/pyodide
# wheels for PyPI, tested by installing them with micropip from a local package index
COPY tests/gitlab-ci/pyodide/make_wheels.py tests/gitlab-ci/pyodide/test_wheels.js /root/
RUN python3 /root/make_wheels.py /root/install /root/output/pyodide /root/output/wheels && rm -rf /root/install
RUN twine check --strict /root/output/wheels/*.whl
RUN mkdir -p /root/index/netgen-mesher /root/index/ngsolve && \
    cp /root/output/wheels/netgen_mesher-*.whl /root/index/netgen-mesher/ && \
    cp /root/output/wheels/ngsolve-*.whl /root/index/ngsolve/ && \
    (python3 -m http.server -d /root/index 8000 > /dev/null 2>&1 &) && sleep 1 && \
    cp /root/test_wheels.js . && node test_wheels.js http://localhost:8000/ && rm test_wheels.js
COPY tests/gitlab-ci/pyodide/generate_repodata.js .
RUN node generate_repodata.js
RUN rm -f *.whl libopenblas.so
COPY tests/gitlab-ci/pyodide/merge.py .
RUN python3 merge.py
RUN cd /root/output/ && tar -cvjSf ngsolve_pyodide_${PYODIDE_VERSION}.tar.bz2 pyodide
