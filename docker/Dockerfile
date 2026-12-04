# The NIS runtime image: pynis, the nis programs and the data of one library.
#
# The data is processed before the build (processing/process.py), and docker/build_image.py gives it to the
# build as the named context "nisdata". The context is a folder with these files:
#
#     decay.dec        the decay data (required)
#     reactions.reac   the reaction data, ENDF (optional, for decay only images leave it out)
#     yields.nfy       the neutron induced fission yields (optional)
#     yields.sfy       the spontaneous fission yields (optional)
#     library.json     the names of the libraries, written by build_image.py
#
# The reaction data is turned into the binary cache (.nisreac) in the build, with the nis_cache of the same
# build, so the cache version and the byte order are always correct for the image.
#
# Build with docker/build_image.py, or by hand:
#
#     docker build -f docker/Dockerfile --build-context nisdata=<folder> -t nis:<reactions>-<decay> .

ARG UBUNTU_VERSION=24.04

# ---- build: the C++ dependencies, python (uv), the pynis wheel and the nis programs ----
FROM ubuntu:${UBUNTU_VERSION} AS build

# the python version of the image (uv downloads it, the same as .python-version for a local build)
ARG PYTHON_VERSION=3.14

RUN apt-get update \
    && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        build-essential cmake git ca-certificates python3-venv \
    && rm -rf /var/lib/apt/lists/*

# uv, then python and a virtual env in /opt (the runtime stage copies both)
ENV UV_PYTHON_INSTALL_DIR=/opt/python UV_LINK_MODE=copy UV_NO_CACHE=1
RUN python3 -m venv /opt/uv && /opt/uv/bin/pip install --no-cache-dir uv \
    && /opt/uv/bin/uv python install "${PYTHON_VERSION}" \
    && /opt/uv/bin/uv venv --python "${PYTHON_VERSION}" /opt/venv

WORKDIR /src

# the dependencies first: this layer changes only when the script changes
COPY docker/setup_local_deps.sh docker/setup_local_deps.sh
RUN bash docker/setup_local_deps.sh && rm -rf dependencies/*/.git

COPY CMakeLists.txt pyproject.toml .VERSION README.md ./
COPY src src

# the nis programs (nis, nis_cache), with no tests and no python module
RUN cmake -S . -B build/tools -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF -DBUILD_PY_API=OFF \
    && cmake --build build/tools -j "$(nproc)"

# pynis (pyproject.toml builds only the python module), with numpy and scipy, into /opt/venv
RUN /opt/uv/bin/uv pip install --compile-bytecode --python /opt/venv/bin/python .

# the HTTP API
COPY api api
RUN /opt/uv/bin/uv pip install --compile-bytecode --python /opt/venv/bin/python ./api

# ---- data: the reaction cache, made with the nis_cache of this build ----
FROM build AS data

COPY --from=nisdata . /in/
RUN set -eu; mkdir -p /data; \
    test -f /in/decay.dec || { echo "decay.dec is not in the data context" >&2; exit 1; }; \
    test -f /in/library.json || { echo "library.json is not in the data context" >&2; exit 1; }; \
    cp /in/decay.dec /in/library.json /data/; \
    for f in yields.nfy yields.sfy; do if [ -f "/in/$f" ]; then cp "/in/$f" /data/; fi; done; \
    if [ -f /in/reactions.reac ]; then \
        build/tools/bin/nis_cache --reaction-data /in/reactions.reac --output /data/reactions.nisreac; \
    fi; \
    ls -la /data

# ---- runtime: python, pynis, the programs and the data ----
FROM ubuntu:${UBUNTU_VERSION} AS runtime

RUN useradd --create-home --uid 1001 nis \
    && mkdir -p /var/lib/nis && chown nis:nis /var/lib/nis

# the data before the code: the data layer is the large one, and it does not change when only the code changes
COPY --from=data /data /opt/nis/data

COPY --from=build /opt/python /opt/python
COPY --from=build /opt/venv /opt/venv
COPY --from=build /src/build/tools/bin/nis /src/build/tools/bin/nis_cache /usr/local/bin/

ENV PATH=/opt/venv/bin:$PATH \
    NIS_DATA_DIR=/opt/nis/data \
    NIS_DECAY_DATA=/opt/nis/data/decay.dec \
    NIS_REACTION_DATA=/opt/nis/data/reactions.nisreac \
    NIS_FISSION_YIELDS=/opt/nis/data/yields.nfy \
    NIS_SPONTANEOUS_YIELDS=/opt/nis/data/yields.sfy \
    NIS_DATABASE_URL=sqlite:////var/lib/nis/runs.db \
    NIS_WORKERS=1 \
    PYTHONUNBUFFERED=1

USER nis
WORKDIR /home/nis

# the database of runs (SQLite): keep it in a volume
VOLUME /var/lib/nis
EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=5s --start-period=30s \
    CMD ["python", "-c", "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/health', timeout=4)"]

# the HTTP API: one uvicorn process (the queue of runs is in it), NIS_WORKERS calculations at the same time
CMD ["uvicorn", "--factory", "nisapi.app:create_app", "--host", "0.0.0.0", "--port", "8000"]
