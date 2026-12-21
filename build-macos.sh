#!/usr/bin/env bash
#
# build-macos.sh
#
# Native Apple Silicon build. Dependencies go into a self-contained environment
# (default: ../radiant-env), nothing is installed system-wide except micromamba,
# which must already be available (`brew install micromamba`).
#
# Bruker .d support is disabled unless a native library is present at
# ThirdPartyLibs/timsreader/lib/macos-aarch64/libtimsreader.dylib.
# The Thermo .raw helper is not built by this script.

set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

RADIANT_ENV="${RADIANT_ENV:-$(cd .. && pwd)/radiant-env}"
PREFIX="${RADIANT_ENV}/envs/radiant"
SEQAN="${RADIANT_ENV}/seqan24"

if [ ! -d "${PREFIX}" ]; then
    # Arrow is pinned to the version in install-build-deps-ubuntu.sh.
    MAMBA_ROOT_PREFIX="${RADIANT_ENV}" micromamba create -y -n radiant -c conda-forge \
        --strict-channel-priority \
        libarrow=25.0.1 libparquet=25.0.1 qt-main=5.15 libtorch=2.15.0 \
        libboost-devel libxml2-devel ninja cmake zlib bzip2
fi

if [ ! -d "${SEQAN}" ]; then
    mkdir -p "${SEQAN}"
    curl -fsSL https://github.com/seqan/seqan/releases/download/seqan-v2.4.0/seqan-library-2.4.0.tar.xz \
        | tar xJ -C "${SEQAN}" --strip-components=1
fi

export PATH="${PREFIX}/bin:${PATH}"
cmake -S . -B build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER=/usr/bin/clang \
    -DCMAKE_CXX_COMPILER=/usr/bin/clang++ \
    -DCMAKE_PREFIX_PATH="${PREFIX};${SEQAN}" \
    -DSeqAn_DIR="${SEQAN}/share/cmake/seqan" \
    -DCMAKE_BUILD_RPATH="${PREFIX}/lib"
ninja -C build
