#!/bin/bash
# Fully static build of rovaca for x86-64 Linux (no root required).
#
# Produces a single self-contained binary at build/bin/rovaca that runs on any
# x86-64 Linux with kernel >= 3.2 and a CPU with AVX2 (AVX-512 preferred),
# regardless of the host glibc version.
#
# Dependencies are fetched/built into third_lib/static-deps (not committed).
set -e
ROOT="$(cd "$(dirname "$0")" && pwd)"
DEPS="${DEPS_DIR:-$ROOT/third_lib/static-deps}"
BUILD_DIR="${BUILD_DIR:-$ROOT/build}"
JOBS="$(nproc)"
MAKE_ARGS=(-j"$JOBS")
if make --help 2>/dev/null | grep -q -- '--jobserver-style'; then
    MAKE_ARGS+=(--jobserver-style=pipe)
fi
mkdir -p "$DEPS/lib" "$DEPS/include" "$DEPS/src" "$DEPS/tmp"
export TMPDIR="${TMPDIR:-$DEPS/tmp}"

# ---- 1. zlib / bzip2 / xz / boost.program_options static libs + headers ----
if [ ! -f "$DEPS/lib/libz.a" ] || [ ! -f "$DEPS/lib/libboost_program_options.a" ]; then
    if command -v apt-get >/dev/null 2>&1; then
        echo ">> fetching static deps via apt download (no root needed)"
        cd "$DEPS/src"
        APT_OPTS=()
        if ! apt-cache show zlib1g-dev >/dev/null 2>&1; then
            mkdir -p "$DEPS/tmp/apt/lists/partial" "$DEPS/tmp/apt/cache/archives/partial"
            APT_OPTS=(-o "Dir::State::lists=$DEPS/tmp/apt/lists" -o "Dir::Cache=$DEPS/tmp/apt/cache" -o "Debug::NoLocking=1")
            apt-get "${APT_OPTS[@]}" update
        fi
        BOOST_PO_PKG=$(apt-cache "${APT_OPTS[@]}" depends libboost-program-options-dev 2>/dev/null | awk '/Depends: libboost-program-options[0-9.]+-dev/{print $2; exit}')
        BOOST_HDR_PKG=$(apt-cache "${APT_OPTS[@]}" depends libboost-dev 2>/dev/null | awk '/Depends: libboost[0-9.]+-dev/{print $2; exit}')
        BOOST_PO_PKG="${BOOST_PO_PKG:-libboost-program-options1.83-dev}"
        BOOST_HDR_PKG="${BOOST_HDR_PKG:-libboost1.83-dev}"
        apt-get "${APT_OPTS[@]}" download zlib1g-dev libbz2-dev liblzma-dev "$BOOST_PO_PKG" "$BOOST_HDR_PKG"
        mkdir -p "$DEPS/tmp"
        for f in *.deb; do dpkg -x "$f" "$DEPS/tmp"; done
        MULTIARCH_DIR=$(find "$DEPS/tmp/usr/lib" -name "libz.a" -printf '%h\n' | head -n1)
        cp "$MULTIARCH_DIR/libz.a" \
           "$MULTIARCH_DIR/libbz2.a" \
           "$MULTIARCH_DIR/liblzma.a" \
           "$MULTIARCH_DIR/libboost_program_options.a" \
           "$DEPS/lib/"
        cp -r "$DEPS"/tmp/usr/include/. "$DEPS/include/"
        rm -rf "$DEPS/tmp" ./*.deb
    else
        echo "Non-Debian system: please place libz.a libbz2.a liblzma.a" \
             "libboost_program_options.a into $DEPS/lib and the matching" \
             "headers (incl. boost/) into $DEPS/include, then re-run." >&2
        exit 1
    fi
fi

# ---- 2. htslib 1.18 static (bz2+lzma enabled for full CRAM codec support) ----
if [ ! -f "$DEPS/lib/libhts.a" ]; then
    echo ">> building htslib 1.18 (static)"
    cd "$DEPS/src"
    if [ ! -d htslib-1.18 ]; then
        if [ ! -f htslib-1.18.tar.bz2 ]; then
            wget -q https://github.com/samtools/htslib/releases/download/1.18/htslib-1.18.tar.bz2
        fi
        tar xf htslib-1.18.tar.bz2
    fi
    cd htslib-1.18
    ./configure --disable-libcurl --disable-gcs --disable-s3 --disable-plugins \
        CPPFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib"
    make "${MAKE_ARGS[@]}" libhts.a
    cp libhts.a "$DEPS/lib/"
fi

# ---- 3. configure + build rovaca (static) ----
echo ">> building rovaca (static)"
mkdir -p "$BUILD_DIR"
cd "$BUILD_DIR"
cmake -DROVACA_STATIC=ON -DCMAKE_INSTALL_PREFIX="$ROOT/release" "$ROOT"
make "${MAKE_ARGS[@]}"

echo
echo "Static binary: $BUILD_DIR/bin/rovaca"
file "$BUILD_DIR/bin/rovaca" || true
