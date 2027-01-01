#!/usr/bin/env bash
set -e

# detect OS
OS_NAME="$(uname -s)"
case "$OS_NAME" in
    Linux*)
      if [[ "$CIBW_BUILD" == *musllinux* ]] || ldd --version 2>&1 | grep -qi musl; then
        OS="linux-musl"
      else
        OS="linux-gnu"
      fi
      ;;
    Darwin*) OS="apple-darwin";;
    Windows*) OS="w64-mingw32";;
    MINGW64_NT*) OS="w64-mingw32";;
    MSYS_NT*) OS="w64-mingw32";;
    *) echo "Unsupported OS: $OS_NAME"; exit 1;;
esac
# detect architecture
ARCH_NAME="$(uname -m)"
case "$ARCH_NAME" in
    x86_64|amd64) ARCH="x86_64";;
    arm64|aarch64) ARCH="aarch64";;
    *) echo "Unknown architecture '$ARCH_NAME'."; exit 1;;
esac

# change directory
cd dependencies

# download BQPD
VERSION="v1.0.0"
REPO="https://github.com/leyffer/BQPD_jll.jl/releases/download/BQPD-${VERSION}%2B0"
ASSET_NAME="BQPD.${VERSION}.${ARCH}-${OS}-libgfortran5.tar.gz"
ASSET_URL="${REPO}/${ASSET_NAME}"
echo "Downloading: ${ASSET_URL}"
curl -L -o BQPD.tar.gz "$ASSET_URL"
tar -xzf BQPD.tar.gz
pwd

# download the ASL2 (AMPL Solver Library): shared library (lib/libasl2.so on Linux, lib/libasl2.dylib on macOS,
# bin/libasl2.dll and its import library lib/libasl2.dll.a on Windows) and headers (include/asl2)
VERSION="2026.11.11"
REPO="https://github.com/JuliaBinaryWrappers/ASL2_jll.jl/releases/download/ASL2-v${VERSION}%2B0"
ASSET_NAME="ASL2.v${VERSION}.${ARCH}-${OS}.tar.gz"
ASSET_URL="${REPO}/${ASSET_NAME}"
echo "Downloading: ${ASSET_URL}"
curl -L -o ASL2.tar.gz "$ASSET_URL"
tar -xzf ASL2.tar.gz
pwd

# download UnoUtils: MUMPS (+ METIS, BLAS and LAPACK) and HiGHS
VERSION="2026.12.16"
REPO="https://github.com/amontoison/UnoUtils_jll.jl/releases/download/UnoUtils-v${VERSION}%2B0"
ASSET_NAME="UnoUtils.v${VERSION}.${ARCH}-${OS}-libgfortran5-cxx11.tar.gz"
ASSET_URL="${REPO}/${ASSET_NAME}"
echo "Downloading: ${ASSET_URL}"
curl -L -o UnoUtils.tar.gz "$ASSET_URL"
tar -xzf UnoUtils.tar.gz
pwd

# on MinGW, compile HiGHS on the fly and replace that of UnoUtils
if [[ "$OS" == "w64-mingw32" && "${UNO_TOOLCHAIN:-mingw}" == "mingw" ]]; then
	# delete UnoUtils' HiGHS
	rm -rf lib/libhighs* include/highs include/Highs*.h bin/highs*

	# optional persistent cache of the MinGW HiGHS install (set by CI, e.g. restored with actions/cache)
	HIGHS_CACHE_U=""
	if [[ -n "${UNO_HIGHS_CACHE:-}" ]]; then
		HIGHS_CACHE_U="$(cygpath -u "$UNO_HIGHS_CACHE")"
	fi

	if [[ -n "$HIGHS_CACHE_U" && -f "${HIGHS_CACHE_U}/lib/libhighs.a" ]]; then
		echo "Using cached HiGHS build from ${HIGHS_CACHE_U}"
		cp -a "${HIGHS_CACHE_U}/lib/."     lib
		cp -a "${HIGHS_CACHE_U}/include/." include
	else

	# The toolchain is C:/mingw64 via the pinned CMAKE_*_COMPILER/CC/CXX; cmake is a native Windows cmake
	# (MSYS2's MINGW64 environment is deprecated: its packages are not used). An MSYS2 login shell
	# ("bash -lc", as in cibuildwheel's before_all) drops the Windows PATH: fall back to the default install location
	if ! command -v cmake >/dev/null 2>&1 && [[ -x "/c/Program Files/CMake/bin/cmake.exe" ]]; then
		export PATH="$PATH:/c/Program Files/CMake/bin"
	fi
	if ! command -v cmake >/dev/null 2>&1; then
		echo "cmake not found: put a native Windows cmake on PATH"; exit 1
	fi

	# fetch HiGHS source
	BUILD_ROOT="$(mktemp -d)"
	mkdir "${BUILD_ROOT}/HiGHS"
	VERSION="v1.16.0"
	ASSET_URL="https://github.com/ERGO-Code/HiGHS/archive/refs/tags/${VERSION}.tar.gz"
	echo "Downloading: ${ASSET_URL}"
	curl -fL -o "${BUILD_ROOT}/HiGHS-src.tar.gz" "$ASSET_URL"
	tar -xzf "${BUILD_ROOT}/HiGHS-src.tar.gz" -C "${BUILD_ROOT}/HiGHS" --strip-components=1

	# Patch (see https://github.com/JuliaPackaging/Yggdrasil/tree/master/H/HiGHS/bundled/patches)
	# fix-cli11.patch
	sed -i 's/(*opt)/opt->count() > 0/' "${BUILD_ROOT}/HiGHS/extern/cli11/CLI11.hpp"

	# Build HiGHS with the SAME compiler the consuming workflow links with.
	# A mismatch here is what produces the __emutls_v._ZSt*__once_call* and
	# libstdc++ undefined references (e.g. GCC 8.1.0 emutls vs GCC 16 native TLS).
	towin() { if command -v cygpath >/dev/null 2>&1; then cygpath -m "$1"; else printf '%s' "$1"; fi; }
	CC_BIN="${CMAKE_C_COMPILER:-${CC:-$(command -v gcc || true)}}"
	CXX_BIN="${CMAKE_CXX_COMPILER:-${CXX:-$(command -v g++ || true)}}"
	MAKE_BIN="${CMAKE_MAKE_PROGRAM:-$(command -v mingw32-make || command -v make || true)}"
	if [[ -z "$CC_BIN" || -z "$CXX_BIN" || -z "$MAKE_BIN" ]]; then
		echo "No MinGW toolchain found; set CMAKE_{C,CXX}_COMPILER/CMAKE_MAKE_PROGRAM or put gcc/g++/make on PATH"; exit 1
	fi
	echo "Building HiGHS with $CXX_BIN ($("$CXX_BIN" -dumpversion))"

	GEN_FLAGS=(-G "Unix Makefiles"
		-DCMAKE_MAKE_PROGRAM="$(towin "$MAKE_BIN")"
		-DCMAKE_C_COMPILER="$(towin "$CC_BIN")"
		-DCMAKE_CXX_COMPILER="$(towin "$CXX_BIN")")
		
	# native cmake needs Windows paths, not MSYS ones
	SRC_W="$(cygpath -m "${BUILD_ROOT}/HiGHS")"
	BLD_W="$(cygpath -m "${BUILD_ROOT}/build")"
	PREFIX_W="$(cygpath -m "${BUILD_ROOT}/install")"
	BLAS_W="$(cygpath -m "${PWD}/lib/libblas.a")"

	# build
	cmake -S "$SRC_W" -B "$BLD_W" \
		"${GEN_FLAGS[@]}" \
		-DCMAKE_INSTALL_PREFIX="$PREFIX_W" \
		-DCMAKE_BUILD_TYPE=Release \
		-DBUILD_SHARED_LIBS=OFF \
		-DZLIB=OFF \
		-DHIPO=ON \
		-DBUILD_EXAMPLES=OFF \
		-DBUILD_TESTING=OFF \
		-DBUILD_CXX_EXE=OFF \
		-DBLA_VENDOR=Generic \
		-DBLAS_LIBRARIES="$BLAS_W" \
		-DBUILD_SHARED_EXTRAS_LIB=OFF \
		-DCMAKE_POSITION_INDEPENDENT_CODE=ON

	cmake --build "$BLD_W" --config Release --parallel "$(nproc)"
	cmake --install "$BLD_W" --config Release

	cp -a "${BUILD_ROOT}/install/lib/."     lib
	cp -a "${BUILD_ROOT}/install/include/." include
	if [[ -n "$HIGHS_CACHE_U" ]]; then
		mkdir -p "$HIGHS_CACHE_U"
		cp -a "${BUILD_ROOT}/install/." "$HIGHS_CACHE_U"
	fi
	rm -rf "${BUILD_ROOT}"
	fi # HiGHS cache
fi

# compile the sparse symmetric indefinite linear solver smf on the fly: its C library libsmf_c (shared) and the header
# smf/smf_c.h are installed into dependencies/{lib,bin,include}, to be passed to Uno's CMake with -DSMF and
# -DSMF_INCLUDE_DIR (lib/libsmf_c.so on Linux, lib/libsmf_c.dylib on macOS, lib/libsmf_c.dll.a on Windows).
# - smf is built against its own portable reference BLAS/LAPACK (the external BLAS and LAPACK packages are disabled):
#   libsmf_c is self-contained and does not depend on a Fortran runtime
# - its vendored METIS is linked statically and hidden inside libsmf_c: no clash with the METIS of UnoUtils
#   UNO_SMF_BLAS=system links the installed BLAS/LAPACK instead (e.g. OpenBLAS): use it to measure performance, since the
#   reference BLAS is slow on matrices with large dense blocks
# - skipped with UNO_SMF=OFF, and on Windows with a toolchain other than MinGW (smf would need its own BLAS for MSVC)
SMF_VERSION="v0.3.7"
if [[ "${UNO_SMF:-ON}" == "OFF" ]]; then
	echo "Skipping smf (UNO_SMF=OFF)"
elif [[ "$OS" == "w64-mingw32" && "${UNO_TOOLCHAIN:-mingw}" != "mingw" ]]; then
	echo "Skipping smf (toolchain ${UNO_TOOLCHAIN})"
else
	SMF_PREFIX="$PWD"
	SMF_ROOT="$(mktemp -d)"
	mkdir "${SMF_ROOT}/smf"
	ASSET_URL="https://github.com/danlil240/smf-solver/archive/refs/tags/${SMF_VERSION}.tar.gz"
	echo "Downloading: ${ASSET_URL}"
	curl -fL -o "${SMF_ROOT}/smf-src.tar.gz" "$ASSET_URL"
	tar -xzf "${SMF_ROOT}/smf-src.tar.gz" -C "${SMF_ROOT}/smf" --strip-components=1

	SMF_SRC="${SMF_ROOT}/smf/solver"
	SMF_BUILD="${SMF_ROOT}/build"
	SMF_ARGS=()
	if [[ "$OS" == "w64-mingw32" ]]; then
		# as for HiGHS: the same C:/mingw64 compilers as Uno, a native Windows cmake and Windows paths
		if ! command -v cmake >/dev/null 2>&1 && [[ -x "/c/Program Files/CMake/bin/cmake.exe" ]]; then
			export PATH="$PATH:/c/Program Files/CMake/bin"
		fi
		towin() { if command -v cygpath >/dev/null 2>&1; then cygpath -m "$1"; else printf '%s' "$1"; fi; }
		CC_BIN="${CMAKE_C_COMPILER:-${CC:-$(command -v gcc || true)}}"
		CXX_BIN="${CMAKE_CXX_COMPILER:-${CXX:-$(command -v g++ || true)}}"
		MAKE_BIN="${CMAKE_MAKE_PROGRAM:-$(command -v mingw32-make || command -v make || true)}"
		if [[ -z "$CC_BIN" || -z "$CXX_BIN" || -z "$MAKE_BIN" ]]; then
			echo "No MinGW toolchain found to build smf; set CMAKE_{C,CXX}_COMPILER/CMAKE_MAKE_PROGRAM or put gcc/g++/make on PATH"; exit 1
		fi
		SMF_ARGS+=(-G "Unix Makefiles"
			-DCMAKE_MAKE_PROGRAM="$(towin "$MAKE_BIN")"
			-DCMAKE_C_COMPILER="$(towin "$CC_BIN")"
			-DCMAKE_CXX_COMPILER="$(towin "$CXX_BIN")")
		SMF_SRC="$(towin "$SMF_SRC")"
		SMF_BUILD="$(towin "$SMF_BUILD")"
		SMF_PREFIX="$(towin "$SMF_PREFIX")"
	# explicit generator: CMAKE_GENERATOR may name one that is not installed here (e.g. Ninja in the cibuildwheel
	# environment, which only scikit-build-core's isolated build environment provides)
	elif command -v ninja >/dev/null 2>&1; then
		SMF_ARGS+=(-G Ninja)
	else
		SMF_ARGS+=(-G "Unix Makefiles")
	fi
	# OpenMP: Apple Clang has no OpenMP runtime of its own; smf's persistent thread pool does not need OpenMP
	if [[ "$OS" == "apple-darwin" ]]; then
		SMF_ARGS+=(-DSMF_ENABLE_OPENMP=OFF)
		# absolute install name: Uno's binaries and delocate find libsmf_c.dylib without an rpath
		SMF_ARGS+=(-DCMAKE_INSTALL_NAME_DIR="${SMF_PREFIX}/lib")
	else
		SMF_ARGS+=(-DSMF_ENABLE_OPENMP=ON)
	fi

	if [[ "${UNO_SMF_BLAS:-reference}" == "system" ]]; then
		# fail rather than silently fall back to the reference BLAS
		SMF_ARGS+=(-DCMAKE_REQUIRE_FIND_PACKAGE_BLAS=ON -DCMAKE_REQUIRE_FIND_PACKAGE_LAPACK=ON)
	else
		SMF_ARGS+=(-DCMAKE_DISABLE_FIND_PACKAGE_BLAS=ON -DCMAKE_DISABLE_FIND_PACKAGE_LAPACK=ON)
	fi

	cmake -S "$SMF_SRC" -B "$SMF_BUILD" \
		"${SMF_ARGS[@]}" \
		-DCMAKE_BUILD_TYPE=Release \
		-DCMAKE_INSTALL_PREFIX="$SMF_PREFIX" \
		-DCMAKE_INSTALL_LIBDIR=lib \
		-DCMAKE_INSTALL_BINDIR=bin \
		-DCMAKE_INSTALL_INCLUDEDIR=include \
		-DSMF_USE_MKL=OFF \
		-DSMF_USE_SUITESPARSE_AMD=OFF \
		-DSMF_USE_METIS=ON \
		-DSMF_VENDORED_METIS=ON \
		-DSMF_BUILD_C_API=ON \
		-DSMF_INSTALL_STATIC_LIBS=OFF \
		-DSMF_BUILD_MA97_PLUGIN=OFF \
		-DSMF_BUILD_IPOPT_ADAPTER=OFF \
		-DSMF_BUILD_BATCH=OFF \
		-DSMF_BUILD_TESTS=OFF \
		-DSMF_BUILD_BENCHMARKS=OFF \
		-DSMF_MARCH=none

	if [[ "$OS" == "apple-darwin" ]]; then
		SMF_JOBS="$(sysctl -n hw.logicalcpu)"
	else
		SMF_JOBS="$(nproc)"
	fi
	cmake --build "$SMF_BUILD" --config Release --parallel "$SMF_JOBS"
	cmake --install "$SMF_BUILD" --config Release
	rm -rf "${SMF_ROOT}"
	pwd
fi

# delete unwanted directories
# rm -rf lib/cmake/cblas* lib/cmake/lapack* lib/pkgconfig
rm -rf lib/cmake lib/pkgconfig
