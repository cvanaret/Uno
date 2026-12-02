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
curl -fL -o BQPD.tar.gz "$ASSET_URL"
tar -xzf BQPD.tar.gz
pwd

# download UnoUtils: MUMPS (+ METIS, BLAS and LAPACK) and HiGHS
VERSION="2026.11.12"
REPO="https://github.com/amontoison/UnoUtils_jll.jl/releases/download/UnoUtils-v${VERSION}%2B0"
ASSET_NAME="UnoUtils.v${VERSION}.${ARCH}-${OS}-libgfortran5-cxx11.tar.gz"
ASSET_URL="${REPO}/${ASSET_NAME}"
echo "Downloading: ${ASSET_URL}"
curl -fL -o UnoUtils.tar.gz "$ASSET_URL"
tar -xzf UnoUtils.tar.gz
pwd

# Compile HiGHS on the fly with the local toolchain and replace that of UnoUtils.
# This is done on all platforms, except on Windows with a non-MinGW toolchain (e.g. MSVC),
# where UnoUtils' (MinGW-built) BLAS cannot be used to build HiGHS with that toolchain.
if [[ "$OS" != "w64-mingw32" || "${UNO_TOOLCHAIN:-mingw}" == "mingw" ]]; then
	# HiGHS commit to build (overridable from CI to test another prerelease commit)
	HIGHS_COMMIT="${UNO_HIGHS_COMMIT:-86ccaf04269d4be887eb3636b7f51dae97ec690e}"
	#HIGHS_VERSION="v1.16.0"

	# path helpers: native cmake on Windows needs Windows paths, not MSYS ones
	if [[ "$OS" == "w64-mingw32" ]]; then
		towin()  { cygpath -m "$1"; }
		tounix() { cygpath -u "$1"; }
	else
		towin()  { printf '%s' "$1"; }
		tounix() { printf '%s' "$1"; }
	fi

	# number of cores (nproc is not available on macOS)
	ncores() { nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2; }

	# delete UnoUtils' HiGHS (static/shared libraries, DLLs, headers, CMake and pkg-config files)
	rm -rf lib/libhighs* bin/libhighs* bin/highs* include/highs include/Highs*.h include/highs_export.h \
		lib/cmake/highs lib/pkgconfig/highs.pc

	# On Windows, the toolchain is C:/mingw64 via the pinned CMAKE_*_COMPILER/CC/CXX;
	# /mingw64/bin supplies only cmake/make
	if [[ "$OS" == "w64-mingw32" ]]; then
		export PATH="$PATH:/mingw64/bin"
	fi

	# Build HiGHS with the SAME compiler the consuming workflow links with.
	# A mismatch here is what produces the __emutls_v._ZSt*__once_call* and
	# libstdc++ undefined references (e.g. GCC 8.1.0 emutls vs GCC 16 native TLS).
	if [[ "$OS" == "w64-mingw32" ]]; then
		DEFAULT_CC="$(command -v gcc || true)"
		DEFAULT_CXX="$(command -v g++ || true)"
		DEFAULT_MAKE="$(command -v mingw32-make || command -v make || true)"
	else
		DEFAULT_CC="$(command -v cc || command -v gcc || command -v clang || true)"
		DEFAULT_CXX="$(command -v c++ || command -v g++ || command -v clang++ || true)"
		DEFAULT_MAKE="$(command -v make || command -v gmake || true)"
	fi
	CC_BIN="${CMAKE_C_COMPILER:-${CC:-$DEFAULT_CC}}"
	CXX_BIN="${CMAKE_CXX_COMPILER:-${CXX:-$DEFAULT_CXX}}"
	MAKE_BIN="${CMAKE_MAKE_PROGRAM:-$DEFAULT_MAKE}"
	if [[ -z "$CC_BIN" || -z "$CXX_BIN" || -z "$MAKE_BIN" ]]; then
		echo "No C/C++ toolchain found; set CMAKE_{C,CXX}_COMPILER/CMAKE_MAKE_PROGRAM (or CC/CXX) or put a compiler and make on PATH"; exit 1
	fi
	CXX_VERSION="$("$CXX_BIN" -dumpversion 2>/dev/null || echo unknown)"

	# optional persistent cache of the HiGHS install (set by CI, e.g. restored with actions/cache).
	# The cache is only reused if it was produced for the same commit, platform and compiler.
	HIGHS_CACHE_U=""
	if [[ -n "${UNO_HIGHS_CACHE:-}" ]]; then
		HIGHS_CACHE_U="$(tounix "$UNO_HIGHS_CACHE")"
	fi
	HIGHS_STAMP="${HIGHS_COMMIT} ${ARCH}-${OS} ${CXX_BIN} ${CXX_VERSION}"

	if [[ -n "$HIGHS_CACHE_U" && -f "${HIGHS_CACHE_U}/lib/libhighs.a" \
			&& "$(cat "${HIGHS_CACHE_U}/.uno-highs-stamp" 2>/dev/null)" == "$HIGHS_STAMP" ]]; then
		echo "Using cached HiGHS build from ${HIGHS_CACHE_U}"
		cp -a "${HIGHS_CACHE_U}/lib/."     lib
		cp -a "${HIGHS_CACHE_U}/include/." include
	else

	# cmake is needed to build HiGHS
	if ! command -v cmake >/dev/null 2>&1; then
		if [[ "$OS" == "w64-mingw32" ]]; then
			pacman -Sy --needed --noconfirm mingw-w64-x86_64-cmake
		elif command -v pipx >/dev/null 2>&1; then
			pipx install cmake
			export PATH="$HOME/.local/bin:$PATH"
		elif command -v python3 >/dev/null 2>&1; then
			python3 -m pip install --user cmake
			export PATH="$(python3 -m site --user-base)/bin:$PATH"
		fi
		hash -r
		if ! command -v cmake >/dev/null 2>&1; then
			echo "cmake not found and could not be installed; please install cmake"; exit 1
		fi
	fi

	# fetch HiGHS source
	BUILD_ROOT="$(mktemp -d)"
	mkdir "${BUILD_ROOT}/HiGHS"
	ASSET_URL="https://github.com/ERGO-Code/HiGHS/archive/${HIGHS_COMMIT}.tar.gz"
	#ASSET_URL="https://github.com/ERGO-Code/HiGHS/archive/refs/tags/${HIGHS_VERSION}.tar.gz"
	echo "Downloading: ${ASSET_URL}"
	curl -fL -o "${BUILD_ROOT}/HiGHS-src.tar.gz" "$ASSET_URL"
	tar -xzf "${BUILD_ROOT}/HiGHS-src.tar.gz" -C "${BUILD_ROOT}/HiGHS" --strip-components=1

	# Patch (see https://github.com/JuliaPackaging/Yggdrasil/tree/master/H/HiGHS/bundled/patches)
	# fix-cli11.patch: "(*opt)" -> "(opt->count() > 0)"
	# (the '*' must be escaped; "-i.bak" works with both GNU and BSD/macOS sed)
	CLI11_HPP="${BUILD_ROOT}/HiGHS/extern/cli11/CLI11.hpp"
	if [[ -f "$CLI11_HPP" ]]; then
		sed -i.bak 's/(\*opt)/(opt->count() > 0)/' "$CLI11_HPP"
		rm -f "${CLI11_HPP}.bak"
	fi

	echo "Building HiGHS with $CXX_BIN ($CXX_VERSION)"

	GEN_FLAGS=(-G "Unix Makefiles"
		-DCMAKE_MAKE_PROGRAM="$(towin "$MAKE_BIN")"
		-DCMAKE_C_COMPILER="$(towin "$CC_BIN")"
		-DCMAKE_CXX_COMPILER="$(towin "$CXX_BIN")")

	# platform-specific flags
	PLATFORM_FLAGS=()
	if [[ "$OS" == "apple-darwin" ]]; then
		# build for the detected architecture (MACOSX_DEPLOYMENT_TARGET, if set, is honored by cmake)
		if [[ "$ARCH" == "aarch64" ]]; then
			PLATFORM_FLAGS+=(-DCMAKE_OSX_ARCHITECTURES=arm64)
		else
			PLATFORM_FLAGS+=(-DCMAKE_OSX_ARCHITECTURES=x86_64)
		fi
	fi

	SRC_W="$(towin "${BUILD_ROOT}/HiGHS")"
	BLD_W="$(towin "${BUILD_ROOT}/build")"
	PREFIX_W="$(towin "${BUILD_ROOT}/install")"
	BLAS_W="$(towin "${PWD}/lib/libblas.a")"

	# Do not inherit a toolchain file from the CMAKE_TOOLCHAIN_FILE environment variable (honored by
	# CMake >= 3.21): the consuming workflow's toolchain may inject linker flags meant for the final
	# link (e.g. -lgfortran) that break CMake's compiler checks here, and are useless for a static
	# library. The compilers are pinned explicitly above. A toolchain file can still be passed
	# deliberately through UNO_HIGHS_TOOLCHAIN_FILE.
	if [[ -n "${UNO_HIGHS_TOOLCHAIN_FILE:-}" ]]; then
		PLATFORM_FLAGS+=(-DCMAKE_TOOLCHAIN_FILE="$(towin "$UNO_HIGHS_TOOLCHAIN_FILE")")
	fi

	# build
	env -u CMAKE_TOOLCHAIN_FILE cmake -S "$SRC_W" -B "$BLD_W" \
		"${GEN_FLAGS[@]}" \
		"${PLATFORM_FLAGS[@]}" \
		-DCMAKE_INSTALL_PREFIX="$PREFIX_W" \
		-DCMAKE_INSTALL_LIBDIR=lib \
		-DCMAKE_INSTALL_INCLUDEDIR=include \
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

	cmake --build "$BLD_W" --config Release --parallel "$(ncores)"
	cmake --install "$BLD_W" --config Release

	if [[ ! -f "${BUILD_ROOT}/install/lib/libhighs.a" ]]; then
		echo "HiGHS build did not produce ${BUILD_ROOT}/install/lib/libhighs.a"; exit 1
	fi
	cp -a "${BUILD_ROOT}/install/lib/."     lib
	cp -a "${BUILD_ROOT}/install/include/." include
	if [[ -n "$HIGHS_CACHE_U" ]]; then
		rm -rf "$HIGHS_CACHE_U"
		mkdir -p "$HIGHS_CACHE_U"
		cp -a "${BUILD_ROOT}/install/." "$HIGHS_CACHE_U"
		printf '%s' "$HIGHS_STAMP" > "${HIGHS_CACHE_U}/.uno-highs-stamp"
	fi
	rm -rf "${BUILD_ROOT}"
	fi # HiGHS cache
fi

# delete unwanted directories
# rm -rf lib/cmake/cblas* lib/cmake/lapack* lib/pkgconfig
rm -rf lib/cmake lib/pkgconfig
