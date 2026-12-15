#!/usr/bin/env bash
# Builds the ASL2 (AMPL Solver Library, https://github.com/ampl/asl, src/solvers2) and installs it into a prefix:
# <prefix>/lib/libasl2.a and the headers in <prefix>/include/asl2, found by Uno's CMake from
# -DAMPLSOLVER=<prefix>/lib/libasl2.a. Called by download_dependencies.sh (UNO_BUILD_ASL2=1), until the ASL2 is shipped
# with UnoUtils.
# usage: build_asl2.sh <prefix>
set -euo pipefail

if [[ $# -ne 1 ]]; then
	echo "usage: $0 <prefix>"; exit 1
fi
mkdir -p "$1"
PREFIX="$(cd "$1" && pwd)"

# pinned version of ampl/asl
ASL_COMMIT="ca98a50b0edd22517cd79be72fc5983ec2a06787"

BUILD_ROOT="$(mktemp -d)"
trap 'rm -rf "${BUILD_ROOT}"' EXIT
echo "Fetching ampl/asl ${ASL_COMMIT}"
git init -q "${BUILD_ROOT}/asl"
git -C "${BUILD_ROOT}/asl" fetch -q --depth 1 https://github.com/ampl/asl.git "${ASL_COMMIT}"
git -C "${BUILD_ROOT}/asl" checkout -q FETCH_HEAD

# only the ASL2 (static library). No link-time optimization: the library then contains machine code that any compiler
# can link, instead of the intermediate code of the compiler that built it (whose compilation, with its warnings, would
# happen when Uno links it)
ASL_FLAGS=(
	-DCMAKE_BUILD_TYPE=Release
	-DBUILD_ASL_LIB=OFF
	-DBUILD_ASL2_LIB=ON
	-DBUILD_MT_LIBS=OFF
	-DBUILD_CPP=OFF
	-DBUILD_SHARED_LIBS=OFF
	-DUSE_LTO=OFF
	-DCMAKE_POSITION_INDEPENDENT_CODE=ON
)

SOURCE_DIR="${BUILD_ROOT}/asl"
BUILD_DIR="${BUILD_ROOT}/build"
INSTALL_DIR="${BUILD_ROOT}/install"
case "$(uname -s)" in
	MINGW64_NT*|MSYS_NT*|Windows*)
		# MinGW: build with the same compiler as the consuming workflow (as for HiGHS in download_dependencies.sh);
		# native cmake needs Windows paths, not MSYS ones
		towin() { if command -v cygpath >/dev/null 2>&1; then cygpath -m "$1"; else printf '%s' "$1"; fi; }
		CC_BIN="${CMAKE_C_COMPILER:-${CC:-$(command -v gcc || true)}}"
		MAKE_BIN="${CMAKE_MAKE_PROGRAM:-$(command -v mingw32-make || command -v make || true)}"
		if [[ -z "$CC_BIN" || -z "$MAKE_BIN" ]]; then
			echo "No MinGW toolchain found; set CMAKE_C_COMPILER/CMAKE_MAKE_PROGRAM or put gcc/make on PATH"; exit 1
		fi
		ASL_FLAGS+=(-G "Unix Makefiles" -DCMAKE_MAKE_PROGRAM="$(towin "$MAKE_BIN")" -DCMAKE_C_COMPILER="$(towin "$CC_BIN")")
		SOURCE_DIR="$(towin "$SOURCE_DIR")"
		BUILD_DIR="$(towin "$BUILD_DIR")"
		INSTALL_DIR="$(towin "$INSTALL_DIR")"
		;;
esac
echo "Building the ASL2 (ampl/asl ${ASL_COMMIT:0:7})"
cmake -S "$SOURCE_DIR" -B "$BUILD_DIR" "${ASL_FLAGS[@]}" -DCMAKE_INSTALL_PREFIX="$INSTALL_DIR"
cmake --build "$BUILD_DIR" --config Release --parallel "$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)"
cmake --install "$BUILD_DIR" --config Release

# only the library and its headers (not the CMake package files of the ASL)
mkdir -p "${PREFIX}/lib" "${PREFIX}/include"
cp -a "${BUILD_ROOT}"/install/lib/*asl2* "${PREFIX}/lib/"
rm -rf "${PREFIX}/include/asl2"
cp -a "${BUILD_ROOT}/install/include/asl2" "${PREFIX}/include/"
echo "Installed the ASL2 into ${PREFIX}: $(cd "${PREFIX}" && ls lib/*asl2*) and include/asl2"
