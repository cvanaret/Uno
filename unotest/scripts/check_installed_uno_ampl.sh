#!/usr/bin/env bash
# Installs Uno into a temporary directory and checks that the installed uno_ampl starts, i.e. that its shared libraries
# are found without LD_LIBRARY_PATH.
# usage: check_installed_uno_ampl.sh <cmake> <build directory> <binary directory of the installation> <configuration>
set -euo pipefail

CMAKE="$1"
BUILD_DIRECTORY="$2"
BINARY_DIRECTORY="$3"
CONFIGURATION="${4:-}"

PREFIX="$(mktemp -d)"
trap 'rm -rf "${PREFIX}"' EXIT
"${CMAKE}" -DCMAKE_INSTALL_PREFIX="${PREFIX}" -DCMAKE_INSTALL_COMPONENT=libuno \
	-DCMAKE_INSTALL_CONFIG_NAME="${CONFIGURATION}" -P "${BUILD_DIRECTORY}/cmake_install.cmake" > /dev/null
env -u LD_LIBRARY_PATH -u DYLD_LIBRARY_PATH "${PREFIX}/${BINARY_DIRECTORY}/uno_ampl" --strategies
