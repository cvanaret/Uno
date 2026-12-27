#!/usr/bin/env bash
# Checks the hot-swapping of libhsl in the precompiled Uno binaries (Linux), as documented in the installation guide:
# the libhsl shipped in the archive is a placeholder (no MA27/MA57), and replacing it with the official libHSL, under
# the same name in the same directory, enables the HSL linear solvers without recompiling. The placeholder can also be
# replaced with another HSL library, such as libcoinhsl, which does not provide the libHSL extensions
# (LIBHSL_isfunctional, LIBHSL_version).
#
# usage: test_hsl_hotswap.sh <Uno directory> <replacement libhsl.so> <hs015.nl> [<other replacement libhsl.so>...]
# The Uno directory has the layout of the archive: bin/uno_ampl, lib/ (libuno) and deps/ (the libhsl placeholder).
# Each replacement library is swapped in turn, then the placeholder is restored
set -euo pipefail

uno_directory=$(realpath "$1")
model=$(realpath "$3")
replacement_libraries=("$(realpath "$2")")
for library in "${@:4}"; do
   replacement_libraries+=("$(realpath "${library}")")
done
uno_ampl="${uno_directory}/bin/uno_ampl"

# as documented: the library directories on LD_LIBRARY_PATH. The archive ships libuno in lib/ and the libraries of the
# dependencies (including the libhsl placeholder) in deps/
export LD_LIBRARY_PATH="${uno_directory}/lib:${uno_directory}/deps${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"

fail() {
   echo "::error::$1"
   exit 1
}

# the libhsl that the dynamic linker resolves for uno_ampl
resolved_libhsl() {
   ldd "${uno_ampl}" | awk '/libhsl/ { print $3 }' | head -n 1
}

# solves hs015 with uno_ampl and the given options; the log is written to $log
solve() {
   log=$(mktemp)
   (cd "$(dirname "${model}")" && "${uno_ampl}" "$(basename "${model}")" logger=INFO "$@") > "${log}" 2>&1 || true
}

succeeded() {
   grep -Pq "Optimization status:\s+Success" "${log}" && grep -Pq "Objective value:\s+306\.4999|Objective value:\s+306\.5" "${log}"
}

echo "== Uno archive: ${uno_directory}"
test -x "${uno_ampl}" || fail "uno_ampl not found in ${uno_directory}/bin"
for library in "${replacement_libraries[@]}"; do
   test -f "${library}" || fail "the replacement libhsl ${library} does not exist"
done
ldd "${uno_ampl}"
if ldd "${uno_ampl}" | grep -q "not found"; then
   fail "uno_ampl has unresolved dependencies"
fi
# the libhsl placeholder that the dynamic linker resolves (under its soname, e.g. libhsl.so) must be shipped in the
# archive: this is the file that the user replaces
shipped_libhsl=$(resolved_libhsl)
[[ -n "${shipped_libhsl}" ]] || fail "uno_ampl does not depend on libhsl"
[[ "$(realpath "${shipped_libhsl}")" == "${uno_directory}/"* ]] ||
   fail "uno_ampl resolves libhsl to ${shipped_libhsl}, which is not shipped in ${uno_directory}"
echo "the placeholder libhsl is ${shipped_libhsl}"
# the libHSL extensions are optional (looked up at runtime): libhsl can also be swapped with a library that does not
# provide them (e.g. libcoinhsl)
for binary in "${uno_ampl}" "${uno_directory}"/lib/libuno*.so*; do
   [[ -f "${binary}" ]] || continue
   if nm -D --undefined-only "${binary}" | grep -Eq '\bLIBHSL_(isfunctional|version)\b'; then
      fail "$(basename "${binary}") imports LIBHSL_isfunctional or LIBHSL_version: libhsl cannot be swapped with libcoinhsl"
   fi
done

echo "== 1. with the placeholder libhsl, the binaries work without the HSL solvers"
solve preset=ipopt linear_solver=MUMPS
cat "${log}"
succeeded || fail "uno_ampl (MUMPS) does not solve hs015 with the placeholder libhsl"
for linear_solver in MA27 MA57; do
   solve preset=ipopt linear_solver=${linear_solver}
   cat "${log}"
   if succeeded; then
      fail "${linear_solver} solved hs015 with the placeholder libhsl: the test would not detect a failed hot swap"
   fi
done
# without a linear solver given, the default falls back to MUMPS (the HSL solvers are not available)
solve preset=ipopt
cat "${log}"
succeeded || fail "uno_ampl (default linear solver) does not solve hs015 with the placeholder libhsl"
grep -q "Running MUMPS" "${log}" || fail "MUMPS is not the default linear solver with the placeholder libhsl"

# the placeholder is restored on exit, even after a failure (the directory may be reused)
cp "${shipped_libhsl}" "${shipped_libhsl}.placeholder"
trap 'mv -f "${shipped_libhsl}.placeholder" "${shipped_libhsl}"' EXIT

for library in "${replacement_libraries[@]}"; do
   echo "== 2. hot swap: ${library} is copied under the same name in the same directory"
   cp "${library}" "${shipped_libhsl}"
   ldd "${shipped_libhsl}"
   if ldd "${shipped_libhsl}" | grep -q "not found"; then
      fail "the replacement libhsl ${library} has unresolved dependencies"
   fi
   [[ "$(realpath "$(resolved_libhsl)")" == "$(realpath "${shipped_libhsl}")" ]] ||
      fail "after the swap, uno_ampl resolves libhsl to $(resolved_libhsl)"

   echo "== 3. with ${library}, the HSL solvers are available, and MA57 is picked by default"
   for linear_solver in MA27 MA57; do
      solve preset=ipopt linear_solver=${linear_solver}
      cat "${log}"
      succeeded || fail "uno_ampl (${linear_solver}) does not solve hs015 after the hot swap with ${library}"
      grep -q "Running ${linear_solver}" "${log}" || fail "uno_ampl did not run ${linear_solver} with ${library}"
   done
   solve preset=ipopt
   cat "${log}"
   succeeded || fail "uno_ampl (default linear solver) does not solve hs015 after the hot swap with ${library}"
   grep -q "Running MA57" "${log}" || fail "MA57 is not the default linear solver after the hot swap with ${library}"
   echo "== the hot swap with ${library} works"
done
