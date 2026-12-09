#!/usr/bin/env bash
# Checks the hot-swapping of libhsl in the precompiled Uno binaries (Linux), as documented in the installation guide:
# the libhsl shipped in the archive is a placeholder (no MA27/MA57), and replacing it with the official libHSL, under
# the same name in the same directory, enables the HSL linear solvers without recompiling.
#
# usage: test_hsl_hotswap.sh <extracted Uno directory> <official libhsl.so> <hs015.nl>
set -euo pipefail

uno_directory=$(realpath "$1")
official_libhsl=$(realpath "$2")
model=$(realpath "$3")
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
test -f "${official_libhsl}" || fail "the official libhsl ${official_libhsl} does not exist"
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

echo "== 2. hot swap: the official libhsl is copied under the same name in the same directory"
cp "${shipped_libhsl}" "${shipped_libhsl}.placeholder"
cp "${official_libhsl}" "${shipped_libhsl}"
ldd "${shipped_libhsl}"
if ldd "${shipped_libhsl}" | grep -q "not found"; then
   fail "the official libhsl has unresolved dependencies"
fi
[[ "$(realpath "$(resolved_libhsl)")" == "$(realpath "${shipped_libhsl}")" ]] ||
   fail "after the swap, uno_ampl resolves libhsl to $(resolved_libhsl)"

echo "== 3. the HSL solvers are available, and MA57 is picked by default"
for linear_solver in MA27 MA57; do
   solve preset=ipopt linear_solver=${linear_solver}
   cat "${log}"
   succeeded || fail "uno_ampl (${linear_solver}) does not solve hs015 after the hot swap"
   grep -q "Running ${linear_solver}" "${log}" || fail "uno_ampl did not run ${linear_solver}"
done
solve preset=ipopt
cat "${log}"
succeeded || fail "uno_ampl (default linear solver) does not solve hs015 after the hot swap"
grep -q "Running MA57" "${log}" || fail "MA57 is not the default linear solver after the hot swap"

# restore the placeholder (the directory may be reused)
mv "${shipped_libhsl}.placeholder" "${shipped_libhsl}"
echo "== the hot swap of libhsl works"
