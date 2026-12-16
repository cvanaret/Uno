#!/usr/bin/env bash
# Copyright (c) 2026 Charlie Vanaret
# Licensed under the MIT license. See LICENSE file in the project directory for details.

# Checks that the Uno shared library exports exactly the functions of the C API declared in Uno_C_API.h (UNO_API):
# no C++ internals, no symbols of the libraries linked into Uno, and no missing function.
# Usage: check_exported_symbols.sh <libuno.so | libuno.dylib | uno.dll> <Uno_C_API.h>
# On Windows, dumpbin (MSVC developer environment) or objdump (MinGW) must be in the PATH.

set -euo pipefail

library=$1
header=$2

# the functions declared with UNO_API in the header
expected=$(grep -oE 'UNO_API[^(]*\buno_[a-z_]+\(' "${header}" | grep -oE 'uno_[a-z_]+\($' | tr -d '(' | sort -u)

case "${library}" in
   *.dll)
      if command -v dumpbin > /dev/null 2>&1; then
         # the rows of the export table: "ordinal hint RVA name" (decimal ordinal, hexadecimal hint and RVA). This
         # excludes the summary lines "<n> number of functions" and "<n> number of names"
         exported=$(dumpbin -nologo -exports "${library}" | \
            awk '$1 ~ /^[0-9]+$/ && $2 ~ /^[0-9A-Fa-f]+$/ && $3 ~ /^[0-9A-Fa-f]+$/ && length($3) >= 8 { print $4 }')
      else
         exported=$(objdump -p "${library}" | awk '/\[Ordinal\/Name Pointer\] Table/ { table = 1; next }
            table && /^[ \t]*\[/ { print $NF; next } table && NF == 0 { table = 0 }')
      fi
      ;;
   *.dylib)
      exported=$(nm -gU "${library}" | awk '{ print $NF }' | sed 's/^_//')
      ;;
   *)
      exported=$(nm -D --defined-only "${library}" | awk '{ print $NF }')
      ;;
esac
exported=$(echo "${exported}" | tr -d '\r' | sed '/^$/d' | sort -u)

echo "${library} exports $(echo "${exported}" | wc -l) symbols; ${header} declares $(echo "${expected}" | wc -l) functions"
unexpected=$(comm -13 <(echo "${expected}") <(echo "${exported}"))
missing=$(comm -23 <(echo "${expected}") <(echo "${exported}"))
status=0
# the functions declared without UNO_API: they are hidden in the shared library
without_uno_api=$(grep -vE '^[[:space:]]*(//|typedef|UNO_API)' "${header}" | grep -oE '[[:space:]*]uno_[a-z_]+\(' | \
   grep -oE 'uno_[a-z_]+' | sort -u || true)
if [[ -n "${without_uno_api}" ]]; then
   echo "::error::${header} declares these functions without UNO_API:"
   echo "${without_uno_api}"
   status=1
fi
if [[ -n "${unexpected}" ]]; then
   echo "::error::${library} exports symbols that are not functions of the C API:"
   echo "${unexpected}" | head -n 50
   status=1
fi
if [[ -n "${missing}" ]]; then
   echo "::error::${library} does not export these functions of the C API:"
   echo "${missing}"
   status=1
fi
if [[ ${status} -eq 0 ]]; then
   echo "The exported symbols are exactly the functions of the C API"
fi
exit ${status}
