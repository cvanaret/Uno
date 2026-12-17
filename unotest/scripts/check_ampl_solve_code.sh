#!/usr/bin/env bash
# Checks the solve result code (solve_result_num) written by uno_ampl -AMPL into the .sol file of an instance.
# Usage: check_ampl_solve_code.sh <uno_ampl> <instance.nl> <expected code> [options...]
set -uo pipefail
if [ "$#" -lt 3 ]; then
   echo "Usage: $0 <uno_ampl> <instance.nl> <expected code> [options...]"; exit 2
fi
UNO_AMPL="$1"; INSTANCE="$2"; EXPECTED_CODE="$3"
shift 3
DIRECTORY="$(mktemp -d)"
trap 'rm -rf "$DIRECTORY"' EXIT
NAME="$(basename "$INSTANCE" .nl)"
cp "$INSTANCE" "$DIRECTORY/$NAME.nl"
cd "$DIRECTORY" || exit 2
"$UNO_AMPL" "$NAME.nl" -AMPL "$@" logger=SILENT
if [ ! -f "$NAME.sol" ]; then
   echo "FAIL: no .sol file was written"; exit 1
fi
CODE="$(awk '$1 == "objno" { print $3 }' "$NAME.sol")"
if [ "$CODE" != "$EXPECTED_CODE" ]; then
   echo "FAIL: solve code ${CODE}, expected ${EXPECTED_CODE}"; cat "$NAME.sol"; exit 1
fi
echo "solve code ${CODE}"
