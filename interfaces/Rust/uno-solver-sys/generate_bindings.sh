#!/usr/bin/env bash
# Generates the raw bindings (src/ffi.rs) from the C header with bindgen. Do not edit src/ffi.rs manually.
#
# Requirements: bindgen-cli (the version is checked by CI: cargo install bindgen-cli --version 0.73.2 --locked),
# libclang (set LIBCLANG_PATH if it is not found) and rustfmt (the output depends on its version: see the CI,
# rust-wrappers.yml). Extra arguments for clang can be passed in BINDGEN_EXTRA_CLANG_ARGS.
set -euo pipefail
cd "$(dirname "$0")"

header=../../C/Uno_C_API.h
# the bindings are generated for the minimum supported Rust version of the crates
rust_target=1.77
# written to a temporary file: src/ffi.rs is left unchanged if the generation fails
output=$(mktemp)
trap 'rm -f "$output"' EXIT

bindgen "$header" \
   --rust-target "$rust_target" \
   --allowlist-function 'uno_.*' \
   --allowlist-var 'UNO_.*' \
   --allowlist-type 'uno_.*' \
   --generate-cstr \
   --no-prepend-enum-name \
   --merge-extern-blocks \
   --no-layout-tests \
   --raw-line '// Generated from interfaces/C/Uno_C_API.h by generate_bindings.sh: do not edit.' \
   --rustfmt-configuration-file "$(cd .. && pwd)/rustfmt.toml" \
   -- -I../../C |
# - the C enumerations are passed to and returned by the functions as uno_int: their types are aliases of uno_int, so
#   that the enumerators can be used without casts
# - the library to link: libuno, or on Windows libuno.dll (built with MinGW) with raw-dylib, which needs no import
#   library usable by MSVC
awk '/^pub type uno_[a-z_]+ = ::std::os::raw::c_u?int;$/ {
   sub(/::std::os::raw::c_u?int;$/, "uno_int;")
}
/^extern "C" \{$/ {
   print "#[cfg_attr(not(windows), link(name = \"uno\"))]"
   print "#[cfg_attr(windows, link(name = \"libuno\", kind = \"raw-dylib\"))]"
}
{ print }' > "$output"
mv "$output" src/ffi.rs
echo "Generated: $(pwd)/src/ffi.rs"
