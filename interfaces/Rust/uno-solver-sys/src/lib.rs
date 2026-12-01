// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

//! Raw FFI bindings to the C API of [Uno](https://github.com/cvanaret/Uno), a solver for nonlinearly constrained
//! optimization.
//!
//! The bindings mirror `Uno_C_API.h` one-to-one (see the
//! [C interface](https://github.com/cvanaret/Uno/blob/main/interfaces/C/README.md)), and are generated from it with
//! bindgen (`interfaces/Rust/uno-solver-sys/generate_bindings.sh`). Unless you need full control over the FFI boundary, use the safe crate
//! [`uno-solver`](https://crates.io/crates/uno-solver) instead.
//!
//! # Linking
//!
//! The build script finds the Uno shared library (libuno), in this order:
//! 1. `UNO_LIB_DIR`: the directory (absolute path) that contains libuno (e.g. your own build of Uno);
//! 2. pkg-config: an installed Uno (`uno.pc`) whose version is that of the bindings
//!    ([`UNO_VERSION_MAJOR`].[`UNO_VERSION_MINOR`].[`UNO_VERSION_PATCH`]);
//! 3. with the `download` feature (default): the prebuilt binaries of the GitHub release with this version, downloaded
//!    with `curl`; or a local archive of these binaries given by `UNO_BINARIES` (e.g. for an offline build).
//!
//! Otherwise, the build fails. In a checkout of the Uno repository, whose C API may differ from that of a release with
//! the same version, only `UNO_LIB_DIR` and `UNO_BINARIES` are used.
//!
//! `cargo run` and `cargo test` find a downloaded libuno at runtime. To run an executable outside Cargo, the
//! directory [`LIBRARY_DIR`] must be in the search path of the dynamic linker (e.g. `LD_LIBRARY_PATH` on Linux; on
//! macOS, the downloaded libuno has an absolute install name).

#![allow(non_camel_case_types, non_upper_case_globals, clippy::all)]

#[rustfmt::skip]
mod ffi;
pub use ffi::*;

/// The directory of the Uno shared library used at build time (`None` on docs.rs).
pub const LIBRARY_DIR: Option<&str> = option_env!("UNO_SOLVER_SYS_LIBRARY_DIR");
