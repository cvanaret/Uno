## uno-solver-sys: raw bindings to the C API of Uno

This crate contains the raw FFI bindings to the C API of [Uno](https://github.com/cvanaret/Uno), a solver for nonlinearly constrained optimization. They mirror [Uno_C_API.h](https://github.com/cvanaret/Uno/blob/main/interfaces/C/Uno_C_API.h) one-to-one (see the [C interface](https://github.com/cvanaret/Uno/blob/main/interfaces/C/README.md)), and are generated from it with [bindgen](https://github.com/rust-lang/rust-bindgen) (`generate_bindings.sh` in the repository).

Unless you need full control over the FFI boundary, use the safe crate [uno-solver](https://crates.io/crates/uno-solver) instead: it describes optimization models with Rust closures.

### Linking

The build script finds the Uno shared library (libuno), in this order:
1. `UNO_LIB_DIR`: the directory (absolute path) that contains libuno (e.g. your own build of Uno);
2. pkg-config: an installed Uno (`uno.pc`) whose version is that of the bindings;
3. with the `download` feature (enabled by default): the prebuilt binaries of the [GitHub release](https://github.com/cvanaret/Uno/releases) whose version is that of the bindings are downloaded (with `curl`) and extracted into the build directory. For an offline build, download the archive manually and set `UNO_BINARIES` to its absolute path.

Otherwise, the build fails and explains how to provide libuno. In a checkout of the Uno repository, only `UNO_LIB_DIR` and `UNO_BINARIES` are used.

The prebuilt binaries are available for Linux (x86_64, aarch64), macOS (x86_64, aarch64) and Windows (x86_64).

`cargo run` and `cargo test` find a downloaded libuno at runtime. To run an executable outside Cargo, the directory `uno_solver_sys::LIBRARY_DIR` must be in the search path of the dynamic linker (`LD_LIBRARY_PATH` on Linux, `PATH` on Windows; on macOS, the downloaded libuno has an absolute install name).

The directory of libuno is also passed to the build scripts of the crates that depend directly on `uno-solver-sys`, as `DEP_UNO_LIB_DIR`.

### Example

See [examples/hs015_ffi.rs](examples/hs015_ffi.rs), a port of the [C example](https://github.com/cvanaret/Uno/blob/main/interfaces/C/example/example_hs015.c).
