# Checklists

The purpose of this page is to collate a series of checklists for commonly performed changes to the source code of Uno.

In each case, copy the checklist into the description of the pull request.

## Making a release of Uno

In preparation for an Uno release, use the following checklist. These steps can be done in the same commit, or separately.

````
## Pre-release

- [ ] Change the version number in `CITATION.cff`
- [ ] Change the version number in `CMakeLists.txt`
- [ ] Change the version number in `interfaces/C/Uno_C_API.h` (CMake checks that it matches `CMakeLists.txt`)
- [ ] If the C API or its ABI changed incompatibly (removed or renamed function or constant, changed signature,
      changed value of a constant), bump the major version: the soname of the shared library (`libuno.so.<major>`) is
      the major version, so that programs compiled against the previous major version refuse to load the new library
- [ ] Change the version number in `interfaces/Fortran/uno_c.f90`
- [ ] Regenerate the Rust bindings (`interfaces/Rust/uno-solver-sys/generate_bindings.sh`): the version in
      `interfaces/Rust/uno-solver-sys/src/ffi.rs` selects the release binaries downloaded by `uno-solver-sys`, and the
      `test-rust-crates` job of the release workflow fails if it differs from the tag
- [ ] Making a release of the Rust crates: bump the versions in `interfaces/Rust/uno-solver-sys/Cargo.toml` and
      `interfaces/Rust/uno-solver/Cargo.toml`, and the exact (`=`) requirement of `uno-solver` on `uno-solver-sys`
- [ ] Making a release of `unopy`
  - [ ] Change the version number in `pyproject.toml`
  - [ ] The title of the test commit should start with `[unopy] Test release`
- [ ] The PR should have the title `[Release] Prep for vX.Y.Z.`
- [ ] The commit messages in this PR do not contain `[ci skip]`

## Post-release

- `Uno_jll.jl` and `UnoSolver.jl`
  - [ ] Update the [Yggdrasil tarballs](https://github.com/JuliaPackaging/Yggdrasil/blob/master/U/Uno/build_tarballs.jl)
  - [ ] Change the `Uno_jll` version number in `interfaces/Julia/Project.toml`
  - [ ] Change the patch version number in `interfaces/Julia/Project.toml`
- `uno-solver-sys` and `uno-solver`
  - [ ] Once the `test-rust-crates` job of the release workflow has passed, publish the crates from the release tag
        (`cd interfaces/Rust && cargo publish --workspace`)
- [ ] Update the logo in [the Github settings](https://github.com/cvanaret/Uno/settings)
- [ ] Write release notes once release and artifacts are available
````

## Adding a function to the C API

````
- [ ] Declare it with `UNO_API` in `interfaces/C/Uno_C_API.h` (otherwise the shared library does not export it)
- [ ] Document the status codes it can return
- [ ] Regenerate the Julia and Fortran wrappers (`interfaces/Julia/gen/wrapper_julia.jl` and `wrapper_fortran.jl`)
- [ ] Regenerate the Rust bindings (`interfaces/Rust/uno-solver-sys/generate_bindings.sh`), and expose the function
      in the safe API (`interfaces/Rust/uno-solver`) if relevant
````

## Making a release of `UnoSolver.jl`

In preparation for an `UnoSolver.jl` release, use the following checklist.

````
## Pre-release

- [ ] Change the version number in `interfaces/Julia/Project.toml`
- [ ] The title of the PR should start with `[UnoSolver.jl] Release`
- [ ] Tag the register bot in a commit: `@JuliaRegistrator register subdir="interfaces/Julia"
````

## Making a release of `unopy`

In preparation for an `unopy` release, use the following checklists: first for the test release to [TestPyPI](https://test.pypi.org/project/unopy) and the corresponding tests with `pip install`, then for the actual release to [PyPI](https://pypi.org/project/unopy) and the corresponding tests with `pip install`.

````
## Test release

- [ ] Change the version number in `pyproject.toml`
- [ ] The title of the test commit should start with `[unopy] Test release`

## Pre-release

- [ ] Change the version number in `pyproject.toml`
- [ ] The title of the PR should start with `[unopy] Release`
````
