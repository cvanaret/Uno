// The tests and examples of this crate find libuno at runtime without LD_LIBRARY_PATH. The directory of libuno is
// given by uno-solver-sys (links = "uno"). Does not propagate to dependent crates.
fn main() {
    println!("cargo:rerun-if-env-changed=DEP_UNO_LIB_DIR");
    if let Ok(lib_dir) = std::env::var("DEP_UNO_LIB_DIR") {
        if std::env::var("CARGO_CFG_TARGET_FAMILY").as_deref() == Ok("unix") {
            println!("cargo:rustc-link-arg=-Wl,-rpath,{lib_dir}");
        }
    }
}
