// Links the Uno shared library (libuno).
// The directory that contains libuno is given by the UNO_LIB_DIR environment variable (default: /usr/local/lib).
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=UNO_LIB_DIR");
    let lib_dir = std::env::var("UNO_LIB_DIR").unwrap_or_else(|_| "/usr/local/lib".to_string());
    println!("cargo:rustc-link-search=native={lib_dir}");
    println!("cargo:rustc-link-lib=dylib=uno");
    // the tests and examples of this crate find libuno at runtime without LD_LIBRARY_PATH (does not propagate to
    // dependent crates)
    if std::env::var("CARGO_CFG_TARGET_FAMILY").as_deref() == Ok("unix") {
        println!("cargo:rustc-link-arg=-Wl,-rpath,{lib_dir}");
    }
}
