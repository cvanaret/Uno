// Copyright (c) 2026 Charlie Vanaret
// Licensed under the MIT license. See LICENSE file in the project directory for details.

// Finds the Uno shared library (libuno), in this order:
// 1. UNO_LIB_DIR: the directory that contains libuno (e.g. your own build of Uno);
// 2. pkg-config (uno.pc, installed with the shared library), if the version of the installed Uno is that of the
//    bindings (UNO_NO_PKG_CONFIG disables it);
// 3. with the "download" feature (default):
//    - UNO_BINARIES: a local archive of the Uno binaries (e.g. for an offline build), or
//    - the prebuilt binaries of the GitHub release whose version is that of the bindings (src/ffi.rs), downloaded
//      with curl and extracted with tar (or unzip) into OUT_DIR.
// Otherwise, the build fails with an explanation.
//
// In a checkout of the Uno repository (including a git dependency), the C API may differ from that of an installed
// Uno or of a release with the same version: only UNO_LIB_DIR and UNO_BINARIES are used.
//
// The directory of libuno is passed to the dependent build scripts (DEP_UNO_LIB_DIR) and to the crate
// (uno_solver_sys::LIBRARY_DIR). `cargo run` and `cargo test` find a downloaded libuno at runtime.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const RELEASES_URL: &str = "https://github.com/cvanaret/Uno/releases/download";

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=src/ffi.rs");
    for variable in ["UNO_LIB_DIR", "UNO_BINARIES", "UNO_BINARIES_URL", "DOCS_RS"] {
        println!("cargo:rerun-if-env-changed={variable}");
    }

    // docs.rs: no network access, nothing is linked
    if env::var_os("DOCS_RS").is_some() {
        return;
    }

    let lib_dir = find_libuno().unwrap_or_else(|error| panic!("\n\nuno-solver-sys: {error}\n\n"));
    println!("cargo:rustc-link-search=native={}", lib_dir.display());
    // metadata for the dependent build scripts (DEP_UNO_LIB_DIR) and for the crate (LIBRARY_DIR)
    println!("cargo:lib_dir={}", lib_dir.display());
    println!("cargo:rustc-env=UNO_SOLVER_SYS_LIBRARY_DIR={}", lib_dir.display());
    // the examples of this crate find libuno at runtime (does not propagate to dependent crates)
    // (-Xlinker: the directory may contain commas)
    if env::var("CARGO_CFG_TARGET_FAMILY").as_deref() == Ok("unix") {
        for argument in ["-Xlinker", "-rpath", "-Xlinker", &lib_dir.display().to_string()] {
            println!("cargo:rustc-link-arg={argument}");
        }
    }
}

// the directory that contains libuno
fn find_libuno() -> Result<PathBuf, String> {
    if let Some(lib_dir) = absolute_path_variable("UNO_LIB_DIR")? {
        return Ok(lib_dir);
    }
    let version = bindings_version()?;
    let download = env::var_os("CARGO_FEATURE_DOWNLOAD").is_some();
    if in_uno_repository() {
        if download && env::var_os("UNO_BINARIES").is_some() {
            return prebuilt_binaries(&version);
        }
        return Err(format!(
            "this crate is built from a checkout of the Uno repository, whose C API may differ from that of an \
             installed Uno or of the release v{version}. Set UNO_LIB_DIR to the directory of your build of libuno \
             (or UNO_BINARIES to an archive of the binaries, with the feature \"download\")"
        ));
    }
    if let Some(lib_dir) = pkg_config(&version) {
        return Ok(lib_dir);
    }
    if download {
        return prebuilt_binaries(&version);
    }
    Err(format!(
        "libuno v{version} not found: set UNO_LIB_DIR to the directory that contains libuno, install Uno v{version} \
         (shared library) where pkg-config finds it, or enable the feature \"download\""
    ))
}

// the value of an environment variable that contains a path, which must be absolute: a relative path would be relative
// to the directory of this crate, not to the current directory of the user
fn absolute_path_variable(variable: &str) -> Result<Option<PathBuf>, String> {
    match env::var_os(variable) {
        Some(path) if Path::new(&path).is_absolute() => Ok(Some(PathBuf::from(path))),
        Some(path) => Err(format!("{variable} must be an absolute path (it is {})", Path::new(&path).display())),
        None => Ok(None),
    }
}

// whether the crate is built from a checkout of the Uno repository (interfaces/Rust/uno-solver-sys)
fn in_uno_repository() -> bool {
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    manifest_dir.join("../../C/Uno_C_API.h").exists() && manifest_dir.join("../../../uno/Uno.hpp").exists()
}

// the directory of libuno installed with uno.pc, if its version is that of the bindings. Its environment variables
// (PKG_CONFIG_PATH, UNO_NO_PKG_CONFIG, ...) are tracked (env_metadata)
fn pkg_config(version: &str) -> Option<PathBuf> {
    match pkg_config::Config::new().cargo_metadata(false).env_metadata(true).probe("uno") {
        Ok(library) if library.version == version => {
            let lib_dir = library.link_paths.into_iter().next().or_else(|| {
                pkg_config::get_variable("uno", "libdir").ok().filter(|dir| !dir.is_empty()).map(PathBuf::from)
            });
            match lib_dir {
                // without "..": uno.pc is relocatable (its prefix is relative to its directory)
                Some(lib_dir) => Some(fs::canonicalize(&lib_dir).unwrap_or(lib_dir)),
                None => {
                    println!(
                        "cargo:warning=uno-solver-sys: ignoring the Uno found by pkg-config: uno.pc has no libdir"
                    );
                    None
                }
            }
        }
        Ok(library) => {
            println!(
                "cargo:warning=uno-solver-sys: ignoring Uno v{} found by pkg-config: the bindings are those of v{version}",
                library.version
            );
            None
        }
        Err(_) => None,
    }
}

// the version of Uno whose header the bindings were generated from
fn bindings_version() -> Result<String, String> {
    let ffi = fs::read_to_string("src/ffi.rs").map_err(|error| format!("cannot read src/ffi.rs: {error}"))?;
    // e.g. "pub const UNO_VERSION_MAJOR: u32 = 2;" (the type is that given by bindgen to the macro)
    let component = |name: &str| -> Result<String, String> {
        let prefix = format!("pub const {name}: ");
        ffi.lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .and_then(|line| line.split_once(" = "))
            .and_then(|(_, value)| value.strip_suffix(';'))
            .map(str::to_owned)
            .ok_or_else(|| format!("cannot find {name} in src/ffi.rs"))
    };
    Ok(format!(
        "{}.{}.{}",
        component("UNO_VERSION_MAJOR")?,
        component("UNO_VERSION_MINOR")?,
        component("UNO_VERSION_PATCH")?
    ))
}

// the platform of the release binaries (BinaryBuilder triplet) and the extension of the archive
fn release_platform() -> Result<(&'static str, &'static str), String> {
    let arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    let os = env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    let target_env = env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    match (arch.as_str(), os.as_str(), target_env.as_str()) {
        ("x86_64", "linux", "gnu") => Ok(("x86_64-linux-gnu-cxx11", "tar.gz")),
        ("aarch64", "linux", "gnu") => Ok(("aarch64-linux-gnu-cxx11", "tar.gz")),
        ("x86_64", "macos", _) => Ok(("x86_64-apple-darwin-cxx11", "tar.gz")),
        ("aarch64", "macos", _) => Ok(("aarch64-apple-darwin-cxx11", "tar.gz")),
        ("x86_64", "windows", _) => Ok(("x86_64-w64-mingw32-cxx11", "zip")),
        _ => Err(format!(
            "no prebuilt Uno binaries for the target {}. Build Uno from source and set UNO_LIB_DIR to the directory \
             that contains libuno",
            env::var("TARGET").unwrap_or_default()
        )),
    }
}

// downloads (or reuses) and extracts the release binaries; returns the directory that contains libuno
fn prebuilt_binaries(version: &str) -> Result<PathBuf, String> {
    let (platform, extension) = release_platform()?;
    let out_dir = PathBuf::from(env::var("OUT_DIR").map_err(|_| "OUT_DIR is not set".to_string())?);
    let install_dir = out_dir.join(format!("uno-v{version}-{platform}"));
    let lib_dir = install_dir.join("lib");
    // the source of the binaries: reused if already extracted from the same source
    let source = match absolute_path_variable("UNO_BINARIES")? {
        Some(archive) => archive.display().to_string(),
        None => {
            let base_url = env::var("UNO_BINARIES_URL").unwrap_or_else(|_| RELEASES_URL.to_string());
            format!("{base_url}/v{version}/Uno_binaries.v{version}.{platform}.{extension}")
        }
    };
    let complete = install_dir.join(".complete");
    if fs::read_to_string(&complete).is_ok_and(|previous| previous == source) {
        return Ok(lib_dir);
    }

    let archive = if env::var("UNO_BINARIES").is_ok() {
        PathBuf::from(&source)
    } else {
        let archive = out_dir.join(format!("Uno_binaries.v{version}.{platform}.{extension}"));
        download(&source, &archive)?;
        archive
    };

    if install_dir.exists() {
        fs::remove_dir_all(&install_dir).map_err(|error| format!("cannot clean {}: {error}", install_dir.display()))?;
    }
    let extracted = out_dir.join("extracted");
    if extracted.exists() {
        fs::remove_dir_all(&extracted).map_err(|error| format!("cannot clean {}: {error}", extracted.display()))?;
    }
    fs::create_dir_all(&extracted).map_err(|error| format!("cannot create {}: {error}", extracted.display()))?;
    extract(&archive, &extracted)?;

    // libuno is in lib/ (bin/ for Windows DLLs) and its dependencies in deps/: they are gathered in a single
    // directory, where libuno finds its dependencies ($ORIGIN, @loader_path, or the directory of the DLL)
    fs::create_dir_all(&lib_dir).map_err(|error| format!("cannot create {}: {error}", lib_dir.display()))?;
    for folder in ["lib", "bin", "deps"] {
        let folder = extracted.join(folder);
        let Ok(entries) = fs::read_dir(&folder) else { continue };
        for entry in entries.flatten() {
            let name = entry.file_name();
            let name = name.to_string_lossy();
            // keep the shared libraries only (and the import library of libuno on Windows)
            let keep =
                name.contains(".so") || name.ends_with(".dylib") || name.ends_with(".dll") || name == "libuno.dll.a";
            if keep {
                fs::rename(entry.path(), lib_dir.join(&*name))
                    .map_err(|error| format!("cannot move {}: {error}", entry.path().display()))?;
            }
        }
    }
    let _ = fs::remove_dir_all(&extracted);
    if env::var("UNO_BINARIES").is_err() {
        let _ = fs::remove_file(&archive);
    }

    let library = match env::var("CARGO_CFG_TARGET_OS").as_deref() {
        Ok("macos") => "libuno.dylib",
        Ok("windows") => "libuno.dll",
        _ => "libuno.so",
    };
    let library_path = lib_dir.join(library);
    if !library_path.exists() {
        return Err(format!("{library} not found in the Uno binaries {}", archive.display()));
    }
    // macOS: the install name of libuno is @rpath/libuno.dylib. An absolute install name lets the executables find
    // libuno without rpath or DYLD_LIBRARY_PATH
    if env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") {
        run(Command::new("install_name_tool").arg("-id").arg(&library_path).arg(&library_path))?;
        // install_name_tool invalidates the code signature, and arm64 macOS does not load a library with an invalid
        // signature: sign it again (ad hoc)
        run(Command::new("codesign").args(["--force", "--sign", "-"]).arg(&library_path))?;
    }

    fs::write(&complete, &source).map_err(|error| format!("cannot write {}: {error}", complete.display()))?;
    Ok(lib_dir)
}

fn run(command: &mut Command) -> Result<(), String> {
    let description = format!("{command:?}");
    let status = command.status().map_err(|error| format!("cannot run {description}: {error}"))?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("{description} failed ({status})"))
    }
}

fn download(url: &str, archive: &Path) -> Result<(), String> {
    run(Command::new("curl")
        .args(["--fail", "--location", "--silent", "--show-error", "--retry", "3", "--output"])
        .arg(archive)
        .arg(url))
    .map_err(|error| {
        format!(
            "cannot download the Uno binaries from {url}: {error}.\nDownload them manually and set UNO_BINARIES to the \
             path of the archive, or set UNO_LIB_DIR to the directory that contains libuno"
        )
    })
}

fn extract(archive: &Path, destination: &Path) -> Result<(), String> {
    let is_zip = archive.extension().is_some_and(|extension| extension == "zip");
    let mut commands: Vec<Command> = Vec::new();
    if cfg!(windows) {
        // the tar of Windows (bsdtar, which extracts zip archives) first: GNU tar (e.g. from Git Bash) does not
        // extract zip archives, and takes "C:..." for a remote host
        if let Some(system_root) = env::var_os("SystemRoot") {
            let mut tar = Command::new(Path::new(&system_root).join("System32").join("tar.exe"));
            tar.arg("-xf").arg(archive).arg("-C").arg(destination);
            commands.push(tar);
        }
    }
    let mut tar = Command::new("tar");
    tar.arg("-xf").arg(archive).arg("-C").arg(destination);
    commands.push(tar);
    if is_zip {
        let mut unzip = Command::new("unzip");
        unzip.arg("-q").arg(archive).arg("-d").arg(destination);
        commands.push(unzip);
        if cfg!(windows) {
            let mut powershell = Command::new("powershell");
            powershell.args(["-NoProfile", "-NonInteractive", "-Command"]).arg(format!(
                "Expand-Archive -LiteralPath '{}' -DestinationPath '{}' -Force",
                archive.display(),
                destination.display()
            ));
            commands.push(powershell);
        }
    }
    let mut errors = Vec::new();
    for mut command in commands {
        match run(&mut command) {
            Ok(()) => return Ok(()),
            Err(error) => errors.push(error),
        }
    }
    Err(format!("cannot extract the Uno binaries {}: {}", archive.display(), errors.join("; ")))
}
