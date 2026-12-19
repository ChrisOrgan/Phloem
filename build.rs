//! Gives phloem.exe its icon on Windows.

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=assets/logo/phloem.ico");
    #[cfg(windows)]
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        // Without the Windows SDK's resource compiler, Phloem still builds, only without the icon.
        if let Err(e) = winresource::WindowsResource::new().set_icon("assets/logo/phloem.ico").set("FileDescription", "Phloem").set("ProductName", "Phloem").set("LegalCopyright", "© 2026 Chris Organ. MIT license.").compile() {
            println!("cargo:warning=phloem.exe will have no icon: {e}");
        }
    }
}
