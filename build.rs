fn main() {
    println!("cargo:rerun-if-changed=vendor/sdust/sdust.cpp");
    println!("cargo:rerun-if-changed=vendor/sdust/sdust.h");
    println!("cargo:rerun-if-changed=src/native/sdust_bridge.cpp");

    cc::Build::new()
        .cpp(true)
        .std("c++11")
        .include("vendor/sdust")
        .file("vendor/sdust/sdust.cpp")
        .file("src/native/sdust_bridge.cpp")
        .compile("seqtoid_sdust");

    // Explicit runtime linkage for the two supported build targets.
    // Keep these directives after the native archive compilation.
    match std::env::var("CARGO_CFG_TARGET_OS").as_deref() {
        Ok("macos") => {
            println!("cargo:rustc-link-lib=dylib=c++");
        }
        Ok("linux") => {
            println!("cargo:rustc-link-lib=dylib=stdc++");
        }
        _ => {}
    }
}
