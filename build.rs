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
}