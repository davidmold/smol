//! Compile the kernels to PTX with nvcc (NVCC, default /usr/local/cuda/bin/nvcc). No
//! floating-point contraction, IEEE division and denormals: the kernels must round as the CPU does.

use std::process::Command;

fn main() {
    let out = std::env::var("OUT_DIR").unwrap();
    let nvcc = std::env::var("NVCC").unwrap_or_else(|_| "/usr/local/cuda/bin/nvcc".into());
    let arch = std::env::var("SMOL_GPU_ARCH").unwrap_or_else(|_| "sm_120".into());
    println!("cargo:rerun-if-changed=kernels/phased.cu");
    println!("cargo:rerun-if-changed=kernels/vesicles.cu");
    println!("cargo:rerun-if-env-changed=NVCC");
    println!("cargo:rerun-if-env-changed=SMOL_GPU_ARCH");
    let ptx = format!("{out}/phased.ptx");
    println!("cargo:rerun-if-env-changed=SMOL_GPU_NO_NVCC");
    if std::env::var("SMOL_GPU_NO_NVCC").is_ok() {
        // type-checking the host code on a machine without CUDA; the binary cannot run
        std::fs::write(&ptx, "").unwrap();
        return;
    }
    let st = Command::new(&nvcc)
        .args(["-ptx", &format!("-arch={arch}"), "--fmad=false", "-prec-div=true", "-prec-sqrt=true", "-ftz=false", "-O3", "-o", &ptx, "kernels/phased.cu"])
        .status()
        .unwrap_or_else(|e| panic!("cannot run {nvcc}: {e}"));
    assert!(st.success(), "nvcc failed");
}
