#[cfg(test)]
mod fastp_saved_input_audit {
    use super::*;
    use crate::cli::Arguments;
    use crate::config::defs::*;
    use crate::utils::system::{detect_ram, generate_rng};
    use rayon::ThreadPoolBuilder;
    use tokio::sync::Semaphore;
    use log::LevelFilter;
    use tokio::io::AsyncWriteExt;
    // CONFIG_HELPER

    #[tokio::test(flavor = "multi_thread", worker_threads = 8)]
    #[ignore = "requires FASTP_AUDIT_INPUT, FASTP_AUDIT_BASELINE, FASTP_AUDIT_OUT"]
    async fn audit_fastp_saved_input() -> anyhow::Result<()> {
        let input = PathBuf::from(std::env::var("FASTP_AUDIT_INPUT")?);
        let baseline = PathBuf::from(std::env::var("FASTP_AUDIT_BASELINE")?);
        let out = PathBuf::from(std::env::var("FASTP_AUDIT_OUT")?);
        anyhow::ensure!(input.is_file() && baseline.is_file(), "Missing input");
        let version = std::process::Command::new("fastp").arg("--version").output()?;
        let version_text = format!("{}{}", String::from_utf8_lossy(&version.stdout), String::from_utf8_lossy(&version.stderr));
        anyhow::ensure!(version.status.success() && version_text.split_whitespace().any(|s| s == "1.4.0" || s == "v1.4.0"), "Expected fastp 1.4.0: {}", version_text);
        std::fs::create_dir(&out)?;
        std::fs::write(out.join("fastp.version.txt"), version_text)?;
        let mut cfg = (*create_test_run_config()).clone();
        cfg.out_dir = out.clone();
        cfg.args.threads = 32;
        cfg.max_cores = 32;
        cfg.physical_cores = 32;
        cfg.args.adapter_fasta = None;
        cfg.args.verbose = true;
        let cfg = Arc::new(cfg);
        anyhow::ensure!(cfg.thread_allocation(FASTP_TAG, None) == 32, "Expected 32 fastp threads");
        let parsed = crate::utils::streams::parse_fastq(
            tokio::fs::File::open(&input).await?, &cfg, StreamDataType::IlluminaFastq).await?;
        // Invoke the actual private production function, including its output fanout and counter.
        let (mut stream, tasks, routers, count) = fastp_qc(cfg, true, ReceiverStream::new(parsed)).await?;
        let dest = out.join("rust_filtered.fastq");
        let mut writer = tokio::io::BufWriter::new(tokio::fs::OpenOptions::new()
            .write(true).create_new(true).open(&dest).await?);
        let mut bytes = 0u64;
        while let Some(item) = stream.next().await {
            let data = crate::utils::streams::ToBytes::to_bytes(&item)?;
            writer.write_all(&data).await?;
            bytes += data.len() as u64;
        }
        writer.flush().await?;
        drop(writer);
        for task in tasks { task.await??; }
        for router in routers { router.await??; }
        let reads = count.await??;
        let cmp = std::process::Command::new("cmp").arg(&baseline).arg(&dest).output()?;
        std::fs::write(out.join("cmp.stdout.txt"), &cmp.stdout)?;
        std::fs::write(out.join("cmp.stderr.txt"), &cmp.stderr)?;
        let pass = cmp.status.success() && reads == 102914094;
        let report = serde_json::json!({
            "status": if pass { "PASS" } else { "REQUIRES_REVIEW" },
            "byte_identical_to_standalone_output": cmp.status.success(),
            "cmp_exit_code": cmp.status.code(), "individual_records": reads,
            "expected_records": 102914094u64, "output_bytes": bytes,
            "scope": "Actual current fastp_qc on saved input; not historical live-output capture"
        });
        std::fs::write(out.join("comparison.json"), serde_json::to_vec_pretty(&report)?)?;
        println!("{}", serde_json::to_string_pretty(&report)?);
        anyhow::ensure!(pass, "Not byte-identical: review records/order before concluding biological divergence");
        Ok(())
    }
}
