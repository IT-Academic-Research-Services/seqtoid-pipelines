    // Audit-only test: uses production helpers, not a replacement FASTQ parser.
    #[tokio::test(flavor = "multi_thread", worker_threads = 8)]
    #[ignore = "requires ERCC_AUDIT_BAM, ERCC_AUDIT_BASELINE, ERCC_AUDIT_OUT"]
    async fn audit_saved_ercc_bam_boundary() -> Result<()> {
        use crate::config::defs::{SamtoolsSubcommand, SAMTOOLS_TAG};
        use crate::utils::command::{generate_cli, samtools::SamtoolsConfig};
        use crate::utils::fastx::stream_record_counter;
        use tokio::io::AsyncWriteExt;

        let bam = PathBuf::from(std::env::var("ERCC_AUDIT_BAM")?);
        let baseline = PathBuf::from(std::env::var("ERCC_AUDIT_BASELINE")?);
        let out = PathBuf::from(std::env::var("ERCC_AUDIT_OUT")?);
        anyhow::ensure!(bam.is_file() && baseline.is_file(), "Missing input file");
        // Refuse to overwrite any previous audit.
        std::fs::create_dir(&out)?;
        let config = create_test_run_config();
        let extraction = SamtoolsConfig::new(SamtoolsSubcommand::Fastq)
            .option("-@", config.thread_allocation(SAMTOOLS_TAG, Some("fastq")).to_string())
            .option("-c", "6").flag("-f13").flag("-N").positional("-");
        let args = generate_cli(SAMTOOLS_TAG, &config, Some(&extraction))?;
        std::fs::write(out.join("samtools.args.json"), serde_json::to_vec_pretty(&args)?)?;
        let input = parse_bytes(tokio::fs::File::open(&bam).await?, &config,
                                StreamDataType::JustBytes).await?;
        let (child, input_task, stderr_task) = stream_to_cmd(
            config.clone(), input, SAMTOOLS_TAG, args, StreamDataType::JustBytes,
            true, Some(out.join("samtools.stderr.txt"))).await?;
        let parsed = {
            let mut guard = child.lock().await;
            parse_child_output(&mut guard, ChildStream::Stdout, ParseMode::Fastq, &config).await?
        };
        let (branches, router) = fanout_to_channels(
            ReceiverStream::new(parsed), 2, "bt2_filtered_count", &config,
            StreamDataType::IlluminaFastq).await?;
        let mut branches = branches.into_iter();
        let downstream = branches.next().unwrap();
        let counter = branches.next().unwrap();
        let count_task = tokio::spawn(async move { stream_record_counter(counter, false).await });

        // cat substitutes only for the fastp consumer. The bytes delivered to it
        // are produced by the SAME stream_to_cmd serializer used for fastp stdin.
        let (sink, sink_task, sink_stderr) = stream_to_cmd(
            config.clone(), downstream, "cat", vec![], StreamDataType::JustBytes,
            true, Some(out.join("cat.stderr.txt"))).await?;
        let mut stdout = { sink.lock().await.stdout.take().ok_or_else(|| anyhow!("Missing cat stdout"))? };
        let mut output = tokio::fs::OpenOptions::new().write(true).create_new(true)
            .open(out.join("rust_retained.fastq")).await?;
        let output_bytes = tokio::io::copy(&mut stdout, &mut output).await?;
        output.flush().await?;
        drop(output);
        input_task.await??;
        stderr_task.await??;
        sink_task.await??;
        sink_stderr.await??;
        router.await??;
        let stats = count_task.await??;
        let comparison = std::process::Command::new("cmp")
            .arg(&baseline).arg(out.join("rust_retained.fastq")).output()?;
        std::fs::write(out.join("cmp.stdout.txt"), &comparison.stdout)?;
        std::fs::write(out.join("cmp.stderr.txt"), &comparison.stderr)?;
        let pass = comparison.status.success() && stats.reads == 109596470;
        let report = serde_json::json!({
            "status": if pass { "PASS" } else { "FAIL" },
            "individual_records": stats.reads,
            "expected_records": 109596470u64,
            "output_bytes": output_bytes,
            "byte_identical_to_independent_baseline": comparison.status.success(),
            "cmp_exit_code": comparison.status.code(),
            "scope": "Current production helpers on saved SRR606249 BAM; not a capture of the historical live run",
            "configuration": "Repository create_test_run_config; eight runtime workers; not historical resource configuration"
        });
        std::fs::write(out.join("comparison.json"), serde_json::to_vec_pretty(&report)?)?;
        println!("{}", serde_json::to_string_pretty(&report)?);
        anyhow::ensure!(pass, "Boundary comparison failed; inspect comparison.json and cmp output");
        Ok(())
    }

