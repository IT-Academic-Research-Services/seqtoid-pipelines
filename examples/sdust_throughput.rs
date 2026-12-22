//! Run one benchmark case per process. Input is loaded before timing.
use anyhow::{anyhow, Result};
use bytes::Bytes;
use seqtoid_pipelines::utils::sdust::{
    sdust_filter_bytes, sdust_framing_baseline_bytes,
    SdustStreamOptions, SdustStreamStats,
};
use seqtoid_pipelines::utils::streams::ParseOutput;
use std::{fs::File, io::Read, sync::Arc, time::Instant};
use tokio::sync::mpsc;
use tokio_stream::StreamExt;

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 10 {
        return Err(anyhow!(
            "Usage: sdust_throughput FILE MODE PAIRED WORKERS REPEATS CHUNK_KIB BATCH_MIB MAX_RECORD_MIB OUTPUT_CAPACITY\nMODE: framing|sdust; PAIRED: true|false; REPEATS excludes one warmup"
        ));
    }
    let mode = args[2].clone();
    if mode != "framing" && mode != "sdust" { return Err(anyhow!("invalid mode")); }
    let paired: bool = args[3].parse()?;
    let workers: usize = args[4].parse()?;
    let repeats: usize = args[5].parse()?;
    let chunk_size = args[6].parse::<usize>()?.checked_mul(1024).ok_or_else(|| anyhow!("chunk overflow"))?;
    let batch_bytes = args[7].parse::<usize>()?.checked_mul(1024 * 1024).ok_or_else(|| anyhow!("batch overflow"))?;
    let max_record_bytes = args[8].parse::<usize>()?.checked_mul(1024 * 1024).ok_or_else(|| anyhow!("record limit overflow"))?;
    // The ninth user argument is reserved for output-channel capacity.
    let output_capacity: usize = args[9].parse()?;
    if repeats == 0 || chunk_size == 0 { return Err(anyhow!("repeats and chunk size must be positive")); }
    let options = SdustStreamOptions { paired, workers, batch_bytes, max_record_bytes, output_capacity };

    // Preload once into independently owned chunks. Timed producers only clone
    // Bytes handles; no file I/O, decompression or per-chunk byte copies.
    let mut file = File::open(&args[1])?;
    let mut chunks = Vec::new();
    let mut input_bytes = 0u64;
    loop {
        let mut buffer = vec![0u8; chunk_size];
        let mut filled = 0;
        while filled < buffer.len() {
            let n = file.read(&mut buffer[filled..])?;
            if n == 0 { break; }
            filled += n;
        }
        if filled == 0 { break; }
        buffer.truncate(filled);
        input_bytes += filled as u64;
        chunks.push(Bytes::from(buffer));
    }
    if input_bytes == 0 { return Err(anyhow!("empty input")); }
    let chunks = Arc::new(chunks);
    eprintln!("Preloaded {} bytes in {} chunks; warmup then {} timed runs", input_bytes, chunks.len(), repeats);
    let runtime = tokio::runtime::Builder::new_multi_thread().worker_threads(2).enable_all().build()?;
    println!("mode,workers,run,seconds,input_bytes,output_bytes,input_reads,input_bases,kept_reads,rejected_fragments,input_MiB_s,reads_s,bases_s");
    let mut reference: Option<(SdustStreamStats, u64)> = None;
    for run in 0..=repeats {
        let data = chunks.clone();
        let opts = options.clone();
        let (elapsed, stats, output_bytes) = runtime.block_on(async {
            let start = Instant::now();
            let (tx, rx) = mpsc::channel(2);
            let (mut stream, task) = if mode == "sdust" {
                sdust_filter_bytes(rx, opts)?
            } else {
                sdust_framing_baseline_bytes(rx, opts)?
            };
            let producer = tokio::spawn(async move {
                for chunk in data.iter() {
                    tx.send(ParseOutput::Bytes(chunk.clone())).await
                        .map_err(|_| anyhow!("benchmark input receiver closed"))?;
                }
                Ok::<(), anyhow::Error>(())
            });
            let mut output_bytes = 0u64;
            let mut invalid_output = false;
            while let Some(item) = stream.next().await {
                match item {
                    ParseOutput::Bytes(b) => output_bytes += b.len() as u64,
                    _ => invalid_output = true,
                }
            }
            // Join both even if one failed; report stage failure first.
            let stage = task.await;
            let produced = producer.await;
            let stats = stage??;
            produced??;
            if invalid_output { return Err(anyhow!("non-byte output")); }
            Ok::<_, anyhow::Error>((start.elapsed().as_secs_f64(), stats, output_bytes))
        })?;
        if let Some(expected) = reference {
            if expected != (stats, output_bytes) { return Err(anyhow!("counts changed between repetitions")); }
        } else { reference = Some((stats, output_bytes)); }
        if mode == "framing" && (output_bytes != input_bytes || stats.input_reads != stats.kept_reads) {
            return Err(anyhow!("framing baseline lost data"));
        }
        if run == 0 { eprintln!("Warmup: {:.3} s", elapsed); continue; }
        println!("{},{},{},{:.6},{},{},{},{},{},{},{:.3},{:.3},{:.3}",
                 mode, workers, run, elapsed, input_bytes, output_bytes,
                 stats.input_reads, stats.input_bases, stats.kept_reads, stats.rejected_fragments,
                 input_bytes as f64 / 1048576.0 / elapsed,
                 stats.input_reads as f64 / elapsed, stats.input_bases as f64 / elapsed);
    }
    Ok(())
}
