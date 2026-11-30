//! Ordered, bounded FASTQ Bytes -> Bytes sDUST filtering.
use super::SdustDetector;
use crate::utils::streams::ParseOutput;
use anyhow::{anyhow, Result};
use bytes::Bytes;
use std::ops::Range;
use std::sync::{mpsc as std_mpsc, Arc};
use tokio::sync::mpsc;
use tokio::task::JoinHandle;
use tokio_stream::wrappers::ReceiverStream;

#[derive(Debug, Clone)]
pub struct SdustStreamOptions {
    pub paired: bool,
    pub workers: usize,
    /// Soft batch target; batches end only at a complete fragment boundary.
    pub batch_bytes: usize,
    /// Hard limit for one serialized FASTQ record, including all four lines.
    pub max_record_bytes: usize,
    /// Number of output chunks buffered by the channel (not bytes).
    pub output_capacity: usize,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct SdustStreamStats {
    pub input_fragments: u64,
    pub kept_fragments: u64,
    pub rejected_fragments: u64,
    pub input_reads: u64,
    pub kept_reads: u64,
    pub input_bases: u64,
    pub kept_bases: u64,
}

#[derive(Debug)]
struct Fragment {
    record: Range<usize>,
    sequences: Vec<Range<usize>>,
}
struct Batch {
    bytes: Vec<u8>,
    fragments: Vec<Fragment>,
}
struct Job {
    batch: Arc<Batch>,
    fragments: Range<usize>,
}
struct Worker {
    jobs: std_mpsc::SyncSender<Job>,
    results: std_mpsc::Receiver<Result<Vec<bool>>>,
}

/// Start a shared streaming stage. The caller MUST await the completion handle
/// and propagate its error: output EOF alone does not establish success.
///
/// Input must be four-line FASTQ bytes, as emitted by fastp. Wrapped FASTQ is
/// deliberately unsupported. Paired mode requires adjacent R1/R2 records;
/// it preserves that upstream pairing rather than attempting to repair it.
pub fn sdust_filter_bytes(
    input: mpsc::Receiver<ParseOutput>,
    options: SdustStreamOptions,
) -> Result<(ReceiverStream<ParseOutput>, JoinHandle<Result<SdustStreamStats>>)> {
    start_filter(input, options, true)
}

/// Benchmark baseline: identical framing, dispatch, ordered collection and
/// output copying, but no detector calls. All valid fragments are retained.
/// This is NOT a biological filtering mode; do not use it in a pipeline.
#[doc(hidden)]
pub fn sdust_framing_baseline_bytes(
    input: mpsc::Receiver<ParseOutput>,
    options: SdustStreamOptions,
) -> Result<(ReceiverStream<ParseOutput>, JoinHandle<Result<SdustStreamStats>>)> {
    start_filter(input, options, false)
}

fn start_filter(
    input: mpsc::Receiver<ParseOutput>,
    options: SdustStreamOptions,
    filter_enabled: bool,
) -> Result<(ReceiverStream<ParseOutput>, JoinHandle<Result<SdustStreamStats>>)> {
    if options.workers == 0 || options.batch_bytes == 0
        || options.max_record_bytes == 0 || options.output_capacity == 0 {
        return Err(anyhow!("sDUST: workers, batch size, record limit and output capacity must be positive"));
    }
    let (output, rx) = mpsc::channel(options.output_capacity);
    let task = tokio::task::spawn_blocking(move || {
        std::thread::scope(|scope| {
            let mut workers = Vec::with_capacity(options.workers);
            for _ in 0..options.workers {
                let (job_tx, job_rx) = std_mpsc::sync_channel::<Job>(1);
                let (result_tx, result_rx) = std_mpsc::sync_channel(1);
                scope.spawn(move || {
                    // Construct and destroy native storage on this worker.
                    let mut detector = if filter_enabled {
                        Some(SdustDetector::new())
                    } else { None };
                    while let Ok(job) = job_rx.recv() {
                        let result = (|| -> Result<Vec<bool>> {
                            if !filter_enabled {
                                return Ok(vec![true; job.fragments.len()]);
                            }
                            let detector = detector.as_mut().expect("filter context")
                                .as_mut().map_err(|e| anyhow!("sDUST worker initialization: {e}"))?;
                            let mut decisions = Vec::with_capacity(job.fragments.len());
                            for index in job.fragments {
                                let fragment = &job.batch.fragments[index];
                                let mut keep = true;
                                for sequence in &fragment.sequences {
                                    if !detector.evaluate(&job.batch.bytes[sequence.clone()])?
                                        .passes_legacy_filter() {
                                        keep = false;
                                        break;
                                    }
                                }
                                decisions.push(keep);
                            }
                            Ok(decisions)
                        })();
                        if result_tx.send(result).is_err() { break; }
                    }
                });
                workers.push(Worker { jobs: job_tx, results: result_rx });
            }
            // On every return path, dropping workers closes job channels;
            // scoped threads then finish and release their native contexts.
            run(input, output, &options, &workers)
        })
    });
    Ok((ReceiverStream::new(rx), task))
}

fn flush(
    batch: Batch,
    workers: &[Worker],
    output: &mpsc::Sender<ParseOutput>,
    stats: &mut SdustStreamStats,
) -> Result<()> {
    if batch.fragments.is_empty() { return Ok(()); }
    let batch = Arc::new(batch);
    let active = workers.len().min(batch.fragments.len());
    let per_worker = (batch.fragments.len() + active - 1) / active;
    let mut dispatched = 0;
    for (index, worker) in workers.iter().take(active).enumerate() {
        let start = index * per_worker;
        if start >= batch.fragments.len() { break; }
        let end = (start + per_worker).min(batch.fragments.len());
        worker.jobs.send(Job { batch: batch.clone(), fragments: start..end })
            .map_err(|_| anyhow!("sDUST: worker stopped before receiving batch"))?;
        dispatched += 1;
    }
    // Receive in partition order, not completion order.
    let mut decisions = Vec::with_capacity(batch.fragments.len());
    for worker in workers.iter().take(dispatched) {
        decisions.extend(worker.results.recv()
            .map_err(|_| anyhow!("sDUST: worker stopped without returning decisions"))??);
    }
    if decisions.len() != batch.fragments.len() {
        return Err(anyhow!("sDUST: internal decision-count mismatch"));
    }
    let mut kept = Vec::with_capacity(batch.bytes.len());
    for (fragment, keep) in batch.fragments.iter().zip(decisions) {
        let reads = fragment.sequences.len() as u64;
        let bases = fragment.sequences.iter().map(|s| s.len() as u64).sum::<u64>();
        stats.input_fragments += 1;
        stats.input_reads += reads;
        stats.input_bases += bases;
        if keep {
            stats.kept_fragments += 1;
            stats.kept_reads += reads;
            stats.kept_bases += bases;
            kept.extend_from_slice(&batch.bytes[fragment.record.clone()]);
        } else {
            stats.rejected_fragments += 1;
        }
    }
    if !kept.is_empty() {
        output.blocking_send(ParseOutput::Bytes(Bytes::from(kept)))
            .map_err(|_| anyhow!("sDUST: downstream receiver closed"))?;
    }
    Ok(())
}

fn run(
    mut input: mpsc::Receiver<ParseOutput>,
    output: mpsc::Sender<ParseOutput>,
    options: &SdustStreamOptions,
    workers: &[Worker],
) -> Result<SdustStreamStats> {
    let mut stats = SdustStreamStats::default();
    let mut batch = Batch { bytes: Vec::new(), fragments: Vec::new() };
    let mut line = 0usize;
    let mut line_start = 0usize;
    let mut record_start = 0usize;
    let mut fragment_start = 0usize;
    let mut sequences = Vec::with_capacity(if options.paired { 2 } else { 1 });
    let mut sequence = 0..0;
    let mut record_number = 0u64;

    while let Some(item) = input.blocking_recv() {
        if output.is_closed() { return Err(anyhow!("sDUST: downstream receiver closed")); }
        let chunk = match item {
            ParseOutput::Bytes(bytes) => bytes,
            _ => return Err(anyhow!("sDUST: expected FASTQ Bytes input")),
        };
        let mut offset = 0;
        while offset < chunk.len() {
            // Scan each incoming byte once; never rescan an unfinished line.
            let newline = memchr::memchr(b'\n', &chunk[offset..]);
            let end = newline.map_or(chunk.len(), |n| offset + n + 1);
            if batch.bytes.len() - record_start + end - offset > options.max_record_bytes {
                return Err(anyhow!("sDUST: FASTQ record {} exceeds max_record_bytes", record_number + 1));
            }
            batch.bytes.extend_from_slice(&chunk[offset..end]);
            offset = end;
            if newline.is_none() { continue; }
            let raw_end = batch.bytes.len();
            let mut content_end = raw_end - 1;
            if content_end > line_start && batch.bytes[content_end - 1] == b'\r' {
                content_end -= 1;
            }
            match line {
                0 => {
                    if batch.bytes.get(line_start) != Some(&b'@') || content_end <= line_start + 1 {
                        return Err(anyhow!("sDUST: invalid header at record {}", record_number + 1));
                    }
                }
                1 => {
                    if content_end == line_start {
                        return Err(anyhow!("sDUST: empty sequence at record {}", record_number + 1));
                    }
                    sequence = line_start..content_end;
                }
                2 => {
                    if content_end == line_start || batch.bytes[line_start] != b'+' {
                        return Err(anyhow!("sDUST: invalid plus line at record {}", record_number + 1));
                    }
                }
                3 => {
                    if content_end - line_start != sequence.len() {
                        return Err(anyhow!("sDUST: sequence/quality length mismatch at record {}", record_number + 1));
                    }
                    sequences.push(sequence.clone());
                    record_number += 1;
                    record_start = raw_end;
                    if !options.paired || sequences.len() == 2 {
                        batch.fragments.push(Fragment {
                            record: fragment_start..raw_end,
                            sequences: std::mem::take(&mut sequences),
                        });
                        fragment_start = raw_end;
                        if batch.bytes.len() >= options.batch_bytes {
                            let completed = std::mem::replace(&mut batch,
                                                              Batch { bytes: Vec::new(), fragments: Vec::new() });
                            flush(completed, workers, &output, &mut stats)?;
                            record_start = 0;
                            fragment_start = 0;
                        }
                    }
                }
                _ => unreachable!(),
            }
            line = (line + 1) % 4;
            line_start = batch.bytes.len();
        }
    }
    // fastp emits newline-terminated four-line FASTQ. Reject truncated output
    // rather than normalizing or silently accepting an unfinished record.
    if line != 0 || line_start != batch.bytes.len() {
        return Err(anyhow!("sDUST: incomplete or unterminated FASTQ record {} at EOF", record_number + 1));
    }
    if !sequences.is_empty() {
        return Err(anyhow!("sDUST: orphan R1 at EOF after {} records", record_number));
    }
    flush(batch, workers, &output, &mut stats)?;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use tokio_stream::StreamExt;

    fn record(id: &str, seq: &[u8]) -> Vec<u8> {
        let mut bytes = format!("@{id}\n").into_bytes();
        bytes.extend_from_slice(seq);
        bytes.extend_from_slice(b"\n+\n");
        bytes.extend(std::iter::repeat(b'I').take(seq.len()));
        bytes.push(b'\n');
        bytes
    }
    fn options(paired: bool, workers: usize) -> SdustStreamOptions {
        SdustStreamOptions {
            paired, workers, batch_bytes: 1000,
            max_record_bytes: 1024 * 1024, output_capacity: 2,
        }
    }
    async fn execute(
        bytes: Vec<u8>, chunk: usize, options: SdustStreamOptions,
    ) -> Result<(Vec<u8>, SdustStreamStats)> {
        let (tx, rx) = mpsc::channel(2);
        let producer = tokio::spawn(async move {
            for piece in bytes.chunks(chunk) {
                if tx.send(ParseOutput::Bytes(Bytes::copy_from_slice(piece))).await.is_err() {
                    break;
                }
            }
        });
        let (mut stream, task) = sdust_filter_bytes(rx, options)?;
        let mut output = Vec::new();
        while let Some(item) = stream.next().await {
            match item {
                ParseOutput::Bytes(b) => output.extend_from_slice(&b),
                _ => panic!("non-byte output"),
            }
        }
        producer.await?;
        Ok((output, task.await??))
    }

    #[tokio::test]
    async fn single_end_chunk_and_worker_invariance() -> Result<()> {
        // Two-base reads cannot contain a triplet; use them as known survivors.
        let mut input = Vec::new();
        let mut expected = Vec::new();
        for i in 0..100 {
            let good = record(&format!("good{i}"), b"AC");
            input.extend_from_slice(&good);
            expected.extend_from_slice(&good);
            input.extend_from_slice(&record(&format!("bad{i}"), &vec![b'A'; 150]));
        }
        for workers in [1, 4] {
            for chunk in [1, 7, 8192] {
                let (actual, stats) = execute(input.clone(), chunk, options(false, workers)).await?;
                assert_eq!(actual, expected);
                assert_eq!(stats.input_reads, 200);
                assert_eq!(stats.kept_reads, 100);
                assert_eq!(stats.rejected_fragments, 100);
            }
        }
        Ok(())
    }

    #[tokio::test]
    async fn pairs_are_atomic_and_ordered() -> Result<()> {
        let mut input = Vec::new();
        let mut expected = Vec::new();
        for i in 0..30 {
            let r1 = record(&format!("p{i}/1"), b"AC");
            let r2 = record(&format!("p{i}/2"), b"GT");
            input.extend_from_slice(&r1);
            input.extend_from_slice(&r2);
            expected.extend_from_slice(&r1);
            expected.extend_from_slice(&r2);
            input.extend_from_slice(&record("reject/1", b"AC"));
            input.extend_from_slice(&record("reject/2", &vec![b'A'; 150]));
        }
        let (actual, stats) = execute(input, 3, options(true, 4)).await?;
        assert_eq!(actual, expected);
        assert_eq!(stats.input_fragments, 60);
        assert_eq!(stats.kept_fragments, 30);
        assert_eq!(stats.kept_reads, 60);
        Ok(())
    }

    #[tokio::test]
    async fn malformed_and_orphan_inputs_fail() {
        for bytes in [
            b"@x\nAC\n+\nI\n".to_vec(),
            b"@x\nAC\n-\nII\n".to_vec(),
            b"@x\nAC\n+\nII".to_vec(),
            b"@x\nAC\n+\n".to_vec(),
        ] {
            assert!(execute(bytes, 1, options(false, 2)).await.is_err());
        }
        assert!(execute(record("orphan/1", b"AC"), 1, options(true, 2)).await.is_err());
    }

    #[tokio::test]
    async fn empty_input_and_record_limit() -> Result<()> {
        let (bytes, stats) = execute(Vec::new(), 1, options(false, 2)).await?;
        assert!(bytes.is_empty());
        assert_eq!(stats, SdustStreamStats::default());
        let mut small = options(false, 2);
        small.max_record_bytes = 5;
        assert!(execute(record("x", b"AC"), 1, small).await.is_err());
        Ok(())
    }

    #[tokio::test]
    async fn crlf_bytes_are_preserved() -> Result<()> {
        let input = b"@x description\r\nAC\r\n+x\r\nII\r\n".to_vec();
        let (actual, _) = execute(input.clone(), 1, options(false, 2)).await?;
        assert_eq!(actual, input);
        Ok(())
    }
}
