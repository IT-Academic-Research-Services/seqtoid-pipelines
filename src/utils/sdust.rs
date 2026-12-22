//! Safe Rust interface to the vendored sDUST detector.
//!
//! The vendored C++ source remains unchanged. Native calls go through
//! src/native/sdust_bridge.cpp.
//!
//! This module currently provides the detector interface only.
//! FASTQ byte-stream framing and parallel filtering are added separately.


mod stream;

pub use stream::{
    sdust_filter_bytes,
    sdust_framing_baseline_bytes,
    SdustStreamOptions,
    SdustStreamStats,
};

use std::ffi::c_void;
use std::marker::PhantomData;
use std::ptr::NonNull;
use std::rc::Rc;

use anyhow::{anyhow, Result};

#[link(name = "seqtoid_sdust", kind = "static")]
#[cfg_attr(target_os = "macos", link(name = "c++", kind = "dylib"))]
#[cfg_attr(target_os = "linux", link(name = "stdc++", kind = "dylib"))]
unsafe extern "C" {
    fn seqtoid_sdust_create() -> *mut c_void;

    fn seqtoid_sdust_destroy(context: *mut c_void);

    fn seqtoid_sdust_masked_bases(
        context: *mut c_void,
        sequence: *const u8,
        length: std::ffi::c_int,
        masked_bases: *mut u64,
    ) -> std::ffi::c_int;
}

/// Result of evaluating one nonempty sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SdustResult {
    pub sequence_length: usize,
    pub masked_bases: u64,
}

impl SdustResult {
    /// Fraction of the sequence covered by clipped sDUST intervals.
    pub fn masked_fraction(&self) -> f64 {
        self.masked_bases as f64 / self.sequence_length as f64
    }

    /// Apply the legacy fastp fork's complexity_threshold=60 rule.
    ///
    /// Preserve the original floating-point expression rather than
    /// substituting a rounded integer cutoff.
    pub fn passes_legacy_filter(&self) -> bool {
        self.masked_fraction() <= 1.0 - 0.60
    }
}

/// Owns reusable native sDUST working storage.
///
/// Construct one detector inside each processing worker and reuse it
/// across that worker's sequences.
///
/// Deliberately neither Send nor Sync: native context ownership remains
/// local to the worker that creates it.
pub struct SdustDetector {
    context: NonNull<c_void>,
    _worker_local: PhantomData<Rc<()>>,
}

impl SdustDetector {
    /// Allocate reusable native working storage.
    pub fn new() -> Result<Self> {
        // SAFETY: the bridge takes no arguments and returns an owned context.
        let context = NonNull::new(unsafe { seqtoid_sdust_create() })
            .ok_or_else(|| anyhow!("sDUST: failed to create native context"))?;

        Ok(Self {
            context,
            _worker_local: PhantomData,
        })
    }

    /// Evaluate a sequence using the legacy detector settings T=20, W=64.
    ///
    /// The sequence is borrowed, not copied, and need not be NUL-terminated.
    /// Neither the sequence nor its containing FASTQ record is modified.
    ///
    /// Empty sequences are rejected as invalid input, not silently filtered.
    pub fn evaluate(&mut self, sequence: &[u8]) -> Result<SdustResult> {
        if sequence.is_empty() {
            return Err(anyhow!("sDUST: cannot evaluate an empty sequence"));
        }

        // sdust_core uses an inclusive int loop through length, so reserve
        // the maximum int value to avoid overflowing its loop counter.
        if sequence.len() >= std::ffi::c_int::MAX as usize {
            return Err(anyhow!(
                "sDUST: sequence length {} exceeds the supported limit",
                sequence.len()
            ));
        }

        let length = sequence.len() as std::ffi::c_int;
        let mut masked_bases = 0_u64;

        // SAFETY:
        // - context is live and exclusively borrowed through &mut self;
        // - sequence points to length readable bytes for the whole call;
        // - masked_bases points to writable u64 storage;
        // - the bridge retains no pointer to the sequence.
        let status = unsafe {
            seqtoid_sdust_masked_bases(
                self.context.as_ptr(),
                sequence.as_ptr(),
                length,
                &mut masked_bases,
            )
        };

        match status {
            0 => {}
            1 => {
                return Err(anyhow!(
                    "sDUST: native bridge rejected an argument"
                ));
            }
            2 => {
                return Err(anyhow!(
                    "sDUST: native detector returned invalid intervals"
                ));
            }
            other => {
                return Err(anyhow!(
                    "sDUST: unexpected native bridge status {}",
                    other
                ));
            }
        }

        if masked_bases > sequence.len() as u64 {
            return Err(anyhow!(
                "sDUST: masked-base count {} exceeds sequence length {}",
                masked_bases,
                sequence.len()
            ));
        }

        Ok(SdustResult {
            sequence_length: sequence.len(),
            masked_bases,
        })
    }
}

impl Drop for SdustDetector {
    fn drop(&mut self) {
        // SAFETY: this context is owned by this instance and destroyed once.
        unsafe {
            seqtoid_sdust_destroy(self.context.as_ptr());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_sequence_is_an_error() -> Result<()> {
        let mut detector = SdustDetector::new()?;
        assert!(detector.evaluate(b"").is_err());
        Ok(())
    }

    #[test]
    fn sequence_shorter_than_a_triplet_is_unmasked() -> Result<()> {
        let mut detector = SdustDetector::new()?;

        for sequence in [b"A".as_slice(), b"AC".as_slice()] {
            let result = detector.evaluate(sequence)?;
            assert_eq!(result.masked_bases, 0);
            assert!(result.passes_legacy_filter());
        }

        Ok(())
    }

    #[test]
    fn homopolymer_is_rejected() -> Result<()> {
        let mut detector = SdustDetector::new()?;
        let sequence = vec![b'A'; 150];

        let result = detector.evaluate(&sequence)?;

        assert!(result.masked_bases > 0);
        assert!(!result.passes_legacy_filter());
        Ok(())
    }

    #[test]
    fn dinucleotide_repeat_is_rejected() -> Result<()> {
        let mut detector = SdustDetector::new()?;
        let sequence = b"AC".repeat(75);

        let result = detector.evaluate(&sequence)?;

        assert!(!result.passes_legacy_filter());
        Ok(())
    }

    #[test]
    fn uppercase_and_lowercase_agree() -> Result<()> {
        let mut detector = SdustDetector::new()?;
        let uppercase = b"ACG".repeat(50);
        let lowercase = uppercase.to_ascii_lowercase();

        assert_eq!(
            detector.evaluate(&uppercase)?,
            detector.evaluate(&lowercase)?
        );

        Ok(())
    }

    #[test]
    fn reusable_context_matches_fresh_contexts() -> Result<()> {
        let sequences = vec![
            vec![b'A'; 150],
            b"AC".repeat(75),
            b"ACGTNacgtN".repeat(20),
            b"AC".to_vec(),
            b"ACG".repeat(50),
        ];

        let mut reused = SdustDetector::new()?;

        // Repeated passes also exercise transitions from long/repetitive
        // sequences to short sequences using the same native storage.
        for _ in 0..3 {
            for sequence in &sequences {
                let reused_result = reused.evaluate(sequence)?;
                let mut fresh = SdustDetector::new()?;

                assert_eq!(
                    reused_result,
                    fresh.evaluate(sequence)?
                );
            }
        }

        Ok(())
    }

    #[test]
    fn legacy_fraction_boundary() {
        let at_boundary = SdustResult {
            sequence_length: 150,
            masked_bases: 60,
        };
        let above_boundary = SdustResult {
            sequence_length: 150,
            masked_bases: 61,
        };

        assert!(at_boundary.passes_legacy_filter());
        assert!(!above_boundary.passes_legacy_filter());
    }

    #[test]
    fn independent_contexts_work_on_multiple_threads() {
        let handles: Vec<_> = (0..4)
            .map(|_| {
                std::thread::spawn(|| -> Result<()> {
                    // Create the context inside the worker.
                    let mut detector = SdustDetector::new()?;
                    let sequence = b"AC".repeat(75);

                    for _ in 0..100 {
                        assert!(
                            !detector
                                .evaluate(&sequence)?
                                .passes_legacy_filter()
                        );
                    }

                    Ok(())
                })
            })
            .collect();

        for handle in handles {
            handle
                .join()
                .expect("sDUST test worker panicked")
                .expect("sDUST test worker failed");
        }
    }
}
