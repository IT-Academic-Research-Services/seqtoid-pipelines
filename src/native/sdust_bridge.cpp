#include "sdust.h"
#include <cstdint>

// Existing functions in the unmodified sdust.cpp.
// These declarations deliberately retain their original C++ linkage.
sdust_buf_t* sdust_buf_init(void* km);
void sdust_buf_destroy(sdust_buf_t* buf);
const uint64_t* sdust_core(
    const uint8_t* seq,
    int length,
    int T,
    int W,
    int* n,
    sdust_buf_t* buf
);

// Only our bridge functions have C linkage for Rust FFI.
extern "C" {

void* seqtoid_sdust_create() noexcept {
    return sdust_buf_init(nullptr);
}

void seqtoid_sdust_destroy(void* context) noexcept {
    sdust_buf_destroy(static_cast<sdust_buf_t*>(context));
}

// Count masked bases using the fork's interval-clipping behavior.
//
// Returns:
//   0: success
//   1: invalid argument
//   2: invalid detector result
//
// Requirements:
//   - context is a live context returned by seqtoid_sdust_create().
//   - seq points to at least length readable bytes.
//   - masked_bases points to writable uint64_t storage.
//   - a context must never be used concurrently by multiple callers.
//
// The sequence need not be NUL-terminated.
// Neither sequence bytes nor FASTQ records are modified.
int seqtoid_sdust_masked_bases(
    void* context,
    const uint8_t* seq,
    int length,
    uint64_t* masked_bases
) noexcept {
    if (!context || !seq || length <= 0 || !masked_bases) {
        return 1;
    }

    *masked_bases = 0;

    // Legacy fastp fork defaults.
    constexpr int T = 20;
    constexpr int W = 64;

    int n = 0;
    const uint64_t* masks = sdust_core(
        seq,
        length,
        T,
        W,
        &n,
        static_cast<sdust_buf_t*>(context)
    );

    if (n < 0 || (n > 0 && !masks)) {
        return 2;
    }

    uint64_t total = 0;
    uint64_t previous_end = 0;
    const uint64_t read_length = static_cast<uint64_t>(length);

    for (int i = 0; i < n; ++i) {
        const uint64_t begin = masks[i] >> 32;
        uint64_t end = masks[i] & UINT64_C(0xffffffff);

        if (begin < previous_end) {
            return 2;
        }

        // Match the fork's boundary fix:
        // ignore intervals beginning outside the read and clip ends.
        if (begin < read_length) {
            if (begin > end) {
                return 2;
            }

            if (end > read_length) {
                end = read_length;
            }

            total += end - begin;
        }

        previous_end = end;
    }

    if (total > read_length) {
        return 2;
    }

    *masked_bases = total;
    return 0;
}

} // extern "C"
