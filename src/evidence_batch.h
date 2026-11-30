#ifndef SURVEYOR_EVIDENCE_BATCH_H
#define SURVEYOR_EVIDENCE_BATCH_H

#include <algorithm>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>
#include "quality_read_scoring.h"
#if (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__))
#define SURVEYOR_BATCH_X86
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include "../libs/sse2neon.h"
#endif

namespace evidence_batch {

// Bound retained BAM records while collecting enough imperfect reads to fill a vector.
constexpr size_t read_batch_size = 64;
struct read_t {
    std::shared_ptr<bam1_t> read;
    std::string sequence;
    quality_read_encoding_t encoded;
    bool perfect, only_allow_alt;
    StripedSmithWaterman::Alignment result[4]{};

    read_t(bam1_t* source, std::string&& seq, quality_read_encoding_t&& encoding, bool is_perfect, bool only_allow_alt = false)
        : read(bam_dup1(source), bam_destroy1), sequence(std::move(seq)), encoded(std::move(encoding)), perfect(is_perfect),
          only_allow_alt(only_allow_alt) {
        if (!read) throw std::bad_alloc();
    }
};

using alignment = StripedSmithWaterman::Alignment;
struct request_t {
    const quality_read_encoding_t* encoded;
    alignment* out;
};

// Scores are bounded by 10 per query base. Longer reads use the original aligner.
constexpr int max_length = 512;
struct endpoints_t {
    // Room for the widest kernel. Each kernel loads/stores only its own lanes.
    int16_t score[16], ref[16], query[16];
};
using scan_group_t = void (*)(const std::vector<uint8_t>&, const request_t*, int, endpoints_t&, endpoints_t&);
struct kernel_t {
    int lanes;
    scan_group_t scan_group;
};

#if defined(SURVEYOR_BATCH_X86)
namespace avx2 {
#define SURVEYOR_BATCH_TARGET __attribute__((target("avx2")))
using vec = __m256i;
constexpr int lanes = sizeof(vec) / sizeof(int16_t);

SURVEYOR_BATCH_TARGET inline vec load(const int16_t* p) { return _mm256_loadu_si256(reinterpret_cast<const vec*>(p)); }
SURVEYOR_BATCH_TARGET inline void store(int16_t* p, vec v) { _mm256_storeu_si256(reinterpret_cast<vec*>(p), v); }
SURVEYOR_BATCH_TARGET inline vec splat(int16_t x) { return _mm256_set1_epi16(x); }
SURVEYOR_BATCH_TARGET inline vec add(vec a, vec b) { return _mm256_add_epi16(a, b); }
SURVEYOR_BATCH_TARGET inline vec subtract_gap(vec a, vec b) { return _mm256_subs_epu16(a, b); }
SURVEYOR_BATCH_TARGET inline vec maximum(vec a, vec b) { return _mm256_max_epi16(a, b); }
SURVEYOR_BATCH_TARGET inline vec greater(vec a, vec b) { return _mm256_cmpgt_epi16(a, b); }
SURVEYOR_BATCH_TARGET inline vec bit_and(vec a, vec b) { return _mm256_and_si256(a, b); }
SURVEYOR_BATCH_TARGET inline vec select(vec a, vec b, vec mask) { return _mm256_blendv_epi8(a, b, mask); }
SURVEYOR_BATCH_TARGET inline bool all_equal(vec a, vec b) {
    return _mm256_movemask_epi8(_mm256_cmpeq_epi16(a, b)) == -1;
}
#include "evidence_batch_kernel.inc"
#undef SURVEYOR_BATCH_TARGET
} // namespace avx2
#endif

#if defined(SURVEYOR_BATCH_X86) || defined(__ARM_NEON)
namespace simd128 {
#ifdef SURVEYOR_BATCH_X86
#define SURVEYOR_BATCH_TARGET __attribute__((target("sse4.1")))
#else
#define SURVEYOR_BATCH_TARGET
#endif
using vec = __m128i;
constexpr int lanes = sizeof(vec) / sizeof(int16_t);

SURVEYOR_BATCH_TARGET inline vec load(const int16_t* p) { return _mm_loadu_si128(reinterpret_cast<const vec*>(p)); }
SURVEYOR_BATCH_TARGET inline void store(int16_t* p, vec v) { _mm_storeu_si128(reinterpret_cast<vec*>(p), v); }
SURVEYOR_BATCH_TARGET inline vec splat(int16_t x) { return _mm_set1_epi16(x); }
SURVEYOR_BATCH_TARGET inline vec add(vec a, vec b) { return _mm_add_epi16(a, b); }
SURVEYOR_BATCH_TARGET inline vec subtract_gap(vec a, vec b) { return _mm_subs_epu16(a, b); }
SURVEYOR_BATCH_TARGET inline vec maximum(vec a, vec b) { return _mm_max_epi16(a, b); }
SURVEYOR_BATCH_TARGET inline vec greater(vec a, vec b) { return _mm_cmpgt_epi16(a, b); }
SURVEYOR_BATCH_TARGET inline vec bit_and(vec a, vec b) { return _mm_and_si128(a, b); }
SURVEYOR_BATCH_TARGET inline vec select(vec a, vec b, vec mask) { return _mm_blendv_epi8(a, b, mask); }
SURVEYOR_BATCH_TARGET inline bool all_equal(vec a, vec b) {
    return _mm_test_all_ones(_mm_cmpeq_epi16(a, b));
}
#include "evidence_batch_kernel.inc"
#undef SURVEYOR_BATCH_TARGET
} // namespace simd128
#endif

inline kernel_t select_kernel() {
#ifdef SURVEYOR_BATCH_X86
    if (__builtin_cpu_supports("avx2")) return {avx2::lanes, avx2::scan_group};
    if (__builtin_cpu_supports("sse4.1")) return {simd128::lanes, simd128::scan_group};
#elif defined(__ARM_NEON)
    return {simd128::lanes, simd128::scan_group};
#endif
    return {0, nullptr};
}

// Position-only evidence callers use the winning score, both endpoints and terminal soft clips.
inline void score(const char* target, int target_length, const std::vector<request_t>& requests) {
    const StripedSmithWaterman::Filter positions(true, false, 0, 32767);
    auto single = [&](const request_t& r) { quality_align(*r.encoded, target, target_length, positions, r.out); };
    if (requests.empty()) return;
    const auto kernel = select_kernel();
    if (!kernel.scan_group) {
        for (const auto& r : requests) single(r);
        return;
    }
    std::vector<request_t> full;
    for (auto& r : requests) {
        const auto n = r.encoded->query.size();
        if (n && n <= max_length && target_length > 0 && target_length < 32767)
            full.push_back(r);
        else
            single(r);
    }
    if (full.empty()) return;
    std::vector<uint8_t> ref(target_length);
    for (int i = 0; i < target_length; ++i)
        ref[i] = quality_read_base_code(target[i]);
    for (size_t start = 0; start < full.size(); start += kernel.lanes) {
        int count = std::min<size_t>(kernel.lanes, full.size() - start);
        if (count < 4) {
            for (int i = 0; i < count; ++i)
                single(full[start + i]);
            continue;
        }
        request_t* group = &full[start];
        endpoints_t end{}, begin{};
        kernel.scan_group(ref, group, count, end, begin);
        for (int i = 0; i < count; ++i) {
            if (!end.score[i] || begin.score[i] != end.score[i]) {
                single(group[i]);
                continue;
            }
            auto& out = *group[i].out;
            out.Clear();
            out.sw_score = end.score[i];
            out.query_end = end.query[i];
            out.ref_end = end.ref[i];
            out.query_begin = begin.query[i];
            out.ref_begin = begin.ref[i];
            out.ref_end_next_best = -1;
            if (out.query_begin > 0) out.cigar.push_back(bam_cigar_gen(out.query_begin, BAM_CSOFT_CLIP));
            int tail = int(group[i].encoded->query.size()) - 1 - out.query_end;
            if (tail > 0) out.cigar.push_back(bam_cigar_gen(tail, BAM_CSOFT_CLIP));
        }
    }
}

// Perfect REF evidence asks only about literal ALT matches. Imperfect reads
// use the caller's existing literal ALT shortcut before the general search.
inline void score_window(std::vector<read_t>& reads, const char* target, int length, size_t slot, bool alternate) {
    const StripedSmithWaterman::Filter positions(true, false, 0, 32767);
    std::vector<request_t> requests;
    requests.reserve(reads.size());
    for (auto& row : reads) {
        auto& out = row.result[slot];
        if (alternate) {
            if (resolve_quality_alignment(row.sequence.c_str(), row.encoded, target, length, positions, row.perfect, out)) continue;
        } else if (row.perfect) {
            continue;
        }
        requests.push_back({&row.encoded, &out});
    }
    score(target, length, requests);
}
} // namespace evidence_batch
#undef SURVEYOR_BATCH_X86
#endif
