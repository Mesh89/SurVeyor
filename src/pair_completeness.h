#ifndef PAIR_COMPLETENESS_H_
#define PAIR_COMPLETENESS_H_

#include <atomic>
#include <cstdint>
#include <stdexcept>
#include <string>
#include "htslib/sam.h"

inline uint64_t qname_hash(const char* qname) {
    uint64_t h = 1469598103934665603ULL;
    for (const unsigned char* p = (const unsigned char*) qname; *p; p++) {
        h ^= *p;
        h *= 1099511628211ULL;
    }
    h += 0x9e3779b97f4a7c15ULL;
    h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9ULL;
    h = (h ^ (h >> 27)) * 0x94d049bb133111ebULL;
    return h ^ (h >> 31);
}

inline void check_read_pair(const bam1_t* read, const sam_hdr_t* header, std::atomic<bool>& cancelled) {
    int flag = read->core.flag;
    int end = flag & (BAM_FREAD1 | BAM_FREAD2);
    const char* reason;
    if (!(flag & BAM_FPAIRED)) {
        reason = "is single-end.";
    } else if (end != BAM_FREAD1 && end != BAM_FREAD2) {
        reason = "must have exactly one of the first-in-pair (0x40) and second-in-pair (0x80) flags set.";
    } else if (read->core.mtid < 0 && !(flag & BAM_FMUNMAP)) {
        reason = "has no mate position but is not flagged mate-unmapped. This usually means its mate was removed from the BAM before samtools fixmate.";
    } else {
        return;
    }

    cancelled = true;
    std::string position = "unplaced";
    if (read->core.tid >= 0 && read->core.pos >= 0) position = std::string(sam_hdr_tid2name(header, read->core.tid)) + ":" + std::to_string(read->core.pos+1);
    throw std::runtime_error("Read " + std::string(bam_get_qname(read)) + " (" + position + ") " + reason + " SurVeyor requires paired-end reads with both mates of every pair in the BAM.");
}

struct pair_completeness_t {
    uint64_t n_read1 = 0, n_read2 = 0;
    uint64_t hash_read1 = 0, hash_read2 = 0;

    void add(const bam1_t* read) {
        uint64_t hash = qname_hash(bam_get_qname(read));
        if (read->core.flag & BAM_FREAD1) {
            n_read1++;
            hash_read1 += hash;
        } else {
            n_read2++;
            hash_read2 += hash;
        }
    }

    void merge(const pair_completeness_t& other) {
        n_read1 += other.n_read1;
        n_read2 += other.n_read2;
        hash_read1 += other.hash_read1;
        hash_read2 += other.hash_read2;
    }

    std::string error_message(const std::string& bam_fname) const {
        if (n_read1 == n_read2 && hash_read1 == hash_read2) return "";

        std::string message = "The BAM " + bam_fname + " has incomplete read pairs: " + std::to_string(n_read1)
            + " primary first-in-pair reads and " + std::to_string(n_read2) + " primary second-in-pair reads";
        if (n_read1 == n_read2) message += ", and the read names of first and second reads do not match";
        return message + ". SurVeyor requires both mates of every pair in the BAM. This usually means reads were removed after alignment"
            " (e.g. by MAPQ, region or contig filtering). Run SurVeyor on the BAM before filtering. To list primary reads whose mate is missing:\n"
            "  samtools collate -O -u " + bam_fname + " | samtools view -F 0x900 - | cut -f1 | uniq -c | awk '$1==1'";
    }
};

#endif
