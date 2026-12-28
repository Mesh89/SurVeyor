#ifndef CLIP_MATE_PAIRS_H_
#define CLIP_MATE_PAIRS_H_

#include <map>
#include <unordered_map>

#include "parallel_vcf.h"
#include "sam_utils.h"
#include "vcf_utils.h"

struct split_read_junction_t {
    std::shared_ptr<std::string> haplotype;
    hts_pos_t offset;
};

using split_read_junctions_t = std::multimap<hts_pos_t, split_read_junction_t>;

// The junctions of the precise split-read calls of a contig, by the position of their right-clipped and left-clipped breakpoints.
struct contig_split_read_junctions_t {
    split_read_junctions_t right, left;
};

std::unordered_map<std::string, contig_split_read_junctions_t> load_split_read_junctions(const std::string& fname, chr_seqs_map_t& contigs, int read_len, int n_threads) {
    struct junction_t {
        std::string contig_name;
        hts_pos_t right_bp, left_bp;
        split_read_junction_t right, left;
    };
    typedef std::vector<junction_t> junctions_t;
    std::unordered_map<std::string, contig_split_read_junctions_t> junctions_by_contig;
    vcf_workers_t workers(n_threads);
    vcf_reader_t reader(fname, workers);
    reader.read<junctions_t>(
        [&contigs, read_len](bcf_hdr_t* hdr, bcf1_t* record, junctions_t& junctions) {
            bcf_unpack(record, BCF_UN_STR);
            // Only precise split-read calls explain clipped sequence across a junction.
            if (!strstr(record->d.id, "_SR_") || bcf_get_info(hdr, record, "IMPRECISE") || get_sv_info_str(hdr, record, "SOURCE") == "DP-DP") return;
            std::string type = get_sv_info_str(hdr, record, "SVTYPE");
            if (type != "INS" && type != "DEL" && type != "RPL" && type != "DUP") return;

            std::string contig_name = bcf_seqname_safe(hdr, record);
            const char* reference = contigs.get_seq(contig_name);
            hts_pos_t ref_len = contigs.get_len(contig_name);
            hts_pos_t pos = record->pos, end = get_sv_end(hdr, record);
            // In a tandem duplication the reference leaves at END and resumes just after POS.
            hts_pos_t right_bp = (type == "DUP" ? end : pos)+1;
            hts_pos_t left_bp = (type == "DUP" ? pos : end)+1;
            hts_pos_t flank = read_len+6;
            hts_pos_t left_len = std::min(flank, right_bp), right_len = std::min(flank, ref_len-left_bp);
            auto haplotype = std::make_shared<std::string>(reference+right_bp-left_len, left_len);
            std::string inserted = get_ins_seq(hdr, record);
            for (char& base : inserted) base = std::toupper(static_cast<unsigned char>(base));
            haplotype->append(inserted);
            hts_pos_t left_offset = haplotype->size();
            haplotype->append(reference+left_bp, right_len);
            // BAM breakpoints and offsets both mark the boundary between two bases.
            junctions.push_back({contig_name, right_bp, left_bp, {haplotype, left_len}, {haplotype, left_offset}});
        },
        [&junctions_by_contig](junctions_t& junctions) {
            for (const junction_t& junction : junctions) {
                contig_split_read_junctions_t& contig_junctions = junctions_by_contig[junction.contig_name];
                contig_junctions.right.emplace(junction.right_bp, junction.right);
                contig_junctions.left.emplace(junction.left_bp, junction.left);
            }
        });
    return junctions_by_contig;
}

bool split_read_explains_clip(bam1_t* read, bool left, int clip_len, int aligned_len, const split_read_junctions_t& junctions) {
    const int ANCHOR_LEN = 12, MAX_SHIFT = 5;
    if (aligned_len < ANCHOR_LEN) return false;
    hts_pos_t bp = left ? read->core.pos : bam_endpos(read);
    auto begin = junctions.lower_bound(bp-MAX_SHIFT), end = junctions.upper_bound(bp+MAX_SHIFT);
    if (begin == end) return false;

    // Compare the whole clip and its adjacent aligned bases in BAM orientation.
    int read_start = left ? 0 : read->core.l_qseq-clip_len-ANCHOR_LEN;
    int len = clip_len+ANCHOR_LEN;
    std::string seq;
    const uint8_t* bases = bam_get_seq(read);
    for (int i = read_start; i < read_start+len; i++) {
        char base = get_base(bases, i);
        if (base == 'N') return false;
        seq += base;
    }
    for (auto it = begin; it != end; ++it) {
        hts_pos_t offset = it->second.offset + (bp-it->first) - (left ? clip_len : ANCHOR_LEN);
        const std::string& haplotype = *it->second.haplotype;
        if (offset >= 0 && offset+len <= hts_pos_t(haplotype.size()) && haplotype.compare(offset, len, seq) == 0) return true;
    }
    return false;
}

bool is_clip_mate_seed(bam1_t* read, bool left, int clip_len, int aligned_len, int min_clip_len, const split_read_junctions_t& junctions) {
    int read_len = read->core.l_qseq;
    if (clip_len < min_clip_len || read_len-clip_len < 25) return false;

    // Test the 16 clipped bases abutting the breakpoint, or the end window for a shorter clip.
    const int WINDOW = 16;
    int start = left ? std::max(0, clip_len-WINDOW) : read_len-std::max(WINDOW, clip_len);
    const uint8_t* bases = bam_get_seq(read), *quals = bam_get_qual(read);
    int good = 0;
    for (int i = start; i < start+WINDOW; i++) {
        if (get_base(bases, i) == 'N') return false;
        good += quals[i] >= 20 && quals[i] != 255;
    }
    return good >= 14 && !split_read_explains_clip(read, left, clip_len, aligned_len, junctions);
}

struct clip_mate_seed_t {
    std::shared_ptr<bam1_t> read, mate;
    bool right, left;
};

struct clip_mate_pairs_t {
    std::vector<std::shared_ptr<bam1_t>> right, left;
    std::unordered_map<std::string, std::string> seqs, quals;
};

void reserve_clip_mate_templates(open_samFile_t* reader, const std::string& contig_name,
        std::unordered_map<std::string, std::vector<size_t>>& seeds_by_name) {
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_querys(reader->idx, reader->header, contig_name.c_str()), &hts_itr_destroy);
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
    while (sam_itr_next(reader->file, iter.get(), read.get()) >= 0) seeds_by_name.erase(bam_get_qname(read.get()));
}

bool clip_mate_matches_seed(bam1_t* mate, bam1_t* seed, const config_t& config) {
    int other_end = is_first_read(seed) ? BAM_FREAD2 : BAM_FREAD1;
    // Use reciprocal positions and strands to identify the primary mate of this read end.
    return (mate->core.flag & (BAM_FREAD1 | BAM_FREAD2)) == other_end && mate->core.tid == seed->core.tid &&
        mate->core.pos == seed->core.mpos && mate->core.mpos == seed->core.pos &&
        bam_is_rev(mate) == bam_is_mrev(seed) && bam_is_mrev(mate) == bam_is_rev(seed) && is_stable_end(mate, config);
}

bool clip_mate_points_to(bam1_t* mate, hts_pos_t bp, int max_is) {
    // The breakpoint must be ahead of the mate and close enough to its aligned end.
    hts_pos_t distance = bam_is_rev(mate) ? mate->core.pos-bp : bp-bam_endpos(mate);
    return distance >= 0 && distance <= max_is;
}

clip_mate_pairs_t collect_clip_mate_pairs(std::string clipped_fname, const std::string& contig_name,
        const split_read_junctions_t& right_junctions, const split_read_junctions_t& left_junctions,
        open_samFile_t* input, open_samFile_t* r_stable, open_samFile_t* l_stable, const std::vector<std::string>& pairs_fnames,
        const std::string& mateseqs_fname, const config_t& config, const stats_t& stats) {
    clip_mate_pairs_t pairs;
    if (!file_exists(clipped_fname)) return pairs;

    std::vector<clip_mate_seed_t> seeds;
    std::unordered_map<std::string, std::vector<size_t>> seeds_by_name;
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> record(bam_init1(), &bam_destroy1);
    bam1_t* read = record.get();
    {
        open_samFile_t clipped_file(clipped_fname);
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_querys(clipped_file.idx, clipped_file.header, contig_name.c_str()), &hts_itr_destroy);
        while (sam_itr_next(clipped_file.file, iter.get(), read) >= 0) {
            // A seed is a primary clipped read from a normally mapped template.
            if (read->core.flag & (BAM_FDUP | BAM_FQCFAIL) || !is_primary(read) || !(read->core.flag & BAM_FPAIRED) || is_dc_pair(read)) continue;
            int end = read->core.flag & (BAM_FREAD1 | BAM_FREAD2);
            if (end != BAM_FREAD1 && end != BAM_FREAD2) continue;
            int right_clip = get_right_clip_size(read), left_clip = get_left_clip_size(read);
            int aligned_len = read->core.l_qseq-right_clip-left_clip;
            bool right = is_clip_mate_seed(read, false, right_clip, aligned_len, config.min_clip_len, right_junctions);
            bool left = is_clip_mate_seed(read, true, left_clip, aligned_len, config.min_clip_len, left_junctions);
            if (!right && !left) continue;
            seeds_by_name[bam_get_qname(read)].push_back(seeds.size());
            seeds.push_back({std::shared_ptr<bam1_t>(bam_dup1(read), bam_destroy1), nullptr, right, left});
        }
    }
    if (seeds.empty()) return pairs;

    // Reserve every template already represented in the existing pair BAMs or mate cache.
    for (auto* stable : {r_stable, l_stable}) {
        if (stable) reserve_clip_mate_templates(stable, contig_name, seeds_by_name);
    }
    for (std::string fname : pairs_fnames) {
        if (!file_exists(fname)) continue;
        open_samFile_t pairs_file(fname);
        reserve_clip_mate_templates(&pairs_file, contig_name, seeds_by_name);
    }
    std::ifstream cache(mateseqs_fname);
    std::string key, seq, qual;
    int mapq;
    while (cache >> key >> seq >> qual >> mapq) {
        seeds_by_name.erase(key);
        size_t len = key.size();
        if (len >= 2 && key[len-2] == '_' && (key.back() == '1' || key.back() == '2')) seeds_by_name.erase(key.substr(0, len-2));
    }

    // Coalesce nearby mate positions so each stretch of the input BAM is queried once.
    std::vector<hts_pos_t> positions;
    for (const auto& entry : seeds_by_name) {
        for (size_t i : entry.second) positions.push_back(seeds[i].read->core.mpos);
    }
    std::sort(positions.begin(), positions.end());
    int tid = sam_hdr_name2tid(input->header, contig_name.c_str());
    for (size_t i = 0; i < positions.size();) {
        size_t j = i+1;
        while (j < positions.size() && positions[j]-positions[j-1] < 4000) j++;
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_queryi(input->idx, tid, positions[i], positions[j-1]+1), &hts_itr_destroy);
        int status;
        while ((status = sam_itr_next(input->file, iter.get(), read)) >= 0) {
            if (read->core.pos < positions[i] || !is_primary(read) || !(read->core.flag & BAM_FPAIRED) || !is_samechr(read)) continue;
            auto entry = seeds_by_name.find(bam_get_qname(read));
            if (entry == seeds_by_name.end()) continue;
            for (size_t index : entry->second) {
                auto& seed = seeds[index];
                if (seed.mate || !clip_mate_matches_seed(read, seed.read.get(), config)) continue;
                bool right = seed.right && clip_mate_points_to(read, bam_endpos(seed.read.get()), stats.max_is);
                bool left = seed.left && clip_mate_points_to(read, seed.read->core.pos, stats.max_is);
                if (!right && !left) continue;
                seed.right = right;
                seed.mate.reset(bam_dup1(read), bam_destroy1);
            }
        }
        if (status < -1) throw std::runtime_error("Failed to read clip mates for contig " + contig_name);
        i = j;
    }

    // Prefer the right clip over the left, even when both reads of a template are seeds.
    for (bool right : {true, false}) {
        for (const auto& seed : seeds) {
            if (!seed.mate || seed.right != right || !seeds_by_name.erase(bam_get_qname(seed.read.get()))) continue;
            auto& side = bam_is_rev(seed.mate.get()) ? pairs.left : pairs.right;
            side.push_back(seed.mate);
            std::string key = get_mate_lookup_qname(seed.mate.get());
            pairs.seqs.emplace(key, get_sequence(seed.read.get(), true));
            pairs.quals.emplace(key, get_qual_ascii(seed.read.get(), true));
        }
    }
    return pairs;
}

#endif /* CLIP_MATE_PAIRS_H_ */
