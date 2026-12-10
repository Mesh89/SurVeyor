#ifndef AUX_CONTEXT_ASSIGNMENT_H
#define AUX_CONTEXT_ASSIGNMENT_H

#include <array>
#include <cctype>
#include <cmath>

#include "genotype_dels.h"

std::vector<std::vector<uint8_t>> get_genotyping_consensus_qualities(const std::string& allele_seq, const std::vector<std::shared_ptr<bam1_t>>& reads, const std::vector<bool>& revcomp_read, std::vector<std::string>& seqs, std::vector<hts_pos_t>& read_start_offsets, std::vector<std::vector<uint8_t>>* original_quals_storage);

struct aux_snp_profile_t {
    std::vector<sv_t*> records;
    std::map<hts_pos_t, char> snps;

    char base_at(hts_pos_t pos, const char* contig_seq) const {
        auto snp = snps.find(pos);
        return std::toupper(snp == snps.end() ? contig_seq[pos] : snp->second);
    }
};

struct aux_snp_deletion_context_t {
    struct read_t {
        std::vector<sv_t*> contexts;
        sv_t* best_context = nullptr;
    };
    std::vector<sv_t*> contexts;
    std::unordered_map<std::string, read_t> reads;
};

struct aux_snp_context_group_t {
    std::map<std::string, aux_snp_profile_t> profiles;
    std::map<std::string, aux_snp_deletion_context_t> deletions;
};

inline std::vector<aux_snp_context_group_t> group_aux_snp_contexts(const evidence_map_t& evidence, const std::vector<sv_t*>& svs) {
    std::map<std::vector<std::string>, std::vector<sv_t*>> candidates;
    for (sv_t* sv : svs) {
        std::vector<std::string> indels{sv->unique_key(false)};
        for (const auto& indel : sv->aux_indels) indels.push_back(indel->unique_key(false));
        std::sort(indels.begin(), indels.end());
        candidates[indels].push_back(sv);
    }

    std::vector<aux_snp_context_group_t> groups;
    for (const auto& entry : candidates) {
        if (entry.second.size() < 2) continue;
        aux_snp_context_group_t group;
        for (sv_t* sv : entry.second) {
            auto& profile = group.profiles[hpid_key(*sv)];
            if (profile.records.empty()) {
                for (const auto& snp : sv->aux_snps) profile.snps.emplace(snp.pos, snp.alt_base);
            }
            profile.records.push_back(sv);
        }
        if (group.profiles.size() > 1) groups.push_back(std::move(group));
    }

    std::unordered_map<sv_t*, aux_snp_deletion_context_t*> deletions_by_record;
    for (auto& group : groups) {
        for (const auto& entry : group.profiles) {
            for (sv_t* sv : entry.second.records) {
                if (sv->svtype() != "DEL") continue;
                auto& deletion = group.deletions[sv->unique_key(false)];
                deletion.contexts.push_back(sv);
                deletions_by_record.emplace(sv, &deletion);
            }
        }
    }
    if (deletions_by_record.empty()) return groups;

    // A read must support two records at the same focal deletion and reach its original global ALT maximum there.
    for (const auto& entry : evidence.read_alt_associations) {
        std::map<aux_snp_deletion_context_t*, std::map<sv_t*, int>> scores_by_deletion;
        for (const auto& association : entry.second.associations) {
            auto deletion = deletions_by_record.find(association.sv);
            if (deletion == deletions_by_record.end()) continue;
            auto& scores = scores_by_deletion[deletion->second];
            auto score = scores.emplace(association.sv, association.score);
            score.first->second = std::max(score.first->second, association.score);
        }
        for (const auto& deletion_scores : scores_by_deletion) {
            if (deletion_scores.second.size() < 2) continue;
            aux_snp_deletion_context_t::read_t read;
            int best_score = std::numeric_limits<int>::min();
            for (const auto& score : deletion_scores.second) {
                sv_t* sv = score.first;
                read.contexts.push_back(sv);
                // Keep the smallest candidate ID on a score tie.
                if (!read.best_context || score.second > best_score || (score.second == best_score && sv->id < read.best_context->id)) {
                    best_score = score.second;
                    read.best_context = sv;
                }
            }
            if (best_score == entry.second.max_score) deletion_scores.first->reads.emplace(entry.first, std::move(read));
        }
    }
    return groups;
}

struct aux_snp_observation_t {
    int base, query_index;
    uint8_t quality;
};

using aux_snp_site_observations_t = std::map<std::string, aux_snp_observation_t>;
using aux_snp_observations_t = std::map<hts_pos_t, aux_snp_site_observations_t>;

static const std::string aux_snp_bases = "ACGT";

inline double aux_snp_error(uint8_t quality) {
    return std::min(0.75, std::pow(10.0, -quality/10.0));
}

inline void add_aux_snp_observation(aux_snp_site_observations_t& site, const std::string& read_name, const aux_snp_observation_t& observation) {
    auto inserted = site.emplace(read_name, observation);
    if (inserted.second) return;
    auto& previous = inserted.first->second;
    if (previous.base != observation.base || previous.query_index != observation.query_index) previous.base = -1; // Keep a conflict for the rest of the pool.
    else previous.quality = std::min(previous.quality, observation.quality);
}

inline aux_snp_observations_t collect_aux_snp_observations(const aux_snp_context_group_t& group, const std::string& chr, char* contig_seq, hts_pos_t contig_len, stats_t& stats, config_t& config, const std::string& bam_fname, const std::string& reference_fname, StripedSmithWaterman::Aligner& aligner, std::unique_ptr<open_samFile_t>& bam_file) {
    aux_snp_observations_t observations;

    struct template_t {
        std::string sequence;
        std::vector<allele_base_mapping_t> alt_ref_map;
    };
    StripedSmithWaterman::Filter filter(true, true, 0, 32767);
    for (const auto& entry : group.deletions) {
        const auto& deletion = entry.second;
        if (deletion.reads.empty()) continue;
        std::unordered_map<sv_t*, template_t> templates;
        hts_pos_t alt_start, ref_bp1_end, ref_bp2_start, alt_end;
        for (sv_t* sv : deletion.contexts) {
            // Native construction sorts AUX vectors; keep the records untouched.
            deletion_t context(sv->chr, sv->start, sv->end, sv->ins_seq, nullptr, nullptr, nullptr, nullptr);
            context.id = sv->id;
            context.aux_indels = sv->aux_indels;
            context.aux_snps = sv->aux_snps;
            auto& target = templates[sv];
            auto sequences = build_del_read_alignment_sequences(&context, contig_seq, contig_len, sv->start+1, sv->end+1, stats, &target.alt_ref_map);
            target.sequence = sequences.alt_seq.get();
            alt_start = sequences.targets.alt_start;
            ref_bp1_end = sequences.targets.ref_bp1_end;
            ref_bp2_start = sequences.targets.ref_bp2_start;
            alt_end = sequences.targets.alt_end;
        }
        const std::string& first = templates.begin()->second.sequence;
        bool equal_lengths = true;
        for (const auto& candidate : templates) if (candidate.second.sequence.length() != first.length()) equal_lengths = false;
        if (!equal_lengths) continue;
        // Only columns that differ among candidates for this focal deletion contribute observations.
        std::vector<int> positions;
        for (int i = 0; i < first.length(); i++) {
            for (const auto& candidate : templates) {
                if (candidate.second.sequence[i] == first[i]) continue;
                positions.push_back(i);
                break;
            }
        }
        if (positions.empty()) continue;

        if (!bam_file) {
            bam_file.reset(new open_samFile_t(bam_fname));
            hts_set_fai_filename(bam_file->file, fai_path(reference_fname.c_str()));
        }
        std::string left = chr+":"+std::to_string(alt_start)+"-"+std::to_string(ref_bp1_end);
        std::string right = chr+":"+std::to_string(ref_bp2_start)+"-"+std::to_string(alt_end);
        char* regions[2] = {&left[0], &right[0]};
        hts_itr_t* iter = sam_itr_regarray(bam_file->idx, bam_file->header, regions, 2);
        std::shared_ptr<bam1_t> read(bam_init1(), bam_destroy1);
        while (sam_itr_next(bam_file->file, iter, read.get()) >= 0) {
            if (is_unmapped(read.get()) || !is_primary(read.get())) continue;
            auto pooled = deletion.reads.find(read_name_with_suffix(read.get()));
            if (pooled == deletion.reads.end()) continue;
            const auto& target = templates.at(pooled->second.best_context);
            std::string seq = get_sequence(read.get());
            std::vector<uint8_t> qualities(seq.length(), 255);
            for (sv_t* context : pooled->second.contexts) {
                std::vector<std::string> seqs;
                std::vector<hts_pos_t> offsets;
                auto calibrated = get_genotyping_consensus_qualities(templates.at(context).sequence, {read}, {false}, seqs, offsets, nullptr);
                for (size_t i = 0; i < qualities.size(); i++) qualities[i] = std::min(qualities[i], calibrated[0][i]);
            }
            StripedSmithWaterman::Alignment alignment;
            aligner.Align(seq.c_str(), target.sequence.c_str(), target.sequence.length(), filter, &alignment, 0);
            int ref_pos = alignment.ref_begin, query_pos = alignment.query_begin;
            for (uint32_t encoded_op : alignment.cigar) {
                int op = bam_cigar_op(encoded_op), len = bam_cigar_oplen(encoded_op);
                if (op == BAM_CSOFT_CLIP) continue; // query_begin already accounts for leading clipping.
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    auto position = std::lower_bound(positions.begin(), positions.end(), ref_pos);
                    for (; position != positions.end() && *position < ref_pos+len; position++) {
                        hts_pos_t genomic_pos = target.alt_ref_map[*position].pos;
                        if (genomic_pos < 0) continue;
                        int query_index = query_pos+*position-ref_pos;
                        size_t base = aux_snp_bases.find(seq[query_index]);
                        uint8_t quality = qualities[query_index];
                        if (base == std::string::npos || aux_snp_error(quality) > config.max_seq_error) continue;
                        add_aux_snp_observation(observations[genomic_pos], pooled->first, {int(base), query_index, quality});
                    }
                }
                if (bam_cigar_type(op)&1) query_pos += len;
                if (bam_cigar_type(op)&2) ref_pos += len;
            }
        }
        hts_itr_destroy(iter);
    }
    return observations;
}

inline unsigned allowed_aux_snp_bases(const aux_snp_site_observations_t& observations) {
    std::array<double, 10> log_likelihoods{};
    bool observed = false;
    for (const auto& entry : observations) {
        const auto& observation = entry.second;
        if (observation.base < 0) continue;
        observed = true;
        double error = aux_snp_error(observation.quality);
        double probabilities[4];
        for (int a = 0; a < 4; a++) probabilities[a] = a == observation.base ? 1-error : error/3;
        int genotype = 0;
        for (int a = 0; a < 4; a++) {
            for (int b = a; b < 4; b++) log_likelihoods[genotype++] += std::log((probabilities[a]+probabilities[b])/2);
        }
    }
    if (!observed) return 0;
    double best = *std::max_element(log_likelihoods.begin(), log_likelihoods.end());
    unsigned allowed = 0;
    int genotype = 0;
    for (int a = 0; a < 4; a++) {
        for (int b = a; b < 4; b++) {
            if (best-log_likelihoods[genotype++] <= 1e-9) allowed |= (1u<<a) | (1u<<b);
        }
    }
    return allowed;
}

// TODO: Replace this temporary pass-1 AUX context validator when proper SNP genotyping is available.
inline void validate_aux_snp_contexts(evidence_map_t& evidence, const std::string& chr, const std::vector<sv_t*>& svs, chr_seqs_map_t& chr_seqs, stats_t& stats, config_t& config, const std::string& bam_fname, const std::string& reference_fname, StripedSmithWaterman::Aligner& aligner) {
    auto groups = group_aux_snp_contexts(evidence, svs);
    if (groups.empty()) return;
    char* contig_seq = chr_seqs.get_seq(chr);
    hts_pos_t contig_len = chr_seqs.get_len(chr);
    std::unique_ptr<open_samFile_t> bam_file;
    std::unordered_set<sv_t*> excluded_contexts;
    for (const auto& group : groups) {
        auto observations = collect_aux_snp_observations(group, chr, contig_seq, contig_len, stats, config, bam_fname, reference_fname, aligner, bam_file);
        std::map<hts_pos_t, unsigned> allowed;
        for (const auto& site : observations) {
            unsigned bases = allowed_aux_snp_bases(site.second);
            if (bases) allowed.emplace(site.first, bases);
        }
        if (allowed.empty()) continue;

        std::vector<sv_t*> rejected;
        bool any_survives = false;
        for (const auto& entry : group.profiles) {
            const auto& profile = entry.second;
            bool survives = true;
            for (const auto& site : allowed) {
                size_t base = aux_snp_bases.find(profile.base_at(site.first, contig_seq));
                if (base != std::string::npos && (site.second & (1u<<base))) continue;
                survives = false;
                break;
            }
            if (survives) any_survives = true;
            else rejected.insert(rejected.end(), profile.records.begin(), profile.records.end());
        }
        if (any_survives) excluded_contexts.insert(rejected.begin(), rejected.end());
    }
    for (auto& entry : evidence.read_alt_associations) {
        for (auto& association : entry.second.associations) if (excluded_contexts.count(association.sv)) association.cached_owner = false;
    }
}

#endif
