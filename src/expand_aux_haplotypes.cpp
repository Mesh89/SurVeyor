#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "../libs/cptl_stl.h"
#include "sam_utils.h"
#include "var_utils.h"
#include "vcf_utils.h"

struct aux_haplotype_t {
    std::string sequence;
    std::vector<allele_edit_t> edits;
    int main_begin = 0, main_end = 0;
};

aux_haplotype_t build_aux_haplotype(sv_t& sv, char* chr_seq, hts_pos_t chr_len) {
    size_t n_atoms = sv.aux_snps.size() + sv.aux_indels.size();
    if (n_atoms == 0 || n_atoms > 300) return {};
    std::string svtype = sv.svtype();
    if (svtype != "DEL" && svtype != "INS" && svtype != "RPL") return {};
    if (sv.incomplete_ins_seq() || (svtype != "DEL" && sv.ins_seq.empty())) return {};

    hts_pos_t atom_beg = sv.start, atom_end = sv.end;
    hts_pos_t left_inserted = 0, right_inserted = 0;
    for (const snp_t& snp : sv.aux_snps) {
        atom_beg = std::min(atom_beg, snp.pos);
        atom_end = std::max(atom_end, snp.pos);
    }
    for (const auto& indel : sv.aux_indels) {
        atom_beg = std::min(atom_beg, indel->start);
        atom_end = std::max(atom_end, indel->end);
        if (indel->end < sv.start) left_inserted += indel->ins_seq.length();
        if (indel->start >= sv.end) right_inserted += indel->ins_seq.length();
    }
    if (atom_end-atom_beg > 20000) return {};

    // Flank lengths count haplotype bases, including AUX insertions.
    hts_pos_t left_len = sv.start-atom_beg+201+left_inserted;
    hts_pos_t right_len = atom_end-sv.end+200+right_inserted;
    auto aux_indels = sv.aux_indels;
    auto aux_snps = sv.aux_snps;
    aux_haplotype_t result;
    std::vector<allele_edit_t> right_edits;
    std::unique_ptr<char[]> left, right;
    try {
        left.reset(generate_haplotype_left(chr_seq, sv.start, left_len, aux_indels, aux_snps, &result.edits, nullptr, sv.id, sv.chr));
        right.reset(generate_haplotype_right(chr_seq, chr_len, sv.end+1, right_len, aux_indels, aux_snps, &right_edits, nullptr, sv.id, sv.chr));
    } catch (...) {
        return {};
    }

    result.main_begin = strlen(left.get());
    result.main_end = result.main_begin + sv.ins_seq.length();
    result.sequence = std::string(left.get()) + sv.ins_seq;
    int right_offset = result.sequence.length();
    result.sequence += right.get();
    to_uppercase(&result.sequence[0]);
    for (allele_edit_t edit : right_edits) {
        edit.alt_begin += right_offset;
        edit.alt_end += right_offset;
        result.edits.push_back(edit);
    }
    return result;
}

std::string upper_window(const char* chr_seq, hts_pos_t begin, hts_pos_t end) {
    std::string sequence(chr_seq+begin, end-begin);
    for (char& base : sequence) base = std::toupper(static_cast<unsigned char>(base));
    return sequence;
}

// In a 4-letter alphabet, strstr is several times faster than std::string::find, which stops at every occurrence of the first base.
bool has_substring(const std::string& sequence, const std::string& pattern) {
    return strstr(sequence.c_str(), pattern.c_str()) != nullptr;
}

std::vector<std::string> atom_signatures(const std::string& haplotype, int begin, int end, const std::string& other, const std::string* other2 = nullptr) {
    std::vector<std::pair<int, int>> intervals;
    if (end-begin+20 > 120) {
        intervals.push_back({begin, begin});
        intervals.push_back({end, end});
    } else {
        intervals.push_back({begin, end});
    }

    std::vector<std::string> signatures;
    for (const auto& interval : intervals) {
        for (int flank = 10; flank <= 75; flank += 5) {
            if (interval.first < flank || interval.second+flank > haplotype.size()) break;
            std::string signature = haplotype.substr(interval.first-flank, interval.second-interval.first+2*flank);
            if (!has_substring(other, signature) && (!other2 || !has_substring(*other2, signature))) {
                signatures.push_back(std::move(signature));
                break;
            }
        }
    }
    return signatures;
}

void paired_signatures(const std::string& seq_a, int a_begin, int a_end, const std::string& seq_b, int b_begin, int b_end, const std::string* other_a2, const std::string* other_b2, std::vector<std::string>& out_a, std::vector<std::string>& out_b) {
    out_a.clear();
    out_b.clear();
    std::vector<std::pair<int, int>> intervals_a{{a_begin, a_end}}, intervals_b{{b_begin, b_end}};
    if (a_end-a_begin > 1) intervals_a = {{a_begin, a_begin}, {a_end, a_end}};
    if (b_end-b_begin > 1) intervals_b = {{b_begin, b_begin}, {b_end, b_end}};
    for (int flank = 10; flank <= 75; flank += 5) {
        std::vector<std::string> signatures_a, signatures_b;
        for (const auto& interval : intervals_a) {
            if (interval.first < flank || interval.second+flank > seq_a.size()) return;
            std::string signature = seq_a.substr(interval.first-flank, interval.second-interval.first+2*flank);
            if (!has_substring(seq_b, signature) && (!other_a2 || !has_substring(*other_a2, signature))) signatures_a.push_back(std::move(signature));
        }
        for (const auto& interval : intervals_b) {
            if (interval.first < flank || interval.second+flank > seq_b.size()) return;
            std::string signature = seq_b.substr(interval.first-flank, interval.second-interval.first+2*flank);
            if (!has_substring(seq_a, signature) && (!other_b2 || !has_substring(*other_b2, signature))) signatures_b.push_back(std::move(signature));
        }
        if (signatures_a.size() == intervals_a.size() && signatures_b.size() == intervals_b.size()) {
            out_a = std::move(signatures_a);
            out_b = std::move(signatures_b);
            return;
        }
    }
}

// Require main-linked evidence; cut main signatures without this atom and in reference context so a false nearby atom cannot hide the main.
// full-haplotype exclusions reject shifted repeat matches, and paired junctions avoid unequal-length evidence.
bool atom_is_contradicted(const aux_haplotype_t& haplotype, const allele_edit_t& edit, const char* chr_seq, hts_pos_t chr_len, const std::vector<std::pair<std::string, std::string>>& reads, const std::vector<std::string>& main_signatures, const std::string& main_reference) {
    std::string reference(chr_seq+edit.ref_begin, edit.ref_end-edit.ref_begin);
    std::string reverted = haplotype.sequence;
    reverted.replace(edit.alt_begin, edit.alt_end-edit.alt_begin, reference);
    std::vector<std::string> signatures, anti_signatures;
    paired_signatures(haplotype.sequence, edit.alt_begin, edit.alt_end, reverted, edit.alt_begin, edit.alt_begin+reference.length(), nullptr, nullptr, signatures, anti_signatures);
    if (signatures.empty() || anti_signatures.empty()) return false;

    auto atom_main_signatures = main_signatures;
    if (edit.alt_end <= haplotype.main_begin || edit.alt_begin >= haplotype.main_end) {
        int mb = haplotype.main_begin, me = haplotype.main_end;
        if (edit.alt_end <= haplotype.main_begin) {
            int shift = int(reference.length())-(edit.alt_end-edit.alt_begin);
            mb += shift;
            me += shift;
        }
        std::string reverted_ref_main = reverted;
        reverted_ref_main.replace(mb, me-mb, main_reference);
        std::string ref_main = haplotype.sequence;
        ref_main.replace(haplotype.main_begin, haplotype.main_end-haplotype.main_begin, main_reference);
        auto additional_main_signatures = atom_signatures(reverted, mb, me, reverted_ref_main, &ref_main);
        atom_main_signatures.insert(atom_main_signatures.end(), additional_main_signatures.begin(), additional_main_signatures.end());
    }

    hts_pos_t window_begin = std::max(hts_pos_t(0), edit.ref_begin-100), window_end = std::min(chr_len, edit.ref_end+100);
    std::string ref_window = upper_window(chr_seq, window_begin, window_end);
    int rb = edit.ref_begin-window_begin, re = edit.ref_end-window_begin;
    int atom_len = edit.alt_end-edit.alt_begin;
    std::string atom_window = ref_window;
    atom_window.replace(rb, re-rb, haplotype.sequence.substr(edit.alt_begin, atom_len));
    std::vector<std::string> ref_signatures, ref_anti_signatures;
    paired_signatures(atom_window, rb, rb+atom_len, ref_window, rb, re, &reverted, &haplotype.sequence, ref_signatures, ref_anti_signatures);
    signatures.insert(signatures.end(), ref_signatures.begin(), ref_signatures.end());
    anti_signatures.insert(anti_signatures.end(), ref_anti_signatures.begin(), ref_anti_signatures.end());

    int atom_reads = 0;
    std::unordered_map<std::string, std::array<bool, 3>> pair_flags;
    for (const auto& read : reads) {
        bool carries_main = std::any_of(atom_main_signatures.begin(), atom_main_signatures.end(), [&](const std::string& signature) { return has_substring(read.second, signature); });
        bool carries_atom = std::any_of(signatures.begin(), signatures.end(), [&](const std::string& signature) { return has_substring(read.second, signature); });
        bool carries_alt = std::any_of(anti_signatures.begin(), anti_signatures.end(), [&](const std::string& signature) { return has_substring(read.second, signature); });
        atom_reads += carries_atom;
        auto& flags = pair_flags[read.first];
        flags[0] = flags[0] || carries_main;
        flags[1] = flags[1] || carries_atom;
        flags[2] = flags[2] || carries_alt;
    }
    int pairs_main_atom = 0, pairs_main_alt = 0;
    for (const auto& pair : pair_flags) {
        pairs_main_atom += pair.second[0] && pair.second[1];
        pairs_main_alt += pair.second[0] && pair.second[2];
    }
    return pairs_main_alt >= 1 && pairs_main_atom == 0 && atom_reads <= 2;
}

struct hp_tail_read_t {
    bool reverse;
    hts_pos_t pos, unclipped_start, unclipped_end;
    std::vector<uint32_t> cigar;
    size_t sequence_index;
};

hts_pos_t nearest_hp_boundary(const char* chr_seq, hts_pos_t chr_len, hts_pos_t pos, int direction) {
    const int max_tail_pos = 66;
    for (hts_pos_t near = pos+direction; near >= 0 && near < chr_len && (near-pos)*direction <= max_tail_pos; near += direction) {
        char base = chr_seq[near];
        // A run must start on this side of the SNP, even if it extends beyond the search distance.
        if (base == chr_seq[near-direction] || !is_genomic_base(base)) continue;
        hts_pos_t beyond = near+direction;
        while (beyond >= 0 && beyond < chr_len && chr_seq[beyond] == base) beyond += direction;
        if ((beyond-near)*direction >= MIN_REF_HP_LEN) return direction < 0 ? beyond+1 : beyond;
        near = beyond-direction;
    }
    return -1;
}

int aligned_query_pos(const hp_tail_read_t& read, hts_pos_t pos) {
    if (pos < read.pos || pos >= read.unclipped_end) return -1;
    hts_pos_t ref_pos = read.pos;
    int query_pos = 0;
    for (uint32_t c : read.cigar) {
        int len = bam_cigar_oplen(c), consumes = bam_cigar_type(bam_cigar_op(c));
        if (consumes & 2) {
            if (pos < ref_pos+len) return (consumes & 1) ? query_pos+pos-ref_pos : -1;
            ref_pos += len;
        }
        if (consumes & 1) query_pos += len;
    }
    return -1;
}

std::vector<double> make_log_factorials(size_t max_n) {
    std::vector<double> values(max_n+1, 0);
    for (size_t i = 1; i <= max_n; i++) values[i] = values[i-1]+std::log(double(i));
    return values;
}

struct hp_tail_counts_t {
    size_t tail_alt = 0, tail_n = 0, clean_alt = 0, clean_n = 0;

    void add(bool tail, bool alt) {
        if (tail) {
            tail_n++;
            tail_alt += alt;
        } else {
            clean_n++;
            clean_alt += alt;
        }
    }

    double p_value() const {
        const size_t max_n = 1000000;
        size_t n = tail_n+clean_n;
        if (tail_alt == 0 || clean_n == 0 || clean_alt != 0 || n > max_n) return 1;
        static const std::vector<double> log_factorials = make_log_factorials(max_n);
        // With no clean ALT reads, the upper tail is the probability of putting every ALT read in the tail group.
        return std::exp(log_factorials[tail_n]-log_factorials[tail_n-tail_alt]+log_factorials[n-tail_alt]-log_factorials[n]);
    }
};

bool snp_is_hp_tail_artefact(const snp_t& snp, const char* chr_seq, hts_pos_t chr_len, const std::vector<hp_tail_read_t>& hp_reads, const std::vector<std::pair<std::string, std::string>>& reads) {
    hts_pos_t left_start = nearest_hp_boundary(chr_seq, chr_len, snp.pos, -1);
    hts_pos_t right_end = nearest_hp_boundary(chr_seq, chr_len, snp.pos, 1);
    int n_sides = (left_start >= 0)+(right_end >= 0);
    if (n_sides == 0) return false;

    char alt_base = toupper(snp.alt_base);
    hp_tail_counts_t left, right;
    for (const auto& read : hp_reads) {
        int query_pos = aligned_query_pos(read, snp.pos);
        if (query_pos < 0) continue;
        bool alt = toupper(reads[read.sequence_index].second[query_pos]) == alt_base;
        if (left_start >= 0) left.add(!read.reverse && read.unclipped_start <= left_start, alt);
        if (right_end >= 0) right.add(read.reverse && read.unclipped_end >= right_end, alt);
    }
    double p = std::min(left.p_value(), right.p_value())*n_sides;
    return p < 1e-3;
}

bool filter_aux_atoms(sv_t& sv, char* chr_seq, hts_pos_t chr_len, open_samFile_t& bam_file, stats_t& stats) {
    aux_haplotype_t haplotype = build_aux_haplotype(sv, chr_seq, chr_len);
    if (haplotype.edits.empty()) return false;

    hts_pos_t begin = sv.start, end = sv.end;
    for (const auto& edit : haplotype.edits) {
        begin = std::min(begin, edit.ref_begin);
        end = std::max(end, edit.ref_end);
    }
    hts_pos_t fetch_beg = std::max(hts_pos_t(0), begin-160), fetch_end = std::min(chr_len, end+160);
    int64_t max_reads = int64_t(4) * stats.get_max_depth(sv.chr) * (fetch_end-fetch_beg+stats.read_len) / stats.read_len;
    int tid = sam_hdr_name2tid(bam_file.header, sv.chr.c_str());
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_queryi(bam_file.idx, tid, fetch_beg, fetch_end), &hts_itr_destroy);
    if (!iter) throw std::runtime_error("Unable to fetch reads for " + sv.id + ".");
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
    std::vector<std::pair<std::string, std::string>> reads;
    std::vector<hp_tail_read_t> hp_reads;
    int status;
    while ((status = sam_itr_next(bam_file.file, iter.get(), read.get())) >= 0) {
        if (!is_primary(read.get()) || read->core.l_qseq == 0) continue;
        std::string sequence(read->core.l_qseq, '\0');
        const uint8_t* encoded = bam_get_seq(read.get());
        for (int i = 0; i < read->core.l_qseq; i++) sequence[i] = seq_nt16_str[bam_seqi(encoded, i)];
        reads.push_back({bam_get_qname(read.get()), std::move(sequence)});
        if (int64_t(reads.size()) >= max_reads) return false;
        if (!(read->core.flag & (BAM_FUNMAP | BAM_FQCFAIL | BAM_FDUP))) {
            const uint32_t* cigar = bam_get_cigar(read.get());
            hp_reads.push_back({bool(bam_is_rev(read.get())), read->core.pos, get_unclipped_start(read.get()), get_unclipped_end(read.get()), std::vector<uint32_t>(cigar, cigar+read->core.n_cigar), reads.size()-1});
        }
    }
    if (status < -1) throw std::runtime_error("Unable to read BAM for " + sv.id + ".");

    std::string ref_main = haplotype.sequence;
    std::string main_reference = sv.svtype() == "INS" ? "" : std::string(chr_seq+sv.start+1, sv.end-sv.start);
    ref_main.replace(haplotype.main_begin, haplotype.main_end-haplotype.main_begin, main_reference);
    auto main_signatures = atom_signatures(haplotype.sequence, haplotype.main_begin, haplotype.main_end, ref_main);
    hts_pos_t window_begin = std::max(hts_pos_t(0), sv.start-99), window_end = std::min(chr_len, sv.end+101);
    std::string left_ref = upper_window(chr_seq, window_begin, sv.start+1), right_ref = upper_window(chr_seq, sv.end+1, window_end);
    int main_len = haplotype.main_end-haplotype.main_begin;
    std::string main_only = left_ref + haplotype.sequence.substr(haplotype.main_begin, main_len) + right_ref;
    std::string ref_window = upper_window(chr_seq, window_begin, window_end);
    auto reference_main_signatures = atom_signatures(main_only, left_ref.length(), left_ref.length()+main_len, ref_window, &ref_main);
    main_signatures.insert(main_signatures.end(), reference_main_signatures.begin(), reference_main_signatures.end());

    // Match edits back to the original AUX order, including shared-anchor insertions.
    std::vector<bool> used_edits(haplotype.edits.size(), false);
    auto contradicted = [&](allele_edit_kind_t kind, hts_pos_t ref_begin, hts_pos_t ref_end, const std::string& alt) {
        for (size_t i = 0; i < haplotype.edits.size(); i++) {
            const auto& edit = haplotype.edits[i];
            if (used_edits[i] || edit.kind != kind || edit.ref_begin != ref_begin || edit.ref_end != ref_end) continue;
            if (edit.alt_end-edit.alt_begin != alt.length() || haplotype.sequence.compare(edit.alt_begin, alt.length(), alt) != 0) continue;
            used_edits[i] = true;
            return atom_is_contradicted(haplotype, edit, chr_seq, chr_len, reads, main_signatures, main_reference);
        }
        return false;
    };
    bool removed_hp_tail_snp = false;
    std::vector<snp_t> retained_snps;
    for (const auto& snp : sv.aux_snps) {
        if (contradicted(allele_edit_kind_t::SNP, snp.pos, snp.pos+1, std::string(1, snp.alt_base))) continue;
        if (snp_is_hp_tail_artefact(snp, chr_seq, chr_len, hp_reads, reads)) {
            removed_hp_tail_snp = true;
            continue;
        }
        retained_snps.push_back(snp);
    }
    std::vector<std::shared_ptr<sv_t>> retained_indels;
    for (const auto& indel : sv.aux_indels) {
        std::string alt = indel->svtype() == "DEL" ? "" : indel->ins_seq;
        alt.erase(std::remove(alt.begin(), alt.end(), '-'), alt.end());
        if (!contradicted(allele_edit_kind_t::INDEL, indel->start+1, indel->end+1, alt)) retained_indels.push_back(indel);
    }
    sv.aux_snps = std::move(retained_snps);
    sv.aux_indels = std::move(retained_indels);
    return removed_hp_tail_snp;
}

std::shared_ptr<sv_t> copy_indel_atom(std::shared_ptr<sv_t> sv) {
    std::shared_ptr<sv_t> copy;
    if (sv->svtype() == "DEL") {
        copy = std::make_shared<deletion_t>(sv->chr, sv->start, sv->end, sv->ins_seq, nullptr, nullptr, nullptr, nullptr);
    } else if (sv->svtype() == "INS") {
        copy = std::make_shared<insertion_t>(sv->chr, sv->start, sv->end, sv->ins_seq, nullptr, nullptr, nullptr, nullptr);
    } else {
        throw std::runtime_error("Unsupported AUX_INDEL type in haplotype expansion: " + sv->svtype());
    }
    copy->id = sv->id;
    copy->source = sv->source;
    copy->hpid = sv->hpid;
    return copy;
}

void append_indel_atoms(std::vector<std::shared_ptr<sv_t>>& dest, std::shared_ptr<sv_t> sv) {

    if (sv->svtype() != "DEL" && sv->svtype() != "INS") return;

    if (sv->start != sv->end && !sv->ins_seq.empty()) {
        std::shared_ptr<sv_t> del = std::make_shared<deletion_t>(sv->chr, sv->start, sv->end, "", nullptr, nullptr, nullptr, nullptr);
        del->id = sv->id;
        del->source = sv->source;
        del->hpid = sv->hpid;
        dest.push_back(del);

        std::shared_ptr<sv_t> ins = std::make_shared<insertion_t>(sv->chr, sv->start, sv->start, sv->ins_seq, nullptr, nullptr, nullptr, nullptr);
        ins->id = sv->id;
        ins->source = sv->source;
        ins->hpid = sv->hpid;
        dest.push_back(ins);
        return;
    }

    dest.push_back(copy_indel_atom(sv));
}

std::shared_ptr<sv_t> make_aux_indel_record(std::shared_ptr<sv_t> parent, size_t aux_idx) {
    std::shared_ptr<sv_t> aux_record = copy_indel_atom(parent->aux_indels[aux_idx]);
    aux_record->id = parent->id + ".AUX_INDEL." + std::to_string(aux_idx);
    aux_record->source = parent->source;
    aux_record->sample_info = parent->sample_info;
    aux_record->hpid = parent->hpid;
    aux_record->junction_remap_ref_beg = parent->junction_remap_ref_beg;
    aux_record->junction_remap_ref_end = parent->junction_remap_ref_end;
    aux_record->aux_snps = parent->aux_snps;
    if (parent->svtype() != "INS" || !parent->incomplete_ins_seq()) append_indel_atoms(aux_record->aux_indels, parent);
    for (size_t i = 0; i < parent->aux_indels.size(); i++) {
        if (i != aux_idx) {
            aux_record->aux_indels.push_back(copy_indel_atom(parent->aux_indels[i]));
        }
    }
    return aux_record;
}

int main(int argc, char* argv[]) {
    if (argc != 6 && argc != 7) {
        throw std::runtime_error("Usage: expand_aux_haplotypes <in.vcf.gz> <out.vcf.gz> <reference.fa> <bam> <workdir> [threads]");
    }

    std::string in_vcf_fname = argv[1];
    std::string out_vcf_fname = argv[2];
    std::string reference_fname = argv[3];
    std::string bam_fname = argv[4];
    std::string workdir = argv[5];
    int n_threads = argc >= 7 ? std::max(1, std::stoi(argv[6])) : 1;

    config_t config;
    config.parse(workdir + "/config.txt");
    stats_t stats;
    stats.parse(workdir + "/stats.txt", config.per_contig_stats);

    chr_seqs_map_t chr_seqs;
    chr_seqs.read_fasta_into_map(reference_fname, true, n_threads);

    htsFile* in_vcf_file = bcf_open(in_vcf_fname.c_str(), "r");
    if (in_vcf_file == NULL) {
        throw std::runtime_error("Unable to open file " + in_vcf_fname + ".");
    }
    bcf_hdr_t* hdr = bcf_hdr_read(in_vcf_file);
    if (hdr == NULL) {
        throw std::runtime_error("Unable to read VCF header from " + in_vcf_fname + ".");
    }

    std::vector<std::shared_ptr<sv_t>> svs;
    bcf1_t* b = bcf_init();
    while (bcf_read(in_vcf_file, hdr, b) == 0) {
        std::shared_ptr<sv_t> sv = bcf_to_sv(hdr, b);
        if (sv == nullptr) continue;
        sv->vcf_entry = bcf_dup(b);
        svs.push_back(sv);
    }
    bcf_destroy(b);
    hts_close(in_vcf_file);

    std::vector<std::pair<std::shared_ptr<sv_t>, bcf1_t*>> expanded_svs;
    for (const auto& sv : svs) {
        expanded_svs.push_back({sv, sv->vcf_entry});
        for (size_t aux_idx = 0; aux_idx < sv->aux_indels.size(); aux_idx++) {
            expanded_svs.push_back({make_aux_indel_record(sv, aux_idx), sv->vcf_entry});
        }
    }
    std::vector<std::shared_ptr<sv_t>> filter_svs;
    for (const auto& record : expanded_svs) filter_svs.push_back(record.first);
    std::stable_sort(filter_svs.begin(), filter_svs.end(), [](const std::shared_ptr<sv_t>& a, const std::shared_ptr<sv_t>& b) { return std::tie(a->chr, a->start) < std::tie(b->chr, b->start); });

    std::vector<char> removed_hp_tail_snp(filter_svs.size(), false);
    bam_pool_t bam_pool(n_threads, bam_fname, reference_fname);
    ctpl::thread_pool thread_pool(n_threads);
    std::vector<std::future<void>> futures;
    for (size_t block_beg = 0; block_beg < filter_svs.size(); block_beg += 8) {
        size_t block_end = std::min(block_beg+8, filter_svs.size());
        futures.push_back(thread_pool.push([&bam_pool, &chr_seqs, &filter_svs, &stats, &removed_hp_tail_snp, block_beg, block_end](int id) {
            open_samFile_t* bam_file = bam_pool.get_bam_reader(id);
            for (size_t i = block_beg; i < block_end; i++) {
                const auto& sv = filter_svs[i];
                removed_hp_tail_snp[i] = filter_aux_atoms(*sv, chr_seqs.get_seq(sv->chr), chr_seqs.get_len(sv->chr), *bam_file, stats);
            }
        }));
    }
    for (auto& future : futures) future.get();

    std::unordered_map<std::string, size_t> hp_tail_groups;
    for (size_t i = 0; i < filter_svs.size(); i++) {
        if (removed_hp_tail_snp[i]) hp_tail_groups.emplace(filter_svs[i]->unique_key(), expanded_svs.size());
    }
    std::vector<char> dropped(expanded_svs.size(), false);
    std::vector<char> promoted_pass(expanded_svs.size(), false);
    if (!hp_tail_groups.empty()) {
        for (size_t i = 0; i < expanded_svs.size(); i++) {
            sv_t* sv = expanded_svs[i].first.get();
            auto group = hp_tail_groups.find(sv->unique_key());
            if (group == hp_tail_groups.end()) continue;
            size_t& kept_idx = group->second;
            if (kept_idx == expanded_svs.size()) {
                kept_idx = i;
                continue;
            }
            sv_t* kept = expanded_svs[kept_idx].first.get();
            if (!kept->is_pass() && sv->is_pass()) {
                kept->sample_info.filters.swap(sv->sample_info.filters);
                promoted_pass[kept_idx] = true;
            }
            dropped[i] = true;
        }
    }

    std::vector<bcf1_t*> out_records;
    for (size_t i = 0; i < expanded_svs.size(); i++) {
        if (dropped[i]) continue;
        const auto& record = expanded_svs[i];
        bcf1_t* out_record = bcf_init();
        sv2bcf(hdr, out_record, record.first.get(), chr_seqs.get_seq(record.first->chr));
        copy_all_fmt(hdr, record.second, out_record);
        // Copying FORMAT restores the original FT, so reapply PASS for a promoted record.
        if (promoted_pass[i]) {
            const char* pass[] = {"PASS"};
            bcf_update_format_string(hdr, out_record, "FT", pass, 1);
        }
        out_records.push_back(out_record);
    }
    std::stable_sort(out_records.begin(), out_records.end(), [](const bcf1_t* a, const bcf1_t* b) {
        return std::tie(a->rid, a->pos) < std::tie(b->rid, b->pos);
    });

    htsFile* out_vcf_file = bcf_open(out_vcf_fname.c_str(), "wz");
    if (out_vcf_file == NULL) {
        throw std::runtime_error("Unable to open file " + out_vcf_fname + ".");
    }
    if (bcf_hdr_write(out_vcf_file, hdr) != 0) {
        throw std::runtime_error("Failed to write VCF header to " + out_vcf_fname + ".");
    }
    for (bcf1_t* record : out_records) {
        if (bcf_write(out_vcf_file, hdr, record) != 0) {
            throw std::runtime_error("Failed to write VCF record to " + out_vcf_fname + ".");
        }
    }

    hts_close(out_vcf_file);
    bcf_hdr_destroy(hdr);
    for (bcf1_t* record : out_records) {
        bcf_destroy(record);
    }

    tbx_index_build(out_vcf_fname.c_str(), 0, &tbx_conf_vcf);
    exit_without_cleanup();
}
