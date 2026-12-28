#include <fstream>
#include <string>
#include <unordered_set>

#include "../src/sw_utils.h"
#include "../src/sam_utils.h"
#include "../src/vcf_utils.h"
#include "../src/parallel_vcf.h"
#include "../libs/ssw_selected.h"
#include "htslib/vcf.h"

chr_seqs_map_t chr_seqs;

// Returns the insertion as a duplication, or null if the inserted sequence is not similar enough to the flanking reference.
std::shared_ptr<duplication_t> insertion_to_duplication(const std::shared_ptr<sv_t>& sv, const config_t& config) {
    static thread_local StripedSmithWaterman::Aligner aligner(1, 4, 6, 1, false);
    const std::string& ins_seq = sv->ins_seq;
    if (sv->svtype() != "INS" || ins_seq.length() < 50 || ins_seq.length() >= 16000 || ins_seq.find('-') != std::string::npos) return nullptr;

    std::string contig_name = sv->chr;
    hts_pos_t contig_len = chr_seqs.get_len(contig_name);
    if (sv->start <= ins_seq.length()) return nullptr;
    if (sv->start+ins_seq.length() >= contig_len) return nullptr;

    StripedSmithWaterman::Filter filter;
    StripedSmithWaterman::Alignment aln_before, aln_after;
    aligner.Align(ins_seq.c_str(), chr_seqs.get_seq(contig_name)+sv->start-ins_seq.length()+1, ins_seq.length(), filter, &aln_before, 0);
    aligner.Align(ins_seq.c_str(), chr_seqs.get_seq(contig_name)+sv->start+1, ins_seq.length(), filter, &aln_after, 0);

    std::vector<int> prefix_scores = compute_prefix_scores(aln_after.cigar, ins_seq.length(), 1, -4, -6, -1);
    std::vector<int> suffix_scores = compute_suffix_scores(aln_before.cigar, ins_seq.length(), 1, -4, -6, -1);

    int max_score = 0, best_i = 0;
    for (int i = 0; i <= ins_seq.length(); i++) {
        if (prefix_scores[i] + suffix_scores[i] > max_score) {
            max_score = prefix_scores[i] + suffix_scores[i];
            best_i = i;
        }
    }

    bool aln_alter_lc = get_left_clip_size(aln_after) >= config.min_clip_len;
    bool aln_before_rc = get_right_clip_size(aln_before) >= config.min_clip_len;
    int aln_len = 0;
    if (!aln_alter_lc) aln_len += aln_after.query_end-aln_after.query_begin+1;
    if (!aln_before_rc) aln_len += aln_before.query_end-aln_before.query_begin+1;
    if (aln_len < ins_seq.length()) return nullptr;

    auto anchor_aln = std::make_shared<sv_t::anchor_aln_t>(sv->start-ins_seq.length()+best_i, sv->start+best_i, ins_seq.length(), 0);
    auto new_dup = std::make_shared<duplication_t>(contig_name, anchor_aln->start, anchor_aln->end, "", nullptr, nullptr, anchor_aln, anchor_aln);
    new_dup->id = sv->id + "_DUP";
    new_dup->source = sv->source;
    new_dup->hpid = sv->hpid;
    new_dup->ins_to_dup_similarity = max_score / double(ins_seq.length() * 1);
    return new_dup;
}

int main(int argc, char* argv[]) {

    std::string in_vcf_fname = argv[1];
	std::string out_vcf_fname = argv[2];
    std::string reference_fname = argv[3];
    std::string workdir = argv[4];
    int n_threads = argc >= 6 ? std::max(1, std::stoi(argv[5])) : 1;

    std::ifstream full_cmd_fin(workdir + "/cmd.txt");
    std::string full_cmd_str;
    std::getline(full_cmd_fin, full_cmd_str);

    chr_seqs.read_fasta_into_map(reference_fname, true, n_threads);

    contig_map_t contig_map;
    contig_map.load(workdir);

    config_t config;
    config.parse(workdir + "/config.txt");

    vcf_workers_t workers(n_threads);
    vcf_reader_t reader(in_vcf_fname, workers);
    typedef std::vector<std::pair<std::shared_ptr<sv_t>, std::shared_ptr<duplication_t>>> sv_batch_t;
    std::vector<std::shared_ptr<sv_t>> svs;
    std::unordered_set<std::string> new_dup_ids;
    std::unordered_map<std::string, int> unique_key_to_idx;
    reader.read<sv_batch_t>(
        [&config](bcf_hdr_t* hdr, bcf1_t* b, sv_batch_t& batch) {
            std::shared_ptr<sv_t> sv = bcf_to_sv(hdr, b);
            if (sv == nullptr) return;
            std::shared_ptr<duplication_t> new_dup = insertion_to_duplication(sv, config);
            sv->sample_info.gt.clear();
            if (new_dup) new_dup->sample_info.gt.clear();
            batch.push_back({sv, new_dup});
        },
        [&](sv_batch_t& batch) {
            for (auto& sv_dup : batch) {
                svs.push_back(sv_dup.first);
                std::shared_ptr<duplication_t> new_dup = sv_dup.second;
                if (!new_dup) continue;
                new_dup_ids.insert(new_dup->id);
                std::string unique_key = new_dup->unique_key();
                if (unique_key_to_idx.count(unique_key)) {
                    std::shared_ptr<duplication_t> prev_dup = std::dynamic_pointer_cast<duplication_t>(svs[unique_key_to_idx[unique_key]]);
                    if (new_dup->ins_to_dup_similarity > prev_dup->ins_to_dup_similarity) {
                        svs[unique_key_to_idx[unique_key]] = new_dup;
                    }
                } else {
                    unique_key_to_idx[unique_key] = svs.size();
                    svs.push_back(new_dup);
                }
            }
        });

    std::sort(svs.begin(), svs.end(), [&contig_map](const std::shared_ptr<sv_t>& a, const std::shared_ptr<sv_t>& b) { 
        size_t chr_a = contig_map.get_id(a->chr);
        size_t chr_b = contig_map.get_id(b->chr);
        if (chr_a != chr_b) return chr_a < chr_b;
        return sv_output_order(a, b);
    });
    bcf_hdr_t* out_hdr = generate_vcf_header(chr_seqs, "", config, full_cmd_str);
    bcf_hdr_remove(out_hdr, BCF_HL_INFO, "INS_TO_DUP");
    int len = 0;
    const char* ins_to_dup_tag = "##INFO=<ID=INS_TO_DUP,Number=0,Type=Flag,Description=\"Originally an insertion.\">";
    bcf_hdr_add_hrec(out_hdr, bcf_hdr_parse_line(out_hdr, ins_to_dup_tag, &len));

    if (bcf_hdr_set_samples(out_hdr, NULL, 0) != 0) {
        throw std::runtime_error("Failed to unset samples in VCF header");
    }

    vcf_writer_t writer(out_vcf_fname, out_hdr, workers);
    writer.write_all(svs.size(), [&](size_t i, vcf_lines_t& lines) {
        sv_t* sv = svs[i].get();
        vcf_record_ptr_t b(bcf_init(), &bcf_destroy);
        sv2bcf(out_hdr, b.get(), sv, chr_seqs.get_seq(sv->chr), true);
        if (new_dup_ids.count(sv->id) > 0) {
            bcf_update_info_flag(out_hdr, b.get(), "INS_TO_DUP", "", 1);
        }
        lines.add(out_hdr, b.get());
    });
    writer.close();
    exit_without_cleanup();
}
