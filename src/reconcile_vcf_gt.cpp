#include "htslib/hts.h"
#include "vcf_utils.h"
#include "parallel_vcf.h"
#include <htslib/vcf.h>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <string>
#include <vector>
#include <algorithm>

int* imap = NULL;

struct gt_record_t {
    bcf1_t* record;
    float epr;
};

// Load gt_vcf records, retaining only the one with the highest EPR for each unique ID
std::unordered_map<std::string, gt_record_t> load_gt_vcf(vcf_reader_t& reader) {
    typedef std::vector<std::pair<std::string, gt_record_t>> gt_batch_t;
    std::unordered_map<std::string, gt_record_t> gt_records;
    reader.read<gt_batch_t>(
        [](bcf_hdr_t* hdr, bcf1_t* b, gt_batch_t& batch) {
            bcf_unpack(b, BCF_UN_STR);
            std::string id = b->d.id;
            if (id.size() >= 4 && id.compare(id.size() - 4, 4, "_DUP") == 0) {
                id = id.substr(0, id.size() - 4);
            }
            batch.push_back({id, {bcf_dup(b), get_sv_epr(hdr, b)}});
        },
        [&](gt_batch_t& batch) {
            for (auto& id_record : batch) {
                gt_record_t& record = id_record.second;
                auto inserted = gt_records.emplace(id_record.first, record);
                if (inserted.second) continue;
                gt_record_t& previous = inserted.first->second;
                if (record.epr > previous.epr) std::swap(record, previous);
                bcf_destroy(record.record);
            }
        });
    return gt_records;
}

// Copy FORMAT/GT from gt_vcf to base_vcf for matching IDs
void copy_all_format_to_base(vcf_reader_t& base_reader, const std::unordered_map<std::string, gt_record_t>& gt_records, bcf_hdr_t* gt_hdr, vcf_writer_t& writer, bcf_hdr_t* out_hdr) {
    base_reader.read<vcf_lines_t>([&](bcf_hdr_t* base_hdr, bcf1_t* b, vcf_lines_t& lines) {
        bcf_unpack(b, BCF_UN_STR);

        if (bcf_translate(out_hdr, base_hdr, b) != 0) {
            std::cerr << "Error translating record to output header" << std::endl;
            exit(1);
        }
        bcf_subset(out_hdr, b, 1, imap);

        std::string id = b->d.id;
        auto it = gt_records.find(id);
        if (it != gt_records.end()) {
            // Unpacked records are large, so unpack a temporary copy.
            vcf_record_ptr_t gt_record_copy(bcf_dup(it->second.record), &bcf_destroy);
            bcf1_t* gt_record = gt_record_copy.get();
            bcf_unpack(gt_record, BCF_UN_ALL);
            
            // if SVTYPE of gt_record is DUP and SVTYPE of base_record is INS, add GT_AS_DUP tag
            if (get_sv_type(gt_hdr, gt_record) == "DUP" && get_sv_type(base_hdr, b) == "INS") {
                std::stringstream dup_str; 
                dup_str << bcf_seqname(gt_hdr, gt_record) << ":" << std::to_string(gt_record->pos) << "-" << get_sv_end(gt_hdr, gt_record);
                bcf_update_info_string(out_hdr, b, "GT_AS_DUP", dup_str.str().c_str());
            }

            int32_t* gt = NULL, ngt = 0;
            int gt_ret = bcf_get_genotypes(gt_hdr, gt_record, &gt, &ngt);

            if (gt_ret > 0) {
                bcf_update_genotypes(out_hdr, b, gt, ngt);
            }
            free(gt);

            // Clear stale seed lengths and OAR values absent from the genotype record.
            for (const char* key : {"TAL", "TAL2", "OAR1OVL", "OAR1NONOVL", "OAR1OVLID", "OAR1OVLDIFF", "OAR2", "OAR2OVL", "OAR2NONOVL", "OAR2OVLID", "OAR2OVLDIFF"}) {
                if (bcf_get_fmt(gt_hdr, gt_record, key) == nullptr) bcf_update_format_int32(out_hdr, b, key, NULL, 0);
            }
            bcf_fmt_t* fmt = gt_record->d.fmt;
            for (int i = 0; i < gt_record->n_fmt; i++) {
                const char* key = bcf_hdr_int2id(gt_hdr, BCF_DT_ID, fmt[i].id);
                int type = bcf_hdr_id2type(gt_hdr, BCF_HL_FMT, fmt[i].id);

                if (std::string(key) == "GT") {
                    continue;
                }

                int nvalues = 0, temp = 0;
                if (type == BCF_HT_INT) {
                    int32_t* values = NULL;
                    nvalues = bcf_get_format_int32(gt_hdr, gt_record, key, &values, &temp);
                    if (nvalues > 0) {
                        bcf_update_format_int32(out_hdr, b, key, values, nvalues);
                    }
                    free(values);
                } else if (type == BCF_HT_REAL) {
                    float* values = NULL;
                    nvalues = bcf_get_format_float(gt_hdr, gt_record, key, &values, &temp);
                    if (nvalues > 0) {
                        bcf_update_format_float(out_hdr, b, key, values, nvalues);
                    }
                    free(values);
                } else if (type == BCF_HT_STR) {
                    char* values = NULL;
                    nvalues = bcf_get_format_char(gt_hdr, gt_record, key, &values, &temp);
                    if (nvalues > 0) {
                        bcf_update_format_char(out_hdr, b, key, values, nvalues);
                    }
                    free(values);
                }
            }

            bcf_update_filter(out_hdr, b, NULL, 0);
            if (gt_record->d.n_flt > 0) {
                for (int i = 0; i < gt_record->d.n_flt; i++) {
                    bcf_add_filter(out_hdr, b, gt_record->d.flt[i]);
                }
            }

            // copy INFO/HARD_FILTERS from gt_record to b
            int n_hard_filters = 0;
            char* hard_filters = NULL;
            if (bcf_get_info_string(gt_hdr, gt_record, "HARD_FILTERS", &hard_filters, &n_hard_filters) > 0) {
                bcf_update_info_string(out_hdr, b, "HARD_FILTERS", hard_filters);
            }
            free(hard_filters);

            int hp_genotyped_len = 0;
            int hp_genotyped_flag = 0;
            if (bcf_get_info_flag(gt_hdr, gt_record, "HP_GENOTYPED", &hp_genotyped_flag, &hp_genotyped_len) > 0) {
                bcf_update_info_flag(out_hdr, b, "HP_GENOTYPED", "", 1);
            }

            int32_t* hp_ref_range = NULL;
            int n_hp_ref_range = 0;
            if (bcf_get_info_int32(gt_hdr, gt_record, "HP_REF_RANGE", &hp_ref_range, &n_hp_ref_range) > 0) {
                bcf_update_info_int32(out_hdr, b, "HP_REF_RANGE", hp_ref_range, n_hp_ref_range);
            }
            free(hp_ref_range);
        } else {
            int32_t missing_gt[2] = { bcf_gt_missing, bcf_gt_missing };
            bcf_update_genotypes(out_hdr, b, missing_gt, 2);
        }

        lines.add(out_hdr, b);
    },
    [&](vcf_lines_t& lines) { writer.write(lines); });
}

int main(int argc, char** argv) {
    if (argc != 5 && argc != 6) {
        std::cerr << "Usage: " << argv[0] << " <base_vcf> <gt_vcf> <out_vcf> <sample> [threads]" << std::endl;
        return 1;
    }

    std::string base_vcf_fname = argv[1];
    std::string gt_vcf_fname = argv[2];
    std::string out_vcf_fname = argv[3];
    std::string sample = argv[4];
    int n_threads = argc == 6 ? std::max(1, std::stoi(argv[5])) : 4;

    vcf_workers_t workers(n_threads);

    // Load gt_vcf records, keeping the one with the highest EPR per ID
    vcf_reader_t gt_reader(gt_vcf_fname, workers);
    bcf_hdr_t* gt_hdr = gt_reader.hdr.get();
    auto gt_records = load_gt_vcf(gt_reader);

    // reset samples in out header
    vcf_reader_t base_reader(base_vcf_fname, workers);
    bcf_hdr_t* out_hdr = bcf_subset_header(base_reader.hdr.get(), sample, imap);
    add_fmt_tags(out_hdr);
    int len = 0;

    const char* training_set_header_key = "SurVeyorTrainingSetSHA256";
    bcf_hrec_t* training_set_hrec = bcf_hdr_get_hrec(gt_hdr, BCF_HL_GEN, training_set_header_key, NULL, NULL);
    if (training_set_hrec) {
        bcf_hdr_remove(out_hdr, BCF_HL_GEN, training_set_header_key);
        if (bcf_hdr_add_hrec(out_hdr, bcf_hrec_dup(training_set_hrec)) < 0) {
            std::cerr << "Error copying training-set header to output VCF" << std::endl;
            exit(1);
        }
    }

    bcf_hdr_remove(out_hdr, BCF_HL_INFO, "HP_GENOTYPED");
    const char* hp_genotyped_tag = "##INFO=<ID=HP_GENOTYPED,Number=0,Type=Flag,Description=\"This variant was genotyped using the homopolymer-specific genotyping path.\">";
    bcf_hdr_add_hrec(out_hdr, bcf_hdr_parse_line(out_hdr, hp_genotyped_tag, &len));

    bcf_hdr_remove(out_hdr, BCF_HL_INFO, "HP_REF_RANGE");
    const char* hp_ref_range_tag = "##INFO=<ID=HP_REF_RANGE,Number=2,Type=Integer,Description=\"1-based half-open [start,end) coordinates of the reference homopolymer run used in homopolymer-specific genotyping.\">";
    bcf_hdr_add_hrec(out_hdr, bcf_hdr_parse_line(out_hdr, hp_ref_range_tag, &len));
    
    bcf_hdr_remove(out_hdr, BCF_HL_INFO, "GT_AS_DUP");
    const char* gt_as_dup_tag = "##INFO=<ID=GT_AS_DUP,Number=1,Type=String,Description=\"This insertions was genotyped as the duplication provided in this field.\">";
    bcf_hdr_add_hrec(out_hdr, bcf_hdr_parse_line(out_hdr, gt_as_dup_tag, &len));
    
    // Write updated records to base_vcf
    vcf_writer_t writer(out_vcf_fname, out_hdr, workers);
    copy_all_format_to_base(base_reader, gt_records, gt_hdr, writer, out_hdr);
    writer.close_and_index();
    exit_without_cleanup();
}
