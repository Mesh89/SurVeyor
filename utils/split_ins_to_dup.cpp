#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

#include "htslib/vcf.h"
#include "../src/parallel_vcf.h"
#include "../src/vcf_utils.h"

struct split_lines_t {
    vcf_lines_t ins_to_dup, remaining;
};

void split_ins_to_dup(const std::string& input_fname, const std::string& ins_to_dup_fname, const std::string& remaining_fname, int n_threads) {
    vcf_workers_t workers(n_threads);
    vcf_reader_t in(input_fname, workers);
    vcf_writer_t ins_to_dup(ins_to_dup_fname, in.hdr.get(), workers), remaining(remaining_fname, in.hdr.get(), workers);
    in.read<split_lines_t>(
        [](bcf_hdr_t* hdr, bcf1_t* record, split_lines_t& lines) {
            bcf_unpack(record, BCF_UN_STR);
            bool converted = bcf_get_info(hdr, record, "INS_TO_DUP") != NULL;
            if (converted) {
                std::string id = record->d.id;
                id.resize(id.size() > 4 ? id.size()-4 : 0);
                if (bcf_update_id(hdr, record, id.c_str()) != 0) throw std::runtime_error("Failed to update a VCF ID.");
            }
            normalize_vcf_end(hdr, record);
            (converted ? lines.ins_to_dup : lines.remaining).add(hdr, record);
        },
        [&](split_lines_t& lines) {
            ins_to_dup.write(lines.ins_to_dup);
            remaining.write(lines.remaining);
        });
    ins_to_dup.close();
    remaining.close();
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) {
        std::cerr << "Usage: split_ins_to_dup <in.vcf.gz> <ins_to_dup.vcf.gz> <remaining.vcf.gz> [threads]\n";
        return 1;
    }
    try {
        int n_threads = argc == 5 ? std::stoi(argv[4]) : 1;
        if (n_threads < 1) throw std::runtime_error("The number of threads must be positive.");
        split_ins_to_dup(argv[1], argv[2], argv[3], n_threads);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
