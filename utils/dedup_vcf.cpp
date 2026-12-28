#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "htslib/vcf.h"
#include "../src/parallel_vcf.h"
#include "../src/vcf_utils.h"

struct evidence_t {
    float epr;
    bool imprecise;
};

struct epr_buffer_t {
    float* data = NULL;
    int capacity = 0;
    ~epr_buffer_t() { free(data); }
};

void dedup_vcf(const std::string& input_fname, const std::string& output_fname, const std::string& compare_fname, int n_threads) {
    std::ifstream compare(compare_fname);
    if (!compare) throw std::runtime_error("Failed to open " + compare_fname + ".");
    std::vector<std::pair<std::string, std::string> > pairs;
    std::unordered_set<std::string> needed_ids, removed_ids;
    std::string line, id1, id2;
    while (std::getline(compare, line)) {
        std::istringstream fields(line);
        if (!(fields >> id1 >> id2)) throw std::runtime_error("Expected two IDs in " + compare_fname + ".");
        if (id2 == "NONE" || id1 >= id2) continue;
        pairs.push_back({id1, id2});
        needed_ids.insert(id1);
        needed_ids.insert(id2);
    }
    if (compare.bad()) throw std::runtime_error("Failed to read " + compare_fname + ".");

    vcf_workers_t workers(n_threads);
    if (!pairs.empty()) {
        typedef std::vector<std::pair<std::string, evidence_t> > evidence_batch_t;
        std::unordered_map<std::string, evidence_t> evidence;
        vcf_reader_t in(input_fname, workers);
        in.read<evidence_batch_t>(
            [&needed_ids](bcf_hdr_t* hdr, bcf1_t* record, evidence_batch_t& batch) {
                bcf_unpack(record, BCF_UN_STR);
                std::string id = record->d.id;
                if (!needed_ids.count(id)) return;
                float epr = 0;
                if (bcf_get_fmt(hdr, record, "EPR") != NULL) {
                    epr_buffer_t eprs;
                    int count = bcf_get_format_float(hdr, record, "EPR", &eprs.data, &eprs.capacity);
                    if (count <= 0 || bcf_float_is_missing(eprs.data[0]) || bcf_float_is_vector_end(eprs.data[0])) throw std::runtime_error("Missing or invalid FORMAT/EPR for ID " + id + ".");
                    epr = eprs.data[0];
                }
                batch.push_back({id, {epr, bcf_get_info(hdr, record, "IMPRECISE") != NULL}});
            },
            [&evidence](evidence_batch_t& batch) {
                for (const auto& id_evidence : batch) evidence[id_evidence.first] = id_evidence.second;
            });
        for (const auto& pair : pairs) {
            for (const auto& id : {pair.first, pair.second}) {
                if (!evidence.count(id)) throw std::runtime_error("Pair ID " + id + " is absent from " + input_fname + ".");
            }
            const evidence_t& first = evidence.at(pair.first);
            const evidence_t& second = evidence.at(pair.second);
            if (first.imprecise != second.imprecise) removed_ids.insert(first.imprecise ? pair.first : pair.second);
            else if (first.epr < second.epr) removed_ids.insert(pair.first);
            else if (second.epr < first.epr) removed_ids.insert(pair.second);
        }
    }

    vcf_reader_t in(input_fname, workers);
    vcf_writer_t out(output_fname, in.hdr.get(), workers);
    in.read<vcf_lines_t>(
        [&removed_ids](bcf_hdr_t* hdr, bcf1_t* record, vcf_lines_t& lines) {
            bcf_unpack(record, BCF_UN_STR);
            if (removed_ids.count(record->d.id)) return;
            normalize_vcf_end(hdr, record);
            lines.add(hdr, record);
        },
        [&out](vcf_lines_t& lines) { out.write(lines); });
    out.close();
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) {
        std::cerr << "Usage: dedup_vcf <in.vcf.gz> <out.vcf.gz> <compare.txt> [threads]\n";
        return 1;
    }
    try {
        int n_threads = argc == 5 ? std::stoi(argv[4]) : 1;
        if (n_threads < 1) throw std::runtime_error("The number of threads must be positive.");
        dedup_vcf(argv[1], argv[2], argv[3], n_threads);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
