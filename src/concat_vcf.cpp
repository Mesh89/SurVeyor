#include <memory>
#include <string>
#include <vector>

#include "parallel_vcf.h"

void read_vcf(vcf_reader_t& reader, std::vector<std::unique_ptr<vcf_lines_t>>& batches) {
    reader.read<std::unique_ptr<vcf_lines_t>>(
        [](bcf_hdr_t* hdr, bcf1_t* record, std::unique_ptr<vcf_lines_t>& batch) {
            if (!batch) batch.reset(new vcf_lines_t());
            batch->add(hdr, record);
        },
        [&](std::unique_ptr<vcf_lines_t>& batch) { batches.push_back(std::move(batch)); });
}

int main(int argc, char* argv[]) {
    int n_threads = argc >= 5 ? std::max(1, std::stoi(argv[4])) : 1;
    vcf_workers_t workers(n_threads);
    vcf_reader_t reader1(argv[1], workers), reader2(argv[2], workers);
    std::vector<std::unique_ptr<vcf_lines_t>> batches;
    read_vcf(reader1, batches);
    read_vcf(reader2, batches);

    vcf_writer_t writer(argv[3], reader1.hdr.get(), workers);
    writer.write_sorted(batches);
    writer.close_and_index();
}
