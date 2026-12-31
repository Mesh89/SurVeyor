#include <string>
#include <algorithm>
#include <iostream>
#include <vector>
#include <memory>

#include "htslib/vcf.h"
#include "../src/sam_utils.h"
#include "../src/sw_utils.h"
#include "../src/haplotype_normalization.h"
#include "../src/vcf_utils.h"
#include "../src/parallel_vcf.h"
#include "../libs/exact_cache.h"

chr_seqs_map_t chr_seqs;
int normalise_max_is = 1000;

hts_pos_t max_indel_size(const std::shared_ptr<sv_t>& sv) {
	hts_pos_t max_size = sv->svsize();
	for (const auto& aux_indel : sv->aux_indels) {
		max_size = std::max(max_size, aux_indel->svsize());
	}
	return max_size;
}

void canonicalize_aux(std::shared_ptr<sv_t> sv) {
	std::sort(sv->aux_snps.begin(), sv->aux_snps.end(),
		[](const snp_t& a, const snp_t& b) {
			return std::tie(a.pos, a.alt_base) < std::tie(b.pos, b.alt_base);
		});
	std::sort(sv->aux_indels.begin(), sv->aux_indels.end(),
		[](const std::shared_ptr<sv_t>& a, const std::shared_ptr<sv_t>& b) {
			return std::make_tuple(a->start, a->end, a->svtype(), a->ins_seq) <
				   std::make_tuple(b->start, b->end, b->svtype(), b->ins_seq);
		});
}

int main(int argc, char* argv[]) {

	std::string in_vcf_fname = argv[1];
	std::string out_vcf_fname = argv[2];
	std::string reference_fname = argv[3];

	int n_threads = 1;
	if (argc >= 5) {
		n_threads = std::max(1, std::stoi(argv[4]));
	}
	int min_indel_size = 0;
	if (argc >= 6) {
		min_indel_size = std::stoi(argv[5]);
	}
	if (argc >= 7) {
		normalise_max_is = std::stoi(argv[6]);
	}

	chr_seqs.read_fasta_into_map(reference_fname, true, n_threads);

	vcf_workers_t workers(n_threads);
	vcf_reader_t reader(in_vcf_fname, workers);

	std::vector<std::unique_ptr<vcf_lines_t>> normalised_batches;
	reader.read<std::unique_ptr<vcf_lines_t>>(
		[min_indel_size](bcf_hdr_t* hdr, bcf1_t* vcf_record, std::unique_ptr<vcf_lines_t>& normalised) {
			if (!normalised) {
				normalised.reset(new vcf_lines_t());
				surveyor_cache::start_block();
			}
			std::shared_ptr<sv_t> sv = bcf_to_sv(hdr, vcf_record);
			if (sv == nullptr) return;

			char* chr_seq = chr_seqs.get_seq(sv->chr);
			haplotype_normalization::normalization_context_t context(chr_seq, chr_seqs.get_len(sv->chr), normalise_max_is);
			sv = haplotype_normalization::normalize_haplotype(sv, context);
			if (sv == nullptr) return;
			if ((sv->svtype() == "DEL" || sv->svtype() == "INS") && max_indel_size(sv) < min_indel_size) return;

			// TODO: Handle left alignment moving variants outside JUNCTION_REMAP_REF_RANGE.
			haplotype_normalization::left_align_haplotype(sv, chr_seq);
			canonicalize_aux(sv);
			vcf_record_ptr_t vcf_record_norm(bcf_init(), &bcf_destroy);
			sv2bcf(hdr, vcf_record_norm.get(), sv.get(), chr_seq);
			copy_all_fmt(hdr, vcf_record, vcf_record_norm.get());
			normalised->add(hdr, vcf_record_norm.get());
		},
		[&](std::unique_ptr<vcf_lines_t>& normalised) { normalised_batches.push_back(std::move(normalised)); });

	vcf_writer_t writer(out_vcf_fname, reader.hdr.get(), workers);
	writer.write_sorted(normalised_batches);
	writer.close_and_index();
}
