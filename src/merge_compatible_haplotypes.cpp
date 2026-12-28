#include <memory>
#include <unordered_map>
#include <unordered_set>

#include <htslib/sam.h>
#include <htslib/vcf.h>

#include "DynamicIntervalTree.h"
#include "parallel_vcf.h"
#include "types.h"
#include "vcf_utils.h"


int priority(sv_t* sv) {
	if (sv->source == "DE_NOVO_ASSEMBLY" || sv->source == "REFERENCE_GUIDED_ASSEMBLY") {
		if (sv->imprecise || sv->incomplete_ins_seq()) return 7;
		else return 1;
	} else if (sv->source == "2SR") return 2;
	else if (sv->source == "2SR-2SR") return 2;
	else if (sv->source == "HSR-SR" || sv->source == "SR-HSR") return 3;
	else if (sv->source == "2HSR") return 4;
	else if (sv->source == "2SR-DP" || sv->source == "DP-2SR") return 5;
	else if (sv->source == "1SR_LC" || sv->source == "1SR_RC") return 5;
	else if (sv->source == "1HSR_LC" || sv->source == "1HSR_RC") return 6;
	else if (sv->source == "DP-DP") return 7;
	else if (sv->source == "DP") return 7;
	else if (sv->source == "READ") return 8;
	else if (sv->source == "HP") return 9;
	throw std::runtime_error("Unknown source: " + sv->source);
}

bool has_junction_remap_ref_range(std::shared_ptr<sv_t> sv) {
	return sv->junction_remap_ref_beg != HTS_POS_MIN && sv->junction_remap_ref_end != HTS_POS_MIN;
}

bool junction_remap_ref_range_contains(std::shared_ptr<sv_t> outer, std::shared_ptr<sv_t> inner) {
	return has_junction_remap_ref_range(outer) && has_junction_remap_ref_range(inner) &&
		outer->chr == inner->chr &&
		outer->junction_remap_ref_beg <= inner->junction_remap_ref_beg &&
		inner->junction_remap_ref_end <= outer->junction_remap_ref_end;
}

bool sv_is_fully_contained_in_ref_range(std::shared_ptr<sv_t> sv, hts_pos_t ref_beg, hts_pos_t ref_end) {
	hts_pos_t sv_beg = std::min(sv->start, sv->end);
	hts_pos_t sv_end = std::max(sv->start, sv->end);
	if (sv_beg == sv_end) {
		return ref_beg <= sv_beg && sv_beg < ref_end;
	}
	return ref_beg <= sv_beg && sv_end <= ref_end;
}

bool snp_is_contained_in_ref_range(const snp_t& snp, hts_pos_t ref_beg, hts_pos_t ref_end) {
	return ref_beg <= snp.pos && snp.pos < ref_end;
}

bool junction_remap_ref_range_merge_condition(std::shared_ptr<sv_t> contained_sv, std::shared_ptr<sv_t> containing_sv) {
	if (!junction_remap_ref_range_contains(containing_sv, contained_sv)) return false;

	std::unordered_set<std::string> contained_variants;
	contained_variants.insert("SV:" + contained_sv->unique_key(false));
	for (const auto& aux_indel : contained_sv->aux_indels) {
		contained_variants.insert("SV:" + aux_indel->unique_key(false));
	}
	for (const auto& aux_snp : contained_sv->aux_snps) {
		contained_variants.insert(aux_snp.unique_key());
	}

	std::unordered_set<std::string> containing_variants_in_contained_range;
	if (sv_is_fully_contained_in_ref_range(containing_sv, contained_sv->junction_remap_ref_beg, contained_sv->junction_remap_ref_end)) {
		containing_variants_in_contained_range.insert("SV:" + containing_sv->unique_key(false));
	}
	for (const auto& aux_indel : containing_sv->aux_indels) {
		if (sv_is_fully_contained_in_ref_range(aux_indel, contained_sv->junction_remap_ref_beg, contained_sv->junction_remap_ref_end)) {
			containing_variants_in_contained_range.insert("SV:" + aux_indel->unique_key(false));
		}
	}
	for (const auto& aux_snp : containing_sv->aux_snps) {
		if (snp_is_contained_in_ref_range(aux_snp, contained_sv->junction_remap_ref_beg, contained_sv->junction_remap_ref_end)) {
			containing_variants_in_contained_range.insert(aux_snp.unique_key());
		}
	}

	return contained_variants == containing_variants_in_contained_range;
}

// Returns the SVs of one contig that are not represented by another SV, in output order.
std::vector<std::shared_ptr<sv_t>> merge_contig_svs(std::vector<std::shared_ptr<sv_t>> svs) {
	std::stable_sort(svs.begin(), svs.end(), [](const std::shared_ptr<sv_t>& a, const std::shared_ptr<sv_t>& b) {
		hts_pos_t a_jrr_len = a->junction_remap_ref_end - a->junction_remap_ref_beg;
		hts_pos_t b_jrr_len = b->junction_remap_ref_end - b->junction_remap_ref_beg;
		if (a_jrr_len != b_jrr_len) return a_jrr_len > b_jrr_len;
		return priority(a.get()) < priority(b.get());
	});

	DynamicIntervalTree<hts_pos_t, std::shared_ptr<sv_t>> svs_by_jrr;
	std::vector<std::shared_ptr<sv_t>> surviving_svs;
	std::unordered_map<std::string, std::shared_ptr<sv_t>> surviving_sv_keys;
	for (std::shared_ptr<sv_t> sv : svs) {
		std::shared_ptr<sv_t>& surviving_sv = surviving_sv_keys[sv->unique_key()];
		if (surviving_sv) { // already seen an identical SV, skip this one
			if (!surviving_sv->is_pass() && sv->is_pass()) {
				surviving_sv->sample_info.filters.swap(sv->sample_info.filters);
			}
			continue;
		}

		if (has_junction_remap_ref_range(sv) && sv->junction_remap_ref_end > sv->junction_remap_ref_beg) {
			bool skip = false;
			std::vector<std::shared_ptr<sv_t>> larger_overlapping_svs = svs_by_jrr.query(sv->junction_remap_ref_beg, sv->junction_remap_ref_end - 1);
			for (const auto& lo_sv : larger_overlapping_svs) {
				if (junction_remap_ref_range_merge_condition(sv, lo_sv)) {
					if (!lo_sv->is_pass() && sv->is_pass()) {
						lo_sv->sample_info.filters.swap(sv->sample_info.filters);
					}
					skip = true;
					break;
				}
			}
			if (skip) continue;

			svs_by_jrr.insert(sv->junction_remap_ref_beg, sv->junction_remap_ref_end - 1, sv);
		}
		surviving_svs.push_back(sv);
		surviving_sv = sv;
	}
	std::sort(surviving_svs.begin(), surviving_svs.end(), sv_output_order);
	return surviving_svs;
}

int main(int argc, char* argv[]) {

	std::string in_vcf_fname = argv[1];
	std::string out_vcf_fname = argv[2];
	std::string reference_fname = argv[3];
	int n_threads = argc >= 5 ? std::max(1, std::stoi(argv[4])) : 1;

	vcf_workers_t workers(n_threads);
	vcf_reader_t reader(in_vcf_fname, workers);
	typedef std::vector<std::pair<int, std::shared_ptr<sv_t>>> sv_batch_t;
	std::vector<std::vector<std::shared_ptr<sv_t>>> svs_by_contig;
	reader.read<sv_batch_t>(
		[&](bcf_hdr_t* hdr, bcf1_t* b, sv_batch_t& batch) {
			std::shared_ptr<sv_t> sv = bcf_to_sv(hdr, b);
			if (sv == nullptr) {
				throw std::runtime_error("Unexpected unsupported variant in internal VCF " + in_vcf_fname + ": " + std::string(b->d.id ? b->d.id : "<no-id>"));
			}
			batch.push_back({b->rid, sv});
		},
		[&](sv_batch_t& batch) {
			for (auto& rid_sv : batch) {
				if (rid_sv.first >= svs_by_contig.size()) svs_by_contig.resize(rid_sv.first+1);
				svs_by_contig[rid_sv.first].push_back(std::move(rid_sv.second));
			}
		});

	workers.run_blocks(svs_by_contig.size(), 1, [&](size_t rid, size_t) { svs_by_contig[rid] = merge_contig_svs(std::move(svs_by_contig[rid])); });
	std::vector<std::shared_ptr<sv_t>> surviving_svs;
	for (auto& contig_svs : svs_by_contig) {
		surviving_svs.insert(surviving_svs.end(), contig_svs.begin(), contig_svs.end());
		contig_svs.clear();
	}

	// output
	chr_seqs_map_t chr_seqs;
	chr_seqs.read_fasta_into_map(reference_fname, true, n_threads);
	bcf_hdr_t* hdr = reader.hdr.get();
	vcf_writer_t writer(out_vcf_fname, hdr, workers);
	writer.write_all(surviving_svs.size(), [&](size_t i, vcf_lines_t& lines) {
		sv_t* sv = surviving_svs[i].get();
		vcf_record_ptr_t b(bcf_init(), &bcf_destroy);
		sv2bcf(hdr, b.get(), sv, chr_seqs.get_seq(sv->chr), false);
		lines.add(hdr, b.get());
	});
	writer.close();
	exit_without_cleanup();
}
