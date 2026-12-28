#ifndef DE_NOVO_ASSEMBLY_H_
#define DE_NOVO_ASSEMBLY_H_

#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <mutex>
#include <htslib/sam.h>

#include "../libs/exact_cache.h"
#include "assembly_utils.h"
#include "sw_utils.h"
#include "ungapped_alignment.h"
#include "types.h"
#include "dc_remapper.h"
#include "hp_mismatch_rate_thresholds.h"
#include "read_correction.h"

std::mutex failed_assembly_mtx;

struct build_graph_cache_value_t {
	std::vector<int> out_edges_added;
	std::vector<std::vector<edge_t> > l_adj_added, l_adj_rev_added;
};

void build_graph(std::vector<std::string>& read_seqs, std::vector<int>& order, std::vector<int>& out_edges,
		std::vector<std::vector<edge_t> >& l_adj, std::vector<std::vector<edge_t> >& l_adj_rev,
		double max_seq_error, int min_overlap) {

	int n = read_seqs.size();
	surveyor_cache::key_builder_t key_builder;
	key_builder.add(max_seq_error);
	key_builder.add(min_overlap);
	uint64_t order_size = order.size();
	key_builder.add(order_size);
	for (int value : order) key_builder.add(value);
	uint64_t reads_size = read_seqs.size();
	key_builder.add(reads_size);
	for (const std::string& read_seq : read_seqs) key_builder.add_string(read_seq);
	std::string cache_key = key_builder.take();
	static thread_local surveyor_cache::exact_cache_t<build_graph_cache_value_t> cache("SURVEYOR_BUILD_GRAPH_CACHE_LIMIT", 256);
	const build_graph_cache_value_t* cached = cache.find(cache_key);
	if (cached) {
		for (int i = 0; i < n; i++) {
			out_edges[i] += cached->out_edges_added[i];
			l_adj[i].insert(l_adj[i].end(), cached->l_adj_added[i].begin(), cached->l_adj_added[i].end());
			l_adj_rev[i].insert(l_adj_rev[i].end(), cached->l_adj_rev_added[i].begin(), cached->l_adj_rev_added[i].end());
		}
		return;
	}

	build_graph_cache_value_t additions;
	additions.out_edges_added = out_edges;
	std::vector<size_t> l_adj_sizes(n), l_adj_rev_sizes(n);
	for (int i = 0; i < n; i++) {
		l_adj_sizes[i] = l_adj[i].size();
		l_adj_rev_sizes[i] = l_adj_rev[i].size();
	}

	for (int i = 0; i < n; i++) {
		for (int j = i+1; j < n; j++) {
			std::string& s1 = read_seqs[i];
			std::string& s2 = read_seqs[j];
			if (is_contained(s1, s2, max_seq_error)) continue;

			suffix_prefix_aln_t spa1 = aln_suffix_prefix(s1, s2, 1, -4, max_seq_error, min_overlap);
			suffix_prefix_aln_t spa2 = aln_suffix_prefix(s2, s1, 1, -4, max_seq_error, min_overlap);

			bool reverse = spa2.overlap && (!spa1.overlap || spa1.score < spa2.score);
			int from = reverse ? j : i, to = reverse ? i : j;
			const suffix_prefix_aln_t& spa = reverse ? spa2 : spa1;
			if (spa.overlap && order[from] <= order[to] && !reject_assembly_overlap(read_seqs[from], read_seqs[to], spa.overlap)) {
				add_assembly_edge(from, {to, spa.score, spa.overlap}, out_edges, l_adj, l_adj_rev);
			}
		}
	}

	additions.l_adj_added.resize(n);
	additions.l_adj_rev_added.resize(n);
	for (int i = 0; i < n; i++) {
		additions.out_edges_added[i] = out_edges[i] - additions.out_edges_added[i];
		additions.l_adj_added[i].assign(l_adj[i].begin() + l_adj_sizes[i], l_adj[i].end());
		additions.l_adj_rev_added[i].assign(l_adj_rev[i].begin() + l_adj_rev_sizes[i], l_adj_rev[i].end());
	}
	cache.store(std::move(cache_key), std::move(additions));
}

// Find strongly connected components with iterative Tarjan and leave singleton ids at -1.
std::vector<int> cycle_components(const std::vector<std::vector<edge_t> >& l_adj) {
	struct frame_t {
		int vertex;
		size_t next_edge;
	};
	int n = l_adj.size(), next_index = 0;
	std::vector<int> index(n, -1), low(n), components(n, -1), stack;
	std::vector<bool> on_stack(n);
	std::vector<frame_t> dfs;
	for (int root = 0; root < n; root++) {
		if (index[root] != -1) continue;
		dfs.push_back({root, 0});
		while (!dfs.empty()) {
			frame_t& frame = dfs.back();
			int v = frame.vertex;
			if (index[v] == -1) {
				index[v] = low[v] = next_index++;
				stack.push_back(v);
				on_stack[v] = true;
			}
			if (frame.next_edge < l_adj[v].size()) {
				int next = l_adj[v][frame.next_edge++].next;
				if (index[next] == -1) dfs.push_back({next, 0});
				else if (on_stack[next]) low[v] = std::min(low[v], index[next]);
				continue;
			}
			if (low[v] == index[v]) {
				int component = stack.back() == v ? -1 : v;
				int member;
				do {
					member = stack.back();
					stack.pop_back();
					on_stack[member] = false;
					components[member] = component;
				} while (member != v);
			}
			dfs.pop_back();
			if (!dfs.empty()) {
				int parent = dfs.back().vertex;
				low[parent] = std::min(low[parent], low[v]);
			}
		}
	}
	return components;
}

std::vector<assembly_consensus_t> assemble_contigs(const std::vector<assembly_consensus_t>& read_contigs, const std::vector<path_permission_t>& path_permissions,
		std::vector<int>& order, config_t& config, stats_t& stats) {

	std::vector<std::string> read_seqs;
	for (const assembly_consensus_t& contig : read_contigs) read_seqs.push_back(contig.seq);

	int n = read_seqs.size();
	std::vector<int> out_edges(n);
	std::vector<std::vector<edge_t> > l_adj(n), l_adj_rev(n);

	build_graph(read_seqs, order, out_edges, l_adj, l_adj_rev, config.max_seq_error, config.min_clip_len);
	// High-quality mismatches likely join different repeat copies or haplotypes; low-quality mismatches may be sequencing errors.
	remove_assembly_edges(out_edges, l_adj, l_adj_rev, [&read_contigs](int from, const edge_t& e) {
		return e.score != e.overlap && count_hq_mismatches(read_contigs[from], read_contigs[e.next], e.overlap, 20) > 0;
	});

	std::vector<int> rev_topological_order = find_rev_topological_order(n, out_edges, l_adj_rev);

	// Cycles indicate repeats. In order of decreasing reliability, prune short overlaps in cycles
	// and at branches, remove contradicted short overlaps, rebuild with exact overlaps only,
	// and remove the weakest edge in each component of a small cyclic core.
	// Keep the result of the last two stages only if its best path joins both sides of the insertion.
	if (rev_topological_order.size() < n) {
		// Preserve short overlaps that are the only link between reads outside cycles.
		auto prune_short_overlaps = [&]() {
			for (int min_overlap = config.min_clip_len+10; rev_topological_order.size() < n && min_overlap <= stats.read_len/2; min_overlap += 10) {
				std::vector<int> components = cycle_components(l_adj);
				std::vector<size_t> out_degree(n), in_degree(n);
				for (int i = 0; i < n; i++) {
					out_degree[i] = l_adj[i].size();
					in_degree[i] = l_adj_rev[i].size();
				}
				remove_assembly_edges(out_edges, l_adj, l_adj_rev, [&](int from, const edge_t& e) {
					bool inside_cycle = components[from] >= 0 && components[from] == components[e.next];
					return e.overlap < min_overlap && (inside_cycle || out_degree[from] > 1 || in_degree[e.next] > 1);
				});
				rev_topological_order = find_rev_topological_order(n, out_edges, l_adj_rev);
			}
		};
		prune_short_overlaps();

		// Short overlaps that disagree with reliable overlaps may link different repeat copies.
		// Keep the other short overlaps to preserve paths through thinly covered reads.
		if (rev_topological_order.size() == read_seqs.size()) {
			int min_reliable_overlap = config.min_clip_len+20;
			auto contradicted = [&](int from, const edge_t& e) {
				if (e.overlap >= min_reliable_overlap) return false;
				const std::string& left = read_seqs[from];
				const std::string& right = read_seqs[e.next];

				// Align the right read inside the alternative successor using the overlap difference.
				for (const edge_t& alt : l_adj[from]) {
					if (alt.next == e.next || alt.overlap < min_reliable_overlap) continue;
					const std::string& other = read_seqs[alt.next];
					int begin = alt.overlap-e.overlap;
					int len = std::min(int(other.length())-begin, int(right.length()));
					if (len > 0 && number_of_mismatches_fast(other.data()+begin, right.data(), len, len) > len*config.max_seq_error) return true;
				}

				// Align the end of the left read inside the alternative predecessor the same way.
				for (const edge_t& alt : l_adj_rev[e.next]) {
					if (alt.next == from || alt.overlap < min_reliable_overlap) continue;
					const std::string& other = read_seqs[alt.next];
					int end = int(other.length())-(alt.overlap-e.overlap);
					int len = std::min(end, int(left.length()));
					if (len > 0 && number_of_mismatches_fast(other.data()+end-len, left.data()+left.length()-len, len, len) > len*config.max_seq_error) return true;
				}
				return false;
			};

			// Check every overlap against the same graph before removing any of them.
			std::set<std::pair<int, int> > contradicted_edges;
			for (int from = 0; from < n; from++) {
				for (const edge_t& e : l_adj[from]) {
					if (contradicted(from, e)) contradicted_edges.emplace(from, e.next);
				}
			}
			remove_assembly_edges(out_edges, l_adj, l_adj_rev, [&](int from, const edge_t& e) {
				return contradicted_edges.count({from, e.next}) > 0;
			});
			rev_topological_order = find_rev_topological_order(n, out_edges, l_adj_rev);
		}

		// Stable reads can anchor the result after the exact-overlap retry.
		bool has_sides = std::any_of(order.begin(), order.end(), [](int read_order) { return read_order != 2; });
		bool deep = false;

		// Still cyclic: rebuild with exact overlaps only and prune again.
		if (rev_topological_order.size() < n) {
			deep = true;
			std::fill(out_edges.begin(), out_edges.end(), 0);
			for (int i = 0; i < n; i++) {
				l_adj[i].clear();
				l_adj_rev[i].clear();
			}
			build_graph(read_seqs, order, out_edges, l_adj, l_adj_rev, 0.0, config.min_clip_len);
			rev_topological_order = find_rev_topological_order(n, out_edges, l_adj_rev);
			prune_short_overlaps();
		}

		// For a small cyclic core, remove each component's weakest internal edge by score then overlap.
		if (rev_topological_order.size() < read_seqs.size() && has_sides) {
			const int MAX_CYCLIC_CORE = 10;
			struct cycle_edge_t {
				int from;
				edge_t edge;
			};
			std::vector<int> components = cycle_components(l_adj);
			const int cyclic_core = n-std::count(components.begin(), components.end(), -1);
			while (cyclic_core <= MAX_CYCLIC_CORE && rev_topological_order.size() < read_seqs.size()) {
				std::map<int, cycle_edge_t> weakest_edges;
				// Keep the first edge encountered when score and overlap tie.
				for (int from = 0; from < n; from++) {
					int component = components[from];
					if (component < 0) continue;
					for (const edge_t& e : l_adj[from]) {
						if (components[e.next] != component) continue;
						auto weakest = weakest_edges.find(component);
						if (weakest == weakest_edges.end() || std::tie(e.score, e.overlap) < std::tie(weakest->second.edge.score, weakest->second.edge.overlap)) {
							weakest_edges[component] = {from, e};
						}
					}
				}
				if (weakest_edges.empty()) break;
				remove_assembly_edges(out_edges, l_adj, l_adj_rev, [&](int from, const edge_t& e) {
					auto weakest = weakest_edges.find(components[from]);
					return weakest != weakest_edges.end() && weakest->second.from == from && weakest->second.edge.next == e.next;
				});
				rev_topological_order = find_rev_topological_order(n, out_edges, l_adj_rev);
				components = cycle_components(l_adj);
			}
		}

		// Path selection requires an acyclic graph.
		if (rev_topological_order.size() < n) {
			return {{"HAS_CYCLE", {}, {}}};
		}

		// After the exact rebuild, require any best path to join the two stable sides.
		if (deep && has_sides) {
			std::vector<bool> probe_used(n);
			assembly_path_t best = select_assembly_path(l_adj_rev, rev_topological_order, path_permissions, probe_used);
			if (!best.vertices.empty() && (order[best.vertices.front()] != 1 || order[best.vertices.back()] != 3)) {
				return {{"HAS_CYCLE", {}, {}}};
			}
		}
	}

	std::vector<const assembly_consensus_t*> graph_contigs;
	for (const assembly_consensus_t& contig : read_contigs) graph_contigs.push_back(&contig);
	std::vector<bool> used(n);
	return assemble_graph_paths(graph_contigs, l_adj_rev, rev_topological_order, path_permissions, used);
}

// A read as the de novo assembly uses it: after read correction, with the quality of each of its bases.
struct assembly_read_t {
	std::string seq;
	std::vector<uint8_t> quals;
};

namespace hsr_recruitment {

struct candidate_t {
	std::shared_ptr<bam1_t> read;
	std::string seq;
};

bool candidate_order(const candidate_t& a, const candidate_t& b) {
	if (a.read->core.pos != b.read->core.pos) return a.read->core.pos < b.read->core.pos;
	int cmp = strcmp(bam_get_qname(a.read), bam_get_qname(b.read));
	if (cmp != 0) return cmp < 0;
	return a.read->core.flag < b.read->core.flag;
}

// Keep the last k bases in two bits each. Ambiguous bases interrupt the run.
struct kmer_t {
	uint64_t bits = 0;
	int length = 0;

	bool push(char base, int k) {
		int b = base_to_index(base);
		if (b < 0) {
			length = 0;
			return false;
		}
		bits = ((bits << 2) | b) & ((1ULL << (2*k))-1);
		return ++length >= k;
	}
};

const int K = 31, ANCHOR = 17;
const uint64_t ANCHOR_MASK = (1ULL << (2*ANCHOR))-1;
typedef std::unordered_map<uint64_t, unsigned> continuations_t;

void index_graph(const std::vector<assembly_consensus_t>& graph, continuations_t& after, continuations_t& before) {
	for (const assembly_consensus_t& read : graph) {
		kmer_t window;
		for (int i = 0; i < read.seq.size(); i++) {
			if (!window.push(read.seq[i], ANCHOR+1)) continue;
			int last = base_to_index(read.seq[i]), first = base_to_index(read.seq[i-ANCHOR]);
			if (read.votes[i].quals[last] >= 20) after[window.bits >> 2] |= 1u << last;
			if (read.votes[i-ANCHOR].quals[first] >= 20) before[window.bits & ANCHOR_MASK] |= 1u << first;
		}
	}
}

bool divergent(const continuations_t& observed, uint64_t anchor, const candidate_t& candidate, int pos) {
	uint8_t qual = bam_get_qual(candidate.read)[pos];
	if (qual == 255 || qual < 20) return false;
	auto it = observed.find(anchor);
	return it != observed.end() && !(it->second & (1u << base_to_index(candidate.seq[pos])));
}

std::vector<bool> supported_branches(const std::vector<candidate_t>& candidates, const std::vector<assembly_consensus_t>& graph, const char* ref, hts_pos_t beg, hts_pos_t end) {
	continuations_t after, before;
	index_graph(graph, after, before);
	std::unordered_set<uint64_t> reference;
	kmer_t window;
	for (hts_pos_t i = beg; i < end; i++) {
		if (window.push(ref[i], K)) reference.insert(window.bits);
	}

	// Count distinct fragments before identical sequences collapse to one vertex.
	std::unordered_map<uint64_t, std::vector<int>> witnesses;
	std::vector<bool> supported(candidates.size(), false);
	for (int i = 0; i < candidates.size(); i++) {
		const candidate_t& candidate = candidates[i];
		kmer_t word;
		for (int j = 0; j < candidate.seq.size(); j++) {
			if (!word.push(candidate.seq[j], K) || reference.count(word.bits)) continue;
			if (!divergent(after, word.bits >> (2*(K-ANCHOR)), candidate, j-K+1+ANCHOR) && !divergent(before, word.bits & ANCHOR_MASK, candidate, j-ANCHOR)) continue;
			auto& reads = witnesses[word.bits];
			if (reads.empty() || reads.back() != i) reads.push_back(i);
		}
	}
	for (const auto& entry : witnesses) {
		const auto& reads = entry.second;
		for (int i : reads) {
			if (strcmp(bam_get_qname(candidates[reads.front()].read), bam_get_qname(candidates[i].read)) == 0) continue;
			for (int j : reads) supported[j] = true;
			break;
		}
	}
	return supported;
}

bool actual_mate(bam1_t* hsr, bam1_t* mate) {
	const int number = BAM_FREAD1 | BAM_FREAD2;
	int a = hsr->core.flag & number, b = mate->core.flag & number;
	return is_primary(mate) && !(mate->core.flag & (BAM_FDUP | BAM_FQCFAIL)) && mate->core.l_qseq > 0 &&
		((a == BAM_FREAD1 && b == BAM_FREAD2) || (a == BAM_FREAD2 && b == BAM_FREAD1)) &&
		hsr->core.mtid == mate->core.tid && hsr->core.mpos == mate->core.pos &&
		hsr->core.tid == mate->core.mtid && hsr->core.pos == mate->core.mpos &&
		strcmp(bam_get_qname(hsr), bam_get_qname(mate)) == 0;
}

struct recruit_t {
	assembly_consensus_t contig;
	path_permission_t permissions;
	int group;
};

recruit_t make_recruit(bam1_t* read, const std::string& oriented_seq, std::vector<uint8_t>& quals, bool reverse, int min_clip_len) {
	bool left = is_left_clipped(read, min_clip_len), right = is_right_clipped(read, min_clip_len);
	if (reverse) {
		std::reverse(quals.begin(), quals.end());
		std::swap(left, right);
	}
	return {make_read_contig(oriented_seq, quals.data()), {!left, !right}, left == right ? 2 : (right ? 1 : 3)};
}

typedef std::map<std::pair<int, hts_pos_t>, std::vector<bam1_t*>> mate_queries_t;

void fetch_mates(open_samFile_t* bam, const mate_queries_t& queries, std::unordered_set<std::string>& seen, std::vector<recruit_t>& recruits, int limit, const config_t& config, const hp_tail_quality_model_t& model, hp_tail_quality_table_t& cache) {
	size_t hsr_count = recruits.size();
	std::unique_ptr<bam1_t, decltype(&bam_destroy1)> record(bam_init1(), bam_destroy1);
	bam1_t* mate = record.get();
	for (auto next = queries.begin(); next != queries.end();) {
		int tid = next->first.first;
		hts_pos_t beg = next->first.second, end = beg+1;
		while (++next != queries.end() && next->first.first == tid && next->first.second-end <= 1000) end = next->first.second+1;
		std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_queryi(bam->idx, tid, beg, end), hts_itr_destroy);
		while (iter && sam_itr_next(bam->file, iter.get(), mate) >= 0) {
			auto it = queries.find({tid, mate->core.pos});
			if (it == queries.end() || mate->core.pos < beg) continue;
			for (bam1_t* hsr : it->second) {
				if (!actual_mate(hsr, mate) || has_sequencing_3prime_poly_g_clip(mate)) continue;
				std::string seq = get_sequence(mate), reverse = seq;
				rc(reverse);
				if (seq.find('N') != std::string::npos || seen.count(reverse) || !seen.insert(seq).second) continue;
				if (recruits.size()+1 >= limit) {
					recruits.resize(hsr_count);
					return;
				}
				auto quals = recalibrate_clip_read_qualities(mate, config, model, cache, &seq);
				bool flip = bam_is_rev(hsr) == bam_is_rev(mate);
				recruits.push_back(make_recruit(mate, flip ? reverse : seq, quals, flip, config.min_clip_len));
				break;
			}
		}
	}
}

void recruit_reads(std::vector<candidate_t>& candidates, const char* ref, hts_pos_t beg, hts_pos_t end, int max_depth, int limit, open_samFile_t* bam, const config_t& config, const hp_tail_quality_model_t& model, hp_tail_quality_table_t& cache,
		std::vector<assembly_consensus_t>& graph, std::vector<path_permission_t>& permissions, std::vector<int>& order) {
	if (candidates.size() < 2) return;
	std::stable_sort(candidates.begin(), candidates.end(), candidate_order);
	auto supported = supported_branches(candidates, graph, ref, beg, end);
	std::unordered_set<std::string> seen;
	for (const auto& read : graph) {
		seen.insert(read.seq);
		std::string reverse = read.seq;
		rc(reverse);
		seen.insert(reverse);
	}
	mate_queries_t queries;
	std::vector<recruit_t> recruits;
	for (int i = 0; i < candidates.size(); i++) {
		candidate_t& candidate = candidates[i];
		if (!supported[i] || !seen.insert(candidate.seq).second) continue;
		bam1_t* read = candidate.read.get();
		auto quals = recalibrate_clip_read_qualities(read, config, model, cache, &candidate.seq);
		recruits.push_back(make_recruit(read, candidate.seq, quals, false, config.min_clip_len));
		if (recruits.size() > max_depth || graph.size()+recruits.size() >= limit) return;
		if (read->core.mtid >= 0 && read->core.mpos >= 0) queries[{read->core.mtid, read->core.mpos}].push_back(read);
	}
	if (recruits.size() < 2) return;
	fetch_mates(bam, queries, seen, recruits, limit-graph.size(), config, model, cache);
	for (auto& recruit : recruits) {
		auto pos = std::upper_bound(order.begin(), order.end(), recruit.group);
		int index = pos-order.begin();
		graph.insert(graph.begin()+index, std::move(recruit.contig));
		permissions.insert(permissions.begin()+index, recruit.permissions);
		order.insert(pos, recruit.group);
	}
}

}

std::vector<std::string> assemble_sequences(std::string contig_name, const char* contig_seq, hts_pos_t contig_len, std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
		std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals, config_t& config, stats_t& stats, const hp_tail_quality_model_t& hp_tail_quality_model, open_samFile_t* flank_bam, std::vector<assembly_read_t>& assembly_reads) {
	assembly_reads.clear();

	const int TOO_MANY_READS = stats.get_max_depth(contig_name) * stats.max_is / stats.read_len;
	if (count_assembly_reads(r_cluster, l_cluster) >= TOO_MANY_READS) return {"TOO_MANY_READS"};

	enum observation_source_t { STABLE_READ, CACHED_MATE, SEMI_MAPPED_READ };
	struct observation_t {
		bam1_t* read;
		observation_source_t source;
		bool reverse;
	};
	struct input_t {
		std::string seq;
		path_permission_t permissions;
		observation_t observation;
	};
	std::vector<input_t> left_stable, unstable, right_stable;
	assembly_read_filter_t read_filter(r_cluster, l_cluster, true);
	if (r_cluster->clip_consensus) {
		for (std::shared_ptr<bam1_t> read : r_cluster->clip_consensus->clipped_reads) {
			if (!read_filter.add_read(read.get(), true)) continue;
			left_stable.push_back({get_sequence(read.get()), {true, false}, {read.get(), STABLE_READ, false}});
		}
	}
	for (std::shared_ptr<bam1_t> read : r_cluster->cluster->reads) {
		if (read_filter.add_read(read.get())) {
			left_stable.push_back({get_sequence(read.get()), {!is_left_clipped(read.get(), 1), true}, {read.get(), STABLE_READ, false}});
		}
		if (read_filter.add_mate(read.get())) {
			std::string mate_seq = get_mate_seq(read.get(), mateseqs);
			rc(mate_seq);
			unstable.push_back({mate_seq, {true, true}, {read.get(), CACHED_MATE, true}});
		}
	}
	for (std::shared_ptr<bam1_t> read : l_cluster->cluster->reads) {
		if (read_filter.add_read(read.get())) {
			right_stable.push_back({get_sequence(read.get()), {true, !is_right_clipped(read.get(), 1)}, {read.get(), STABLE_READ, false}});
		}
		if (read_filter.add_mate(read.get())) {
			unstable.push_back({get_mate_seq(read.get(), mateseqs), {true, true}, {read.get(), CACHED_MATE, false}});
		}
	}
	if (l_cluster->clip_consensus) {
		for (std::shared_ptr<bam1_t> read : l_cluster->clip_consensus->clipped_reads) {
			if (!read_filter.add_read(read.get(), true)) continue;
			right_stable.push_back({get_sequence(read.get()), {false, true}, {read.get(), STABLE_READ, false}});
		}
	}

	for (bam1_t* read : r_cluster->semi_mapped_mates) {
		if (!read_filter.add_read(read)) continue;
		bool reverse = is_samestr(read);
		std::string read_seq = get_sequence(read);
		if (reverse) rc(read_seq);
		left_stable.push_back({read_seq, {!(reverse ? is_right_clipped(read, 1) : is_left_clipped(read, 1)), true}, {read, STABLE_READ, reverse}});
	}
	for (bam1_t* read : l_cluster->semi_mapped_mates) {
		if (!read_filter.add_read(read)) continue;
		bool reverse = is_samestr(read);
		std::string read_seq = get_sequence(read);
		if (reverse) rc(read_seq);
		right_stable.push_back({read_seq, {true, !(reverse ? is_left_clipped(read, 1) : is_right_clipped(read, 1))}, {read, STABLE_READ, reverse}});
	}

	for (bam1_t* read : r_cluster->semi_mapped_reads) {
		if (!read_filter.add_read(read)) continue;
		std::string read_seq = get_sequence(read, true);
		rc(read_seq);
		unstable.push_back({read_seq, {!is_left_clipped(read, 1), !is_right_clipped(read, 1)}, {read, SEMI_MAPPED_READ, true}});
	}
	for (bam1_t* read : l_cluster->semi_mapped_reads) {
		if (!read_filter.add_read(read)) continue;
		std::string read_seq = get_sequence(read, true);
		unstable.push_back({read_seq, {!is_left_clipped(read, 1), !is_right_clipped(read, 1)}, {read, SEMI_MAPPED_READ, false}});
	}

	std::vector<assembly_consensus_t> read_contigs;
	std::vector<read_correction::correction_input_t> correction_inputs;
	std::vector<path_permission_t> path_permissions;
	std::vector<int> order;
	hp_tail_quality_table_t quality_cache;
	int group_order = 1;
	for (std::vector<input_t>* group : {&left_stable, &unstable, &right_stable}) {
		for (input_t& input : *group) {
			assembly_consensus_t contig{std::move(input.seq), {}};
			contig.votes.resize(contig.seq.length());
			observation_t& observation = input.observation;
			std::vector<uint8_t> quals;
			if (observation.source == STABLE_READ || observation.source == SEMI_MAPPED_READ) {
				quals = recalibrate_clip_read_qualities(observation.read, config, hp_tail_quality_model, quality_cache);
				if ((observation.source == STABLE_READ && observation.reverse) || (observation.source == SEMI_MAPPED_READ && bam_is_rev(observation.read) != observation.reverse)) std::reverse(quals.begin(), quals.end());
			} else {
				quals = decode_qualities(get_mate_qual(observation.read, matequals));
				if (observation.reverse) std::reverse(quals.begin(), quals.end());
				hts_pair_pos_t hp = longest_homopolymer(contig.seq.c_str(), contig.seq.length());
				int hp_len = hp.end-hp.beg;
				if (!quals.empty() && hp_len >= MIN_REF_HP_LEN) {
					std::vector<hp_read_observation_t> observations{{contig.seq, std::move(quals), int(hp.beg), observation.reverse, 0.0, int(contig.seq.length()-hp.end)}};
					recalibrate_hp_3p_tail_qualities(observations, hp_len, contig.seq[hp.beg], hp_tail_quality_model, quality_cache);
					quals = std::move(observations[0].quals);
				}
			}
			add_read_votes(contig, quals.empty() ? nullptr : quals.data());
			correction_inputs.push_back({contig.seq, quals, !quals.empty()});
			read_contigs.push_back(std::move(contig));
			path_permissions.push_back(input.permissions);
			order.push_back(group_order);
		}
		group_order++;
	}
	if (std::any_of(correction_inputs.begin(), correction_inputs.end(), [](const read_correction::correction_input_t& input) { return input.target; })) {
		std::size_t graph_input_count = correction_inputs.size();
		std::vector<hsr_recruitment::candidate_t> candidates;
		std::unordered_set<std::string> graph_sequences;
		for (const read_correction::correction_input_t& input : correction_inputs) graph_sequences.insert(input.seq);
		hts_pos_t beg = std::max(hts_pos_t(0), std::min(r_cluster->start, l_cluster->start)), end = std::max(r_cluster->end, l_cluster->end);
		hts_pos_t max_flank = stats.get_max_depth(contig_name) * (end-beg+stats.read_len) / stats.read_len, kept_flank = 0;
		int tid = bam_name2id(flank_bam->header, contig_name.c_str());
		hts_itr_t* flank_iter = sam_itr_queryi(flank_bam->idx, tid, beg, end);
		if (flank_iter) {
			bam1_t* flank_read = bam_init1();
			while (sam_itr_next(flank_bam->file, flank_iter, flank_read) >= 0) {
				if (flank_read->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FQCFAIL)) continue;
				std::string seq = get_sequence(flank_read);
				if (graph_sequences.count(seq)) continue;
				std::string reverse_seq = seq;
				rc(reverse_seq);
				if (graph_sequences.count(reverse_seq)) continue;
				if (!(flank_read->core.flag & BAM_FDUP) && seq.size() >= hsr_recruitment::K && seq.find('N') == std::string::npos && bam_aux_get(flank_read, "NM") && is_hidden_split_read(flank_read, config) && !has_sequencing_3prime_poly_g_clip(flank_read)) {
					candidates.push_back({std::shared_ptr<bam1_t>(bam_dup1(flank_read), bam_destroy1), seq});
				}
				correction_inputs.push_back({std::move(seq), get_qual(flank_read), false});
				if (++kept_flank > max_flank) {
					correction_inputs.resize(graph_input_count);
					candidates.clear();
					break;
				}
			}
			bam_destroy1(flank_read);
			sam_itr_destroy(flank_iter);
		}
		std::vector<read_correction::correction_flip_t> flips = read_correction::correct_reads(correction_inputs);
		for (const read_correction::correction_flip_t& flip : flips) {
			const read_correction::correction_input_t& in = correction_inputs[flip.input];
			int qual = in.quals.size() == in.seq.size() ? in.quals[flip.pos] : read_correction::DEFAULT_QUAL;
			read_contigs[flip.input].seq[flip.pos] = flip.new_base;
			read_contigs[flip.input].votes[flip.pos] = base_votes_t();
			read_contigs[flip.input].votes[flip.pos].add(flip.new_base, qual);
		}
		hsr_recruitment::recruit_reads(candidates, contig_seq, std::max<hts_pos_t>(0, beg-stats.read_len), std::min(contig_len, end+stats.read_len), stats.get_max_depth(contig_name), TOO_MANY_READS, flank_bam, config, hp_tail_quality_model, quality_cache, read_contigs, path_permissions, order);
	}
	for (const assembly_consensus_t& read : read_contigs) {
		assembly_read_t assembly_read{read.seq, std::vector<uint8_t>(read.seq.length(), 0)};
		for (int i = 0; i < read.seq.length(); i++) {
			int base = base_to_index(read.seq[i]);
			if (base >= 0) assembly_read.quals[i] = std::min(60, std::max(0, read.votes[i].quals[base]));
		}
		assembly_reads.push_back(std::move(assembly_read));
	}
	std::vector<assembly_consensus_t> contigs = assemble_contigs(read_contigs, path_permissions, order, config, stats);
	for (assembly_consensus_t& contig : contigs) {
		if (contig.seq == "HAS_CYCLE") continue;
		std::vector<base_votes_t> votes(contig.seq.length());
		for (const assembly_consensus_t& read : read_contigs) {
			int len = read.seq.length();
			ungapped_aln_t aln = best_ungapped_aln(read.seq.c_str(), len, contig.seq.c_str(), contig.seq.length(), len-std::min(len, 40));
			if (aln.mismatch_rate() > 0.1) continue;
			bool hq_mismatch = false;
			for (int i = aln.query_begin, j = aln.ref_begin; i < aln.query_end; i++, j++) {
				if (read.seq[i] == contig.seq[j]) continue;
				int read_base = base_to_index(read.seq[i]), contig_base = base_to_index(contig.seq[j]);
				if (read_base < 0 || contig_base < 0) continue;
				const base_votes_t& read_votes = read.votes[i];
				const base_votes_t& contig_votes = contig.votes[j];
				int read_qual = read_votes.quals[read_base];
				int contig_qual = contig_votes.diff_qual(contig_base);
				if (read_qual >= 20 && contig_qual >= 20) {
					hq_mismatch = true;
					break;
				}
			}
			if (hq_mismatch) continue;
			for (int i = aln.query_begin, j = aln.ref_begin; i < aln.query_end; i++, j++) votes[j].merge(read.votes[i]);
		}
		for (int i = 0; i < contig.seq.length(); i++) contig.seq[i] = votes[i].best_base(contig.seq[i], true);
		contig.votes = std::move(votes);
	}
	std::vector<std::string> assembled_sequences;
	for (assembly_consensus_t& contig : contigs) assembled_sequences.push_back(std::move(contig.seq));

	return assembled_sequences;
}

bool copies_opposite_reference_flank(const sv_t& sv, const std::string& left, const std::string& right, const char* ref, int ref_len) {
	if (sv.start != sv.end || sv.start < 0 || sv.start >= ref_len) return false;
	size_t sep = sv.ins_seq.find('-');
	if (sep == std::string::npos || sep == 0 || sep+1 == sv.ins_seq.length()) return false;

	// For X+L and R+Y, both tips must agree with L-R and leave nonempty X and Y.
	std::string L = sv.ins_seq.substr(0, sep), R = sv.ins_seq.substr(sep+1);
	if (L.find_first_not_of("ACGT") != std::string::npos || R.find_first_not_of("ACGT") != std::string::npos) return false;
	if (left.length() <= L.length() || right.length() <= R.length()) return false;
	size_t x_len = left.length()-L.length(), y_len = right.length()-R.length();
	if (left.compare(x_len, L.length(), L) != 0 || right.compare(0, R.length(), R) != 0) return false;

	size_t cut = sv.start+1;
	if (L.length() <= y_len && L.length() <= ref_len-cut && right.compare(R.length(), L.length(), L) == 0 && L.compare(0, L.length(), ref+cut, L.length()) == 0) return true;
	return R.length() <= x_len && R.length() <= cut && left.compare(x_len-R.length(), R.length(), R) == 0 && R.compare(0, R.length(), ref+cut-R.length(), R.length()) == 0;
}

// A gapped split forces the first contig to stop early. Check each contig on
// its own and require a direct overlap before concluding that the two
// apparent insertion ends can be explained by one continuous sequence.
bool continuous_assembly_overlap(const sv_t& sv, const std::string& left, const std::string& right,
        const char* ref, int ref_len, StripedSmithWaterman::Aligner& aligner) {
    // expand_aux_haplotypes emits each auxiliary indel as its own candidate.
    // Rejecting this parent here would lose those candidates before expansion.
    if (!sv.aux_indels.empty()) return false;
    size_t sep = sv.ins_seq.find('-');
    if (sv.start != sv.end || !sep || sep == std::string::npos || sep+1 >= sv.ins_seq.size() || ref_len <= 0) return false;
    size_t right_tip = sv.ins_seq.size()-sep-1;
    if (sep >= left.size() || right_tip >= right.size() ||
        left.compare(left.size()-sep, sep, sv.ins_seq, 0, sep) != 0 ||
        right.compare(0, right_tip, sv.ins_seq, sep+1, right_tip) != 0) return false;

    StripedSmithWaterman::Filter filter(false, false, 0, 0);
    filter.report_prefix_scores = true;
    auto reaches_end = [&](const std::string& seq, const char* reference) {
        StripedSmithWaterman::Alignment aln;
        if (!aligner.Align(seq.c_str(), reference, ref_len, filter, &aln, 0)) return false;
        const auto& scores = aln.prefix_scores;
        return scores.size() == seq.size() && scores.size() > 1 && scores.back() > *std::max_element(scores.begin(), scores.end()-1);
    };
    if (!reaches_end(left, ref)) return false;
    std::string reversed_ref(ref, ref_len);
    std::reverse(reversed_ref.begin(), reversed_ref.end());
    if (!reaches_end(std::string(right.rbegin(), right.rend()), reversed_ref.c_str())) return false;

    StripedSmithWaterman::Alignment overlap;
    StripedSmithWaterman::Filter full;
    if (!aligner.Align(left.c_str(), right.c_str(), right.size(), full, &overlap, 0)) return false;
    return overlap.query_end == int(left.size())-1 && overlap.ref_begin == 0 &&
           overlap.query_begin >= 0 && overlap.query_begin <= int(left.size()-sep) && overlap.ref_end+1 >= int(right_tip);
}

std::shared_ptr<sv_t> finalize_de_novo_insertion_from_junction(std::shared_ptr<sv_t> chosen_ins, const std::string& full_assembled_seq,
		std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
		std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals, config_t& config) {

	int sep = chosen_ins->ins_seq.find("-");
	if (sep != std::string::npos && (sep < config.min_clip_len || chosen_ins->ins_seq.length()-sep-1 < config.min_clip_len)) return NULL; // "-" is too close to the edge

	int assembled_reads_count = 0;
	// Reads already counted (through their mate, or as half-mapped reads), so that a clipped read is not counted twice.
	std::set<std::pair<std::string, bool> > counted_reads;
	auto count_clipped_reads = [&](std::shared_ptr<consensus_t> consensus) {
		if (!consensus) return;
		for (std::shared_ptr<bam1_t> read : consensus->clipped_reads) {
			if (!counted_reads.insert({bam_get_qname(read.get()), bool(read->core.flag & BAM_FREAD1)}).second) continue;
			std::string read_seq = get_sequence(read.get());
			ungapped_aln_t ungapped_aln = best_ungapped_aln(read_seq.c_str(), read_seq.length(),
				full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
			if (ungapped_aln.mismatch_rate() <= config.max_seq_error) assembled_reads_count++;
		}
	};

	StripedSmithWaterman::Filter filter;
	if (r_cluster->clip_consensus) {
		ungapped_aln_t ungapped_aln = best_ungapped_aln(r_cluster->clip_consensus->sequence.c_str(), r_cluster->clip_consensus->sequence.length(),
			full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
		if (ungapped_aln.mismatch_rate() <= config.max_seq_error) {
			chosen_ins->rc_consensus = r_cluster->clip_consensus;
		}
	}
	for (std::shared_ptr<bam1_t> read : r_cluster->cluster->reads) {
		std::string mate_seq = get_mate_seq(read.get(), mateseqs);
		std::string mate_qual = get_mate_qual(read.get(), matequals);
		rc(mate_seq);
		mate_qual = std::string(mate_qual.rbegin(), mate_qual.rend());
		StripedSmithWaterman::Alignment aln;
		ungapped_aln_t ungapped_aln = best_ungapped_aln(mate_seq.c_str(), mate_seq.length(),
			full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
		counted_reads.insert({bam_get_qname(read.get()), !(read->core.flag & BAM_FREAD1)});
		if (ungapped_aln.mismatch_rate() <= config.max_seq_error) {
			assembled_reads_count++;
		}
	}
	for (std::shared_ptr<bam1_t> read : l_cluster->cluster->reads) {
		std::string mate_seq = get_mate_seq(read.get(), mateseqs);
		std::string mate_qual = get_mate_qual(read.get(), matequals);
		StripedSmithWaterman::Alignment aln;
		ungapped_aln_t ungapped_aln = best_ungapped_aln(mate_seq.c_str(), mate_seq.length(),
			full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
		counted_reads.insert({bam_get_qname(read.get()), !(read->core.flag & BAM_FREAD1)});
		if (ungapped_aln.mismatch_rate() <= config.max_seq_error) {
			assembled_reads_count++;
		}
	}
	if (l_cluster->clip_consensus) {
		ungapped_aln_t ungapped_aln = best_ungapped_aln(l_cluster->clip_consensus->sequence.c_str(), l_cluster->clip_consensus->sequence.length(),
			full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
		if (ungapped_aln.mismatch_rate() <= config.max_seq_error) {
			chosen_ins->lc_consensus = l_cluster->clip_consensus;
		}
	}

	// start and end of inserted sequence within the full assembled sequence
	for (bam1_t* read : r_cluster->semi_mapped_reads) {
		std::string read_seq = get_sequence(read, true);
		rc(read_seq);
		ungapped_aln_t ungapped_aln = best_ungapped_aln(read_seq.c_str(), read_seq.length(),
			full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
		counted_reads.insert({bam_get_qname(read), bool(read->core.flag & BAM_FREAD1)});
		if (ungapped_aln.mismatch_rate() <= config.max_seq_error) {
			assembled_reads_count++;
		}
	}
	for (bam1_t* read : l_cluster->semi_mapped_reads) {
		std::string read_seq = get_sequence(read, true);
		ungapped_aln_t ungapped_aln = best_ungapped_aln(read_seq.c_str(), read_seq.length(),
			full_assembled_seq.c_str(), full_assembled_seq.length(), config.min_clip_len - 1);
		counted_reads.insert({bam_get_qname(read), bool(read->core.flag & BAM_FREAD1)});
		if (ungapped_aln.mismatch_rate() <= config.max_seq_error) {
			assembled_reads_count++;
		}
	}

	// A complete insertion is also supported by the reads clipped at its breakpoints; for an incomplete one they only show the breakpoints.
	if (sep == std::string::npos) {
		count_clipped_reads(r_cluster->clip_consensus);
		count_clipped_reads(l_cluster->clip_consensus);
	}

	chosen_ins->source = "DE_NOVO_ASSEMBLY";
	if (assembled_reads_count <= 2) {
		return NULL;
	}
	chosen_ins->mh_len = 0; // current value is just a temporary approximation, reset it. genotype will calculate it correctly
	return chosen_ins;
}

std::shared_ptr<sv_t> detect_de_novo_insertion_from_junction(std::string& contig_name, chr_seqs_map_t& contigs, const std::string& junction_seq,
		std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
		std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals,
		StripedSmithWaterman::Aligner& aligner_to_base, config_t& config, stats_t& stats) {

	int extend = 2*(junction_seq.length()-(junction_seq.find('-') != std::string::npos));
	int remap_region_start = std::max(0, int(std::min(r_cluster->end, l_cluster->start)-extend));
	int remap_region_end = std::min(int(std::max(r_cluster->end, l_cluster->start)+extend), int(contigs.get_len(contig_name))-1);
	std::vector<std::shared_ptr<sv_t>> svs = detect_svs_from_junction(contig_name, contigs.get_seq(contig_name), junction_seq, std::string(junction_seq.length(), 'I'), remap_region_start, remap_region_end, remap_region_start, remap_region_end, aligner_to_base, 0, 0, stats, config, junction_remap_mode_t::assembly, -1, 1000, nullptr, true);
	for (std::shared_ptr<sv_t> sv : svs) {
		if (sv->svtype() == "INS" && sv->svsize() >= config.min_assembled_ins_size) {
			return finalize_de_novo_insertion_from_junction(sv, junction_seq, r_cluster, l_cluster, mateseqs, matequals, config);
		}
	}
	return NULL;
}

std::shared_ptr<sv_t> detect_de_novo_insertion(std::string& contig_name, chr_seqs_map_t& contigs,
		std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
		std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals,
		std::ostream& assembly_failed_no_seq, std::ostream& assembly_failed_cycle_writer, std::ostream& assembly_failed_too_many_reads_writer,
		StripedSmithWaterman::Aligner& aligner_to_base, StripedSmithWaterman::Aligner& harsh_aligner,
		config_t& config, stats_t& stats, const hp_tail_quality_model_t& hp_tail_quality_model, open_samFile_t* flank_bam, std::string& junction_seq, std::vector<std::string>& selected_contigs, std::vector<assembly_read_t>& assembly_reads, bool* rejected_overlap = nullptr) {
    if (rejected_overlap) *rejected_overlap = false;

	junction_seq.clear(); // Set only when the selected insertion passes the support checks.
	selected_contigs.clear();
	char* contig_seq = contigs.get_seq(contig_name);
	int contig_len = contigs.get_len(contig_name);
	std::vector<std::string> assembled_sequences = assemble_sequences(contig_name, contig_seq, contig_len, r_cluster, l_cluster, mateseqs, matequals, config, stats, hp_tail_quality_model, flank_bam, assembly_reads);

	std::string ins_full_id = "NO_ID";
	if (assembled_sequences.empty()) {
		failed_assembly_mtx.lock();
		assembly_failed_no_seq << ins_full_id << " " << contig_name << " " << r_cluster->end << " + ";
		assembly_failed_no_seq << contig_name << " " << l_cluster->start << " - INS" << std::endl;
		failed_assembly_mtx.unlock();
		return NULL;
	} else if (assembled_sequences[0] == "HAS_CYCLE") {
		failed_assembly_mtx.lock();
		assembly_failed_cycle_writer << ins_full_id << " " << contig_name << " " << r_cluster->end << " + ";
		assembly_failed_cycle_writer << contig_name << " " << l_cluster->start << " - INS HAS_CYCLE" << std::endl;
		failed_assembly_mtx.unlock();
		return NULL;
	} else if (assembled_sequences[0] == "TOO_MANY_READS") {
		failed_assembly_mtx.lock();
		assembly_failed_too_many_reads_writer << ins_full_id << " " << contig_name << " " << r_cluster->end << " + ";
		assembly_failed_too_many_reads_writer << contig_name << " " << l_cluster->start << " - INS TOO_MANY_READS" << std::endl;
		failed_assembly_mtx.unlock();
		return NULL;
	}

	selected_contigs = assembled_sequences;

	// remap assembled sequences to find breakpoints
	std::string assembled_sequence = assembled_sequences[0];

	// divide the assembled sequence into two and remap them
	int extend = 2*assembled_sequence.length();
	int remap_region_start = std::min(r_cluster->end, l_cluster->start)-extend;
	remap_region_start = std::max(0, remap_region_start);
	int remap_region_end = std::max(r_cluster->end, l_cluster->start)+extend;
	remap_region_end = std::min(remap_region_end, contig_len-1);

	StripedSmithWaterman::Alignment aln;
	std::string full_assembled_seq;
	std::vector<std::shared_ptr<sv_t>> svs = detect_svs_from_junction(contig_name, contig_seq, assembled_sequence, std::string(assembled_sequence.length(), 'I'), remap_region_start, remap_region_end, 
		remap_region_start, remap_region_end, aligner_to_base, 0, 0, stats, config, junction_remap_mode_t::assembly, -1, 1000, nullptr, true);
	std::shared_ptr<sv_t> chosen_ins = NULL;
	for (std::shared_ptr<sv_t> sv : svs) {
		if (sv->svtype() == "INS" && sv->svsize() >= config.min_assembled_ins_size) {
			chosen_ins = sv;
			full_assembled_seq = assembled_sequence;
			break;
		}
	}
	if (chosen_ins == NULL) {
		if (assembled_sequences.size() == 1) return NULL;

		for (int order = 0; order < 2 && chosen_ins == NULL; order++) {
			const std::string& left = assembled_sequences[order];
			const std::string& right = assembled_sequences[1-order];
			int overlap = std::min(left.length(), right.length());
			for (; overlap >= 30; overlap--) {
				if (left.compare(left.length()-overlap, overlap, right, 0, overlap) == 0) break;
			}
			if (overlap < 30) continue;

			std::string merged = left + right.substr(overlap);
			extend = 2*merged.length();
			remap_region_start = std::min(r_cluster->end, l_cluster->start)-extend;
			remap_region_start = std::max(0, remap_region_start);
			remap_region_end = std::max(r_cluster->end, l_cluster->start)+extend;
			remap_region_end = std::min(remap_region_end, contig_len-1);
			std::vector<std::shared_ptr<sv_t>> svs = detect_svs_from_junction(contig_name, contig_seq, merged, std::string(merged.length(), 'I'), remap_region_start, remap_region_end, remap_region_start, remap_region_end, aligner_to_base, 0, 0, stats, config, junction_remap_mode_t::assembly, -1, 1000, nullptr, true);
			for (std::shared_ptr<sv_t> sv : svs) {
				if (sv->svtype() == "INS" && sv->svsize() >= config.min_assembled_ins_size) {
					chosen_ins = sv;
					full_assembled_seq = merged;
					break;
				}
			}
		}
	}

	if (chosen_ins == NULL) { // cannot identify an SV insertion, check if it is an incomplete assembly
		extend = 2*(assembled_sequence.length() + assembled_sequences[1].length());
		remap_region_start = std::min(r_cluster->end, l_cluster->start)-extend;
		if (remap_region_start < 0) remap_region_start = 0;
		remap_region_end = std::max(r_cluster->end, l_cluster->start)+extend;
		if (remap_region_end >= contig_len) remap_region_end = contig_len-1;

		std::vector<std::shared_ptr<sv_t>> svs1 = detect_svs_from_junction(contig_name, contig_seq, assembled_sequence + "-" + assembled_sequences[1], std::string(assembled_sequence.length() + 1 + assembled_sequences[1].length(), 'I'),
			remap_region_start, remap_region_end, remap_region_start, remap_region_end, aligner_to_base, 0, 0, stats, config, junction_remap_mode_t::assembly);
		std::vector<std::shared_ptr<sv_t>> svs2 = detect_svs_from_junction(contig_name, contig_seq, assembled_sequences[1] + "-" + assembled_sequence, std::string(assembled_sequences[1].length() + 1 + assembled_sequence.length(), 'I'),
			remap_region_start, remap_region_end, remap_region_start, remap_region_end, aligner_to_base, 0, 0, stats, config, junction_remap_mode_t::assembly);
		bool sv1_is_ins = !svs1.empty() && svs1[0]->svtype() == "INS" && svs1[0]->svsize() >= config.min_assembled_ins_size;
		bool sv2_is_ins = !svs2.empty() && svs2[0]->svtype() == "INS" && svs2[0]->svsize() >= config.min_assembled_ins_size;
        auto reject_overlap = [&](const sv_t& sv, const std::string& left, const std::string& right) {
            bool copied = copies_opposite_reference_flank(sv, left, right, contig_seq, contig_len);
            if (!copied && !continuous_assembly_overlap(sv, left, right, contig_seq+remap_region_start,
                    remap_region_end-remap_region_start, aligner_to_base)) return false;
            if (rejected_overlap) *rejected_overlap = true;
            return true;
        };
        if (sv1_is_ins && reject_overlap(*svs1[0], assembled_sequence, assembled_sequences[1])) sv1_is_ins = false;
        if (sv2_is_ins && reject_overlap(*svs2[0], assembled_sequences[1], assembled_sequence)) sv2_is_ins = false;
		if (sv1_is_ins && !sv2_is_ins) {
			chosen_ins = svs1[0];
		} else if (!sv1_is_ins && sv2_is_ins) {
			chosen_ins = svs2[0];
		} else if (sv1_is_ins && sv2_is_ins) {
			int sv1_score = svs1[0]->left_anchor_aln->best_score + svs1[0]->right_anchor_aln->best_score;
			int sv2_score = svs2[0]->left_anchor_aln->best_score + svs2[0]->right_anchor_aln->best_score;
			if (sv1_score >= sv2_score) chosen_ins = svs1[0];
			else chosen_ins = svs2[0];
		}

		if (!svs1.empty() && chosen_ins == svs1[0]) full_assembled_seq = assembled_sequence + "-" + assembled_sequences[1];
		else if (!svs2.empty() && chosen_ins == svs2[0]) full_assembled_seq = assembled_sequences[1] + "-" + assembled_sequence;
	}

	if (chosen_ins == NULL) {
		extend = 2*assembled_sequences[1].length();
		remap_region_start = std::min(r_cluster->end, l_cluster->start)-extend;
		remap_region_start = std::max(0, remap_region_start);
		remap_region_end = std::max(r_cluster->end, l_cluster->start)+extend;
		remap_region_end = std::min(remap_region_end, contig_len-1);
		std::vector<std::shared_ptr<sv_t>> svs = detect_svs_from_junction(contig_name, contig_seq, assembled_sequences[1], std::string(assembled_sequences[1].length(), 'I'), remap_region_start, remap_region_end, remap_region_start, remap_region_end, aligner_to_base, 0, 0, stats, config, junction_remap_mode_t::assembly, -1, 1000, nullptr, true);
		for (std::shared_ptr<sv_t> sv : svs) {
			if (sv->svtype() == "INS" && sv->svsize() >= config.min_assembled_ins_size) {
				chosen_ins = sv;
				full_assembled_seq = assembled_sequences[1];
				break;
			}
		}
	}

	if (chosen_ins != NULL) chosen_ins = finalize_de_novo_insertion_from_junction(chosen_ins, full_assembled_seq, r_cluster, l_cluster, mateseqs, matequals, config);
	if (chosen_ins == NULL && assembled_sequences.size() > 8) {
		std::shared_ptr<sv_t> third_ins = detect_de_novo_insertion_from_junction(contig_name, contigs, assembled_sequences[2], r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, config, stats);
		if (third_ins != NULL && !third_ins->incomplete_ins_seq()) {
			bool valid_anchors = true;
			for (const auto& anchor : {third_ins->left_anchor_aln, third_ins->right_anchor_aln}) {
				if (!anchor || anchor->best_score < 50 || anchor->seq_len < 50 || anchor->end-anchor->start+1 < 50) valid_anchors = false;
			}
			if (valid_anchors) {
				chosen_ins = third_ins;
				full_assembled_seq = assembled_sequences[2];
			}
		}
	}
	if (chosen_ins) junction_seq = full_assembled_seq;
	return chosen_ins;
}

#endif /* DE_NOVO_ASSEMBLY_H_ */
