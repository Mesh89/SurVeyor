// Included once per SIMD backend inside its namespace to compile the same
// alignment loop with the backend's vector width and target instructions.
// One lane per read. Each reference column uses the same reference base in all
// lanes, with the original 89-letter quality matrix indexed by query position.
struct alignas(sizeof(vec)) score_batch_t {
    vec substitutions[5][max_length];
    int nquery;
    SURVEYOR_BATCH_TARGET score_batch_t(const request_t* requests, int count) : nquery(0) {
        const auto& table = quality_read_scoring_tables();
        for (int l = 0; l < count; ++l)
            nquery = std::max(nquery, int(requests[l].encoded->query.size()));
        for (int q = 0; q < nquery; ++q) {
            alignas(sizeof(vec)) int16_t column[5][lanes] = {};
            for (int l = 0; l < count; ++l) {
                const auto& seq = requests[l].encoded->query;
                if (q >= int(seq.size())) continue;
                int code = table.translation[static_cast<unsigned char>(seq[q])];
                for (int r = 0; r < 4; ++r)
                    column[r][l] = table.matrix[r * table.alphabet_size + code];
            }
            for (int r = 0; r < 5; ++r)
                substitutions[r][q] = load(column[r]);
        }
    }

    // Advance in reference order, updating a lane's winning coordinates only
    // on strict improvement. Reverse the winning prefixes to obtain starts
    // with the same tie order as SSW's reverse search.
    template <bool reverse> SURVEYOR_BATCH_TARGET void scan(const std::vector<uint8_t>& ref, int count, const endpoints_t& ends, endpoints_t& out) const {
        alignas(sizeof(vec)) vec h[max_length], deletion[max_length], qmask[max_length];
        const vec zero = splat(0), open = splat(60), extend = splat(10);
        vec best = zero, best_r = zero, best_q = zero;
        vec ref_limit = load(ends.ref);
        vec query_limit = load(ends.query);
        vec goal = load(ends.score);
        int nr = ref.size(), nq = nquery;
        if (reverse) {
            nr = 1 + *std::max_element(ends.ref, ends.ref + count);
            nq = 1 + *std::max_element(ends.query, ends.query + count);
        }
        for (int i = 0; i < nq; ++i) {
            h[i] = deletion[i] = zero;
            if (reverse) qmask[i] = greater(query_limit, splat(i - 1));
        }
        for (int j = 0; j < nr; ++j) {
            int r = reverse ? nr - 1 - j : j;
            const auto* profile = substitutions[ref[r]];
            vec col_score = zero, col_query = zero, diag = zero, insertion = zero;
            vec rmask = reverse ? greater(ref_limit, splat(r - 1)) : zero;
            for (int i = 0; i < nq; ++i) {
                int q = reverse ? nq - 1 - i : i;
                vec old = h[q], del = deletion[q];
                vec sub = profile[q];
                if (reverse) sub = bit_and(sub, bit_and(rmask, qmask[q]));
                vec value = maximum(add(diag, sub), maximum(del, insertion));
                vec improved = greater(value, col_score);
                col_query = select(col_query, splat(q), improved);
                col_score = maximum(col_score, value);
                h[q] = value;
                vec opened = subtract_gap(value, open);
                deletion[q] = maximum(opened, subtract_gap(del, extend));
                insertion = maximum(opened, subtract_gap(insertion, extend));
                diag = old;
            }
            vec better = greater(col_score, best);
            best_r = select(best_r, splat(r), better);
            best_q = select(best_q, col_query, better);
            best = maximum(best, col_score);
            if (reverse && all_equal(best, goal)) break;
        }
        store(out.score, best);
        store(out.ref, best_r);
        store(out.query, best_q);
    }
};

SURVEYOR_BATCH_TARGET inline void scan_group(const std::vector<uint8_t>& ref, const request_t* group,
                                             int count, endpoints_t& end, endpoints_t& begin) {
    score_batch_t batch(group, count);
    batch.scan<false>(ref, count, endpoints_t{}, end);
    batch.scan<true>(ref, count, end, begin);
}
