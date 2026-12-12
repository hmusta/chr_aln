#pragma once

#include "helpers_seq_enc.h"

#include <iostream>
#include <limits>
#include <string>

struct SeqIndex {
    SeqIndex(const std::string &s, bool verbose = false) : seq(s) {
        if (verbose)
            std::cerr << "Indexing sequence of length " << seq.size() << std::endl;

        prefix_l2kernels.reserve(seq.size() + 1);
        prefix_l2kernels.emplace_back(0.0L);

        call_kmer_l2kernels(seq, entropy_k, [&](kmer_t, long double l2kernel) {
            l2kernel += prefix_l2kernels.back();
            assert(std::isfinite(l2kernel));
            prefix_l2kernels.emplace_back(l2kernel);
        });

        if (verbose)
            std::cerr << "Done indexing!" << std::endl;
    }

    static long double get_match_score() { return get_kmer_entropies().exp_entropies[entropy_k].first; }
    static long double get_mismatch_score() { return get_kmer_entropies().exp_entropies[entropy_k].second; }

    long double get_l2prob(size_t begin = 0,
                           size_t end = std::numeric_limits<size_t>::max()) const {
        if (end == std::numeric_limits<size_t>::max())
            end = seq.size();

        long double l2prob = prefix_l2kernels[end] - prefix_l2kernels[begin];
        assert(std::isfinite(l2prob));
        assert(l2prob <= 0.0L);
        return l2prob;
    }

    long double get_l2prob(std::string_view seq_w) const {
        assert(seq_w.data() >= seq.data());
        assert(seq_w.data() + seq_w.size() <= seq.data() + seq.size());
        size_t begin = seq_w.data() - seq.data();
        return get_l2prob(begin, begin + seq_w.size());
    }

    long double get_entropy() const { return -get_l2prob(); }
    long double get_entropy(std::string_view seq_w) const { return -get_l2prob(seq_w); }

    std::string_view seq;
    std::vector<long double> prefix_l2kernels;
};