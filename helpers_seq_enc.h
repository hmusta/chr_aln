#pragma once

#include "helpers_alphabet.hpp"
#include "helpers_kmer.hpp"
#include "helpers_kmer_prob.h"

#include <algorithm>
#include <array>
#include <functional>
#include <string_view>
#include <utility>
#include <vector>

#include <cassert>
#include <cmath>
#include <cstddef>

// the bases before a base that its kernel is of: a longer context tells a long run of low
// complexity apart from random sequence better, and a shorter one a short run, with 5 and
// 7 the best for a run of 16 (scripts/context_locality.py). The tables of the kernels
// (get_kmer_entropies) grow 16-fold with each base more, so 6 or more would not fit
static constexpr size_t entropy_k = 5;
// the pseudocount of the alphabet, with which the entropy per base of a random sequence
// over GC contents from 0% to 50% is the closest to that of Kmask, which is the Shannon
// entropy of the 3-mer spectrum of a 31-mer, each over its value at GC content 50%
// (scripts/plot_alpha_kmask.py)
static constexpr long double alpha = 0.884;

// The kernel of each context of up to entropy_k characters, kernels[k][kmer]: the
// probability that two nucleotides drawn after it are the same one. And for each k up to
// entropy_k, the expected -log2 of the kernel of the context of k characters before a
// match, and that of a mismatch, as exp_entropies[k]. These are made the first time that
// they are needed, from the probabilities of the k-mers (get_l2probs_kmer), which are only
// kept while they are made, as they are large (helpers.cpp)
struct KmerEntropies {
    std::vector<std::vector<long double>> kernels;
    std::vector<std::pair<long double, long double>> exp_entropies;
};

const KmerEntropies &get_kmer_entropies();

inline void call_kmer_l2kernels(std::string_view str,
                              size_t k,
                              const std::function<void(kmer_t, long double)> &callback) {
    const auto &kernels_kmer = get_kmer_entropies().kernels;
    assert(k < kernels_kmer.size());

    kmer_t kmer = 0;
    kmer_t kmer_mask = 0;
    size_t prev_k = 0;

    for (size_t i = 0; i < str.size(); ++i) {
        kmer_t prev_kmer = kmer;
        assert(prev_kmer < kernels_kmer[prev_k].size());
        long double l2kernel = std::log2(kernels_kmer[prev_k][prev_kmer]);
        assert(std::isfinite(l2kernel));

        // the k-mer gets longer until it has k bases
        if (i < k) {
            kmer_mask = ((kmer_mask + 1) << bits_per_char) - 1;
            prev_k = i + 1;
        }

        kmer = shift_kmer(prev_kmer, kmer_mask, str[i]);

        callback(kmer, l2kernel);
    }
}