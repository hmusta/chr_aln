#pragma once

#include "helpers_alphabet.hpp"
#include "helpers_kmer.hpp"

#include <algorithm>
#include <array>
#include <utility>
#include <vector>

#include <cassert>
#include <cmath>
#include <cstddef>

// the probability of each nucleotide, in the order of alph
static const std::array<long double, alph_size> alph_probs{ 0.25L, 0.25L, 0.25L, 0.25L };

// The probability of each character: the sum over the nucleotides that it stands for,
// which is nothing for a character that stands for none
inline const std::array<long double, 256> n_probs = []() {
    std::array<long double, 256> probs{};
    for (size_t i = 0; i < probs.size(); ++i) {
        for (unsigned char c : n_sets[i]) {
            assert(seq_ntext_table[c] < alph_size);
            probs[i] += alph_probs[seq_ntext_table[c]];
        }
    }

    return probs;
}();

// The probability of each k-mer of up to max_k characters, as its log2, and whether it is
// of nucleotides alone: l2probs[k][kmer]. A nucleotide after the ones before it has
// probability (pseudocount * its probability + how many of the ones before it it is) /
// (pseudocount + how many there are before it). A k-mer with a code that no character
// has has no probability, which is -infinity
inline std::vector<std::vector<std::pair<long double, bool>>> get_l2probs_kmer(size_t max_k,
                                                                               long double pseudocount) {
    std::vector<std::vector<std::pair<long double, bool>>> l2probs(max_k + 1);
    size_t nkmers = 1;
    for (size_t k = 0; k < l2probs.size(); ++k) {
        l2probs[k].resize(nkmers, std::make_pair(std::log2(0.0L), false));
        nkmers <<= bits_per_char;
    }
    l2probs[0][0].first = 0.0L;
    l2probs[0][0].second = true;

    // the k-mers of nucleotides: a nucleotide after the ones before it
    generate_kmers<false>(max_k, [&](kmer_t prev_kmer, size_t cur_k, kmer_t cur_kmer, unsigned char c, size_t e, const auto &cur_counts) {
        assert(cur_k > 0);
        assert(e < alph_size);
        size_t prev_k = cur_k - 1;
        assert(prev_kmer < l2probs[prev_k].size());
        auto [prev_l2prob, prev_notext] = l2probs[prev_k][prev_kmer];
        assert(prev_notext);

        long double l2_num = std::log2(pseudocount * n_probs[c] + cur_counts[e] - 1);
        long double l2_denom = std::log2(pseudocount + prev_k);
        long double prob_update = l2_num - l2_denom;
        assert(prob_update <= 0.0L);

        long double l2_prob = prev_l2prob + prob_update;
        assert(l2_prob <= 0.0L);

        assert(cur_kmer < l2probs[cur_k].size());

        // ensure that this slot hasn't been filled yet
        assert(l2probs[cur_k][cur_kmer].first == std::log2(0.0L));
        assert(!l2probs[cur_k][cur_kmer].second);

        l2probs[cur_k][cur_kmer].first = l2_prob;
        l2probs[cur_k][cur_kmer].second = true;
    });

    // A character that is not a nucleotide stands for each of the ones of its set, see
    // n_sets, so a k-mer with one has the sum over these of what the k-mer with that
    // nucleotide in its place has. That one has a lower number, so it is there already.
    // A k-mer with a code that no character has stays without a probability
    const kmer_t code_mask = (static_cast<kmer_t>(1) << bits_per_char) - 1;
    for (size_t k = 1; k < l2probs.size(); ++k) {
        for (kmer_t kmer = 0; kmer < l2probs[k].size(); ++kmer) {
            bool has_codes = true;
            size_t shift = bits_per_char * k;
            for (size_t i = 0; i < k; ++i) {
                const kmer_t e = (kmer >> (bits_per_char * i)) & code_mask;
                if (e >= alph_size_ext) {
                    has_codes = false;
                } else if (e >= alph_size) {
                    shift = bits_per_char * i;
                }
            }

            if (!has_codes || shift == bits_per_char * k)
                continue;

            assert(l2probs[k][kmer].first == std::log2(0.0L));
            assert(!l2probs[k][kmer].second);

            const kmer_t e = (kmer >> shift) & code_mask;
            long double prob = 0.0L;
            for (unsigned char c : n_sets[static_cast<unsigned char>(alph_ext[e])]) {
                assert(seq_ntext_table[c] < alph_size);
                const kmer_t part_kmer = kmer - ((e - seq_ntext_table[c]) << shift);
                assert(part_kmer < kmer);
                assert(std::isfinite(l2probs[k][part_kmer].first));
                prob += std::exp2(l2probs[k][part_kmer].first);
            }

            assert(prob > 0.0L);
            l2probs[k][kmer].first = std::min(std::log2(prob), 0.0L);
        }
    }

    return l2probs;
}
