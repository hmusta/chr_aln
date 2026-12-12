#pragma once

#include "helpers_alphabet.hpp"
#include "helpers_kmer.hpp"

#include <algorithm>
#include <array>
#include <functional>
#include <string_view>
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

// the bases before a base that its kernel is of: a longer context tells a long run of low
// complexity apart from random sequence better, and a shorter one a short run, with 5 and
// 7 the best for a run of 16 (scripts/context_locality.py). The tables below grow 16-fold
// with each base more, so 6 or more would not fit
static constexpr size_t entropy_k = 5;
// the pseudocount of the alphabet, with which the entropy per base of a random sequence
// over GC contents from 0% to 50% is the closest to that of Kmask, which is the Shannon
// entropy of the 3-mer spectrum of a 31-mer, each over its value at GC content 50%
// (scripts/plot_alpha_kmask.py)
static constexpr long double alpha = 0.884;
// The tables below are inline, so that there is one of each in a program, and not one for
// each file that has this header: they are made when it starts, and they are large
inline const std::vector<std::vector<std::pair<long double, bool>>> l2probs_kmer = []() {
    std::vector<std::vector<std::pair<long double, bool>>> l2probs(entropy_k + 2);
    size_t nkmers = 1;
    for (size_t k = 0; k < l2probs.size(); ++k) {
        l2probs[k].resize(nkmers, std::make_pair(std::log2(0.0L), false));
        nkmers <<= bits_per_char;
    }
    l2probs[0][0].first = 0.0L;
    l2probs[0][0].second = true;

    // the k-mers of nucleotides: a nucleotide after the ones before it
    long double total_denom = alpha;
    generate_kmers<false>(l2probs.size() - 1, [&](kmer_t prev_kmer, size_t cur_k, kmer_t cur_kmer, unsigned char c, size_t e, const auto &cur_counts) {
        assert(cur_k > 0);
        assert(e < alph_size);
        size_t prev_k = cur_k - 1;
        assert(prev_kmer < l2probs[prev_k].size());
        auto [prev_l2prob, prev_notext] = l2probs[prev_k][prev_kmer];
        assert(prev_notext);

        long double l2_num = std::log2(alpha * n_probs[c] + cur_counts[e] - 1);
        long double l2_denom = std::log2(total_denom + prev_k);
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
}();

inline const std::vector<std::vector<long double>> kernels_kmer = []() {
    std::vector<std::vector<long double>> kernels(entropy_k + 1);
    size_t nkmers = 1;
    for (size_t k = 0; k < kernels.size(); ++k) {
        kernels[k].resize(nkmers, 0.0L);
        nkmers <<= bits_per_char;
    }

    generate_kmers<true>(kernels.size(), [&](kmer_t prev_kmer, size_t cur_k, kmer_t cur_kmer, unsigned char c, size_t e, const auto &cur_counts) {
        if (e >= alph_size)
            return;

        assert(cur_k < l2probs_kmer.size());
        assert(cur_kmer < l2probs_kmer[cur_k].size());
        auto [l2prob, notext] = l2probs_kmer[cur_k][cur_kmer];

        assert(cur_k > 0);
        size_t prev_k = cur_k - 1;
        assert(prev_kmer < l2probs_kmer[cur_k - 1].size());
        auto [prev_l2prob, prev_notext] = l2probs_kmer[prev_k][prev_kmer];

        assert(prev_k < kernels.size());
        assert(prev_kmer < kernels[prev_k].size());

        // The probability of the nucleotide after the context. After nucleotides, it is
        // the one of l2probs_kmer, but not from the logarithms: those are off by a few
        // epsilons when alpha is not a power of 2, and then the kernel can be under its
        // least, 1 / alph_size. A context with other characters is the sum of the ones
        // that it stands for, which only the logarithms have
        long double prob = prev_notext
            ? (alpha * n_probs[c] + static_cast<long double>(cur_counts[e] - 1)) / (alpha + prev_k)
            : std::exp2(l2prob - prev_l2prob);
        long double entry = prob * prob;
        assert(std::isfinite(entry));

        assert(std::isfinite(kernels[prev_k][prev_kmer]));
        kernels[prev_k][prev_kmer] += entry;
        assert(std::isfinite(kernels[prev_k][prev_kmer]));
    });

    // The probabilities after a context add up to 1, so the sum of their squares, the
    // kernel, is at least 1 / alph_size, and with less the match penalty would be
    // negative (see b in ChainScoreModel). After nucleotides, the probabilities are
    // computed directly, and the kernel is never less. A context with other characters
    // has a mixture of the contexts that it stands for, from sums of their probabilities,
    // which only the logarithms have. When alpha is not a power of 2, these are off by a
    // few epsilons, so a kernel that is exactly 1 / alph_size, as after N or SW, can come
    // out that much less. It is put back up to 1 / alph_size, which only takes off the
    // rounding
    const long double least_kernel = 1.0L / alph_size;
    for (size_t k = 0; k < kernels.size(); ++k) {
        for (kmer_t kmer = 0; kmer < kernels[k].size(); ++kmer) {
            // a k-mer with a code that no character has is not a context
            if (!std::isfinite(l2probs_kmer[k][kmer].first))
                continue;

            assert(!l2probs_kmer[k][kmer].second || kernels[k][kmer] >= least_kernel);

            // more than rounding would be a mistake in the probabilities
            assert(kernels[k][kmer] >= least_kernel * (1.0L - 1e-12L));

            kernels[k][kmer] = std::max(kernels[k][kmer], least_kernel);
        }
    }

    #ifndef NDEBUG
    for (size_t k = 0; k < kernels.size(); ++k) {
        for (kmer_t kmer = 0; kmer < kernels[k].size(); ++kmer) {
            assert(kernels[k][kmer] >= 0.0);
            assert(kernels[k][kmer] <= 1.0);
        }
    }
    #endif

    return kernels;
}();

inline const std::vector<std::pair<long double, long double>> exp_entropy_kmer = []() {
    std::vector<std::pair<long double, long double>> exp_entropies;
    exp_entropies.reserve(entropy_k + 1);

    for (size_t k = 0; k < kernels_kmer.size(); ++k) {
        assert(k + 1 < l2probs_kmer.size());

        long double m_ent = 0;
        long double m_ent_total_prob = 0;

        long double x_ent = 0;
        long double x_ent_total_prob = 0;

        for (kmer_t a = 0; a < kernels_kmer[k].size(); ++a) {
            assert(a < l2probs_kmer[k].size());
            if (!l2probs_kmer[k][a].second)
                continue;

            long double k_a = kernels_kmer[k][a];
            long double l2denom_a = l2probs_kmer[k][a].first;
            long double prob_a = std::exp2(l2denom_a);
            long double entry_a = -std::log2(k_a) * prob_a;
            assert(k == 0 || std::isfinite(entry_a));
            m_ent += entry_a;
            m_ent_total_prob += prob_a;

            assert(k == 0 || std::isfinite(m_ent));
            assert(k == 0 || std::isfinite(m_ent_total_prob));

            for (kmer_t b = a + 1; b < kernels_kmer[k].size(); ++b) {
                assert(b < l2probs_kmer[k].size());
                if (!l2probs_kmer[k][b].second)
                    continue;

                long double num = 0;
                long double l2denom_b = l2probs_kmer[k][b].first;
                call_successors<false>(b, [&](kmer_t next_b, unsigned char, size_t e) {
                    kmer_t next_a = (a << bits_per_char) + e;

                    assert(next_a < l2probs_kmer[k + 1].size());
                    assert(next_b < l2probs_kmer[k + 1].size());
                    assert(l2probs_kmer[k + 1][next_a].second);
                    assert(l2probs_kmer[k + 1][next_b].second);

                    long double l2num_a_c = l2probs_kmer[k + 1][next_a].first;
                    long double l2num_b_c = l2probs_kmer[k + 1][next_b].first;

                    num += std::exp2(l2num_a_c + l2num_b_c);
                });

                long double l2prob_ab = l2denom_a + l2denom_b;
                long double prob_ab = std::exp2(l2prob_ab);
                long double entry_ab = (-std::log2(prob_ab - num) + l2prob_ab) * prob_ab;
                assert(std::isfinite(entry_ab));
                x_ent += entry_ab;
                x_ent_total_prob += prob_ab;

                assert(std::isfinite(x_ent));
                assert(std::isfinite(x_ent_total_prob));
            }
        }

        assert(m_ent_total_prob > 0);
        m_ent /= m_ent_total_prob;
        assert(std::isfinite(m_ent));

        assert(k == 0 || x_ent_total_prob > 0);
        x_ent /= x_ent_total_prob;
        assert(k == 0 || std::isfinite(x_ent));

        exp_entropies.emplace_back(m_ent, x_ent);
    }

    return exp_entropies;
}();

inline void call_kmer_l2kernels(std::string_view str,
                              size_t k,
                              const std::function<void(kmer_t, long double)> &callback) {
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