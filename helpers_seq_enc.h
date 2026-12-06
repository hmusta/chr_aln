#pragma once

#include <algorithm>
#include <functional>
#include <numeric>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

#include <cassert>
#include <cctype>
#include <cmath>

using kmer_t = uint64_t;

static const unsigned char alph_size = 4;
static const unsigned char seq_ntext_table[256]
    = { 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,  0, 10,  1, 12, 15, 15,  2,
        13, 15, 15,  8, 15,  9, 14, 15, 15, 15,  6,  4,  3,  3, 11,  5, 15,  7, 15, 15, 15, 15, 15, 15,
        15,  0, 10,  1, 12, 15, 15,  2, 13, 15, 15,  8, 15,  9, 14, 15, 15, 15,  6,  4,  3,  3, 11,  5,
        15,  7, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15 };

static const unsigned char alph_size_ext = std::ranges::max(seq_ntext_table);
static const size_t bits_per_char = std::bit_width(alph_size_ext);

inline unsigned char sanitize_nuc(unsigned char c) {
    c = std::toupper(c);
    assert(seq_ntext_table[c] <= alph_size_ext);
    if (seq_ntext_table[c] >= alph_size_ext)
        c = 'N';

    assert(seq_ntext_table[c] < alph_size_ext);
    return c;
}

std::string reverse_complement(std::string_view fw);

// the character of each code, so that seq_ntext_table[alph_ext[e]] is e: the first one
// that has that code, which is the upper case one, and T before U
static const std::string alph_ext = []() {
    std::string alph_ext(alph_size_ext, '\0');
    for (size_t i = 0; i < 256; ++i) {
        const unsigned char code = seq_ntext_table[i];
        if (code < alph_size_ext && !alph_ext[code])
            alph_ext[code] = i;
    }

    assert(std::ranges::find(alph_ext, '\0') == alph_ext.end());
    return alph_ext;
}();
static const std::string alph = alph_ext.substr(0, alph_size);

static const long double n_probs[256]
    = { 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.25, 0.75, 0.25, 0.75, 0.00, 0.00, 0.25,
        0.75, 0.00, 0.00, 0.50, 0.00, 0.50, 1.00, 0.00, 0.00, 0.00, 0.50, 0.50, 0.25, 0.25, 0.75, 0.50, 0.00, 0.50, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.25, 0.75, 0.25, 0.75, 0.00, 0.00, 0.25, 0.75, 0.00, 0.00, 0.50, 0.00, 0.50, 1.00, 0.00, 0.00, 0.00, 0.50, 0.50, 0.25, 0.25, 0.75, 0.50,
        0.00, 0.50, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00,
        0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00 };

static const std::vector<long double> n_l2probs = []() {
    std::vector<long double> l2probs;
    l2probs.reserve(256);
    for (size_t i = 0; i < 256; ++i) {
        l2probs.emplace_back(std::log2(n_probs[i]));
    }
    return l2probs;
}();

inline kmer_t init_kmer(std::string_view kmer_str) {
    kmer_t kmer = 0;
    for (char c : kmer_str) {
        kmer <<= bits_per_char;
        kmer += seq_ntext_table[sanitize_nuc(c)];
    }
    return kmer;
}

inline kmer_t shift_kmer(kmer_t kmer, kmer_t kmer_mask, unsigned char c) {
    return ((kmer << bits_per_char) & kmer_mask) + seq_ntext_table[sanitize_nuc(c)];
}

inline void call_kmers(std::string_view str, size_t k, const std::function<void(kmer_t)> &callback) {
    if (str.size() < k)
        return;

    const kmer_t kmer_mask = (static_cast<kmer_t>(1) << (bits_per_char * k)) - 1;

    kmer_t kmer = init_kmer(str.substr(0, k));
    callback(kmer);
    for (char c : str.substr(k)) {
        kmer = shift_kmer(kmer, kmer_mask, c);
        callback(kmer);
    }
}

static constexpr size_t entropy_k = 3;
static constexpr long double alpha = 1;
static std::vector<std::vector<long double>> l2probs_kmer = []() {
    std::vector<std::vector<long double>> l2probs(entropy_k + 2);
    size_t nkmers = 1;
    for (size_t k = 0; k < l2probs.size(); ++k) {
        l2probs[k].resize(nkmers, std::log2(0.0L));
        nkmers <<= bits_per_char;
    }
    l2probs[0][0] = 0.0L;

    std::vector<std::tuple<kmer_t, size_t, std::vector<size_t>>> kmer_stack;
    kmer_stack.emplace_back(0, 0, std::vector<size_t>(alph_size_ext, 0));
    // long double total_denom = 0.0;
    // for (size_t e = 0; e < alph_size_ext; ++e) {
    //     unsigned char c = alph_ext[e];
    //     total_denom += alpha * n_probs[c];
    // }
    long double total_denom = alpha;

    while (kmer_stack.size()) {
        auto [prev_kmer, prev_k, prev_counts] = kmer_stack.back();
        kmer_stack.pop_back();
        assert(prev_k < l2probs.size());
        assert(prev_kmer < l2probs[prev_k].size());
        long double prev_l2prob = l2probs[prev_k][prev_kmer];

        size_t cur_k = prev_k + 1;
        assert(cur_k < l2probs.size());

        prev_kmer <<= bits_per_char;
        for (size_t e = 0; e < alph_size_ext; ++e) {
            kmer_t cur_kmer = prev_kmer + e;
            assert(cur_kmer < l2probs[cur_k].size());

            unsigned char c = alph_ext[e];
            long double l2_num = std::log2(alpha * n_probs[c] + prev_counts[e]);
            long double l2_denom = std::log2(total_denom + prev_k);
            long double prob_update = l2_num - l2_denom;

            assert(prob_update <= 0.0L);

            long double l2_prob = prev_l2prob + prob_update;
            assert(l2_prob <= 0.0L);

            assert(std::exp2(l2_prob) >= 0.0L);
            assert(std::exp2(l2_prob) <= 1.0L);

            assert(l2probs[cur_k][cur_kmer] == std::log2(0.0L));
            l2probs[cur_k][cur_kmer] = l2_prob;

            if (cur_k + 1 < l2probs.size()) {
                auto &cur_counts = std::get<2>(kmer_stack.emplace_back(
                    cur_kmer, cur_k, prev_counts
                ));
                ++cur_counts[e];
            }
        }
    }

    return l2probs;
}();

// static std::vector<long double> entropies_kmers = []() {
//     assert(std::exp2(std::log2(0.0L)) == 0.0L);

//     std::vector<long double> entropies;
//     entropies.reserve(l2probs_kmer.size());

//     for (const auto &l2probs : l2probs_kmer) {
//         long double entropy = 0.0L;
//         for (long double l2prob : l2probs) {
//             long double prob = std::exp2(l2prob);
//             if (prob > 0.0)
//                 entropy -= prob * l2prob;
//         }
//         entropies.emplace_back(entropy);
//     }

//     return entropies;
// }();

// static const long double x_approx = entropies_kmers[entropy_k + 1] - entropies_kmers[entropy_k];

// inline long double seq_entropy(long double len) {
//     return x_approx * len;
// }

// inline std::vector<size_t> get_kmer_spectrum(std::string_view str, size_t k) {
//     std::vector<size_t> kmer_spectrum(l2probs_kmer[k].size(), 0);
//     call_kmers(str, k, [&](kmer_t kmer) { ++kmer_spectrum[kmer]; });
//     return kmer_spectrum;
// }

inline void call_kmer_l2probs(std::string_view str,
                              size_t k,
                              const std::function<void(kmer_t, long double)> &callback) {
    assert(k < l2probs_kmer.size());
    call_kmers(str, k, [&](kmer_t kmer) {
        assert(kmer < l2probs_kmer[k].size());
        callback(kmer, l2probs_kmer[k][kmer]);
    });
}

// inline long double seq_l2prob(std::string_view seq) {
//     long double l2prob = 0.0L;
//     if (seq.size() < entropy_k + 1) {
//         l2prob = l2probs_kmer[seq.size()][init_kmer(seq)];
//     } else {
//         auto entropy_kp1_spectrum = get_kmer_spectrum(seq, entropy_k + 1);
//         auto entropy_k_spectrum = get_kmer_spectrum(seq.substr(1, seq.size() - 2), entropy_k);
//         long double l2prob_kp1 = 0.0L;
//         for (kmer_t kmer = 0; kmer < entropy_kp1_spectrum.size(); ++kmer) {
//             if (entropy_kp1_spectrum[kmer])
//                 l2prob_kp1 += l2probs_kmer[entropy_k + 1][kmer] * entropy_kp1_spectrum[kmer];
//         }
//         assert(l2prob_kp1 <= 0.0L);

//         long double l2prob_k = 0.0L;
//         for (kmer_t kmer = 0; kmer < entropy_k_spectrum.size(); ++kmer) {
//             if (entropy_k_spectrum[kmer])
//                 l2prob_k += l2probs_kmer[entropy_k][kmer] * entropy_k_spectrum[kmer];
//         }
//         assert(l2prob_k <= 0.0L);

//         l2prob = l2prob_kp1 - l2prob_k;
//     }

//     assert(l2prob <= 0.0L);

//     return l2prob;
// }