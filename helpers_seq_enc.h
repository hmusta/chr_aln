#pragma once

#include <algorithm>
#include <array>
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

// The character of each code, so that seq_ntext_table[alph_ext[e]] is e: the first one
// that has that code, which is the upper case one, and T before U. The inline functions
// below read these two while the tables are filled, before main(), and each of them is
// one function for all files. So these are one string for all files too, which is there
// before any of the tables is filled: as a string of each file, the one that a function
// reads can be that of a file that comes later
inline const std::string alph_ext = []() {
    std::string alph_ext(alph_size_ext, '\0');
    for (size_t i = 0; i < 256; ++i) {
        const unsigned char code = seq_ntext_table[i];
        if (code < alph_size_ext && !alph_ext[code])
            alph_ext[code] = i;
    }

    assert(std::ranges::find(alph_ext, '\0') == alph_ext.end());
    return alph_ext;
}();
inline const std::string alph = alph_ext.substr(0, alph_size);

// the probability of each nucleotide, in the order of alph
static constexpr std::array<long double, alph_size> alph_probs{ 0.25L, 0.25L, 0.25L, 0.25L };

// The nucleotides that each character stands for, in the order of alph: one for A, C,
// G, T and U, two to four for the other IUPAC characters, the same in lower case, and
// none for all other characters. Like alph_ext, this is one table for all files
inline const std::array<std::string, 256> n_sets = []() {
    std::array<std::string, 256> sets;
    const std::pair<unsigned char, std::string_view> iupac[] = {
        { 'A', "A" }, { 'C', "C" }, { 'G', "G" }, { 'T', "T" }, { 'U', "T" },
        { 'R', "AG" }, { 'Y', "CT" }, { 'S', "CG" }, { 'W', "AT" }, { 'K', "GT" }, { 'M', "AC" },
        { 'B', "CGT" }, { 'D', "AGT" }, { 'H', "ACT" }, { 'V', "ACG" }, { 'N', "ACGT" },
    };
    for (const auto &[c, set] : iupac) {
        sets[c] = set;
        sets[std::tolower(c)] = set;
    }

    return sets;
}();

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

static const std::array<long double, 256> n_l2probs = []() {
    std::array<long double, 256> l2probs;
    for (size_t i = 0; i < l2probs.size(); ++i) {
        l2probs[i] = std::log2(n_probs[i]);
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

inline void call_kmers(std::string_view str,
                       size_t k,
                       const std::function<void(kmer_t)> &callback) {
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

template <bool ext = true>
inline void call_successors(kmer_t prev_kmer,
                            const std::function<void(kmer_t, unsigned char, size_t)> &callback) {
    prev_kmer <<= bits_per_char;
    size_t max_e = ext ? alph_size_ext : alph_size;
    for (size_t e = 0; e < max_e; ++e) {
        kmer_t cur_kmer = prev_kmer + e;
        unsigned char c = alph_ext[e];
        callback(cur_kmer, c, e);
    }
}

template <bool ext = true>
inline void generate_kmers(size_t max_k,
                           const std::function<void(kmer_t, size_t, kmer_t, unsigned char, size_t, const std::vector<size_t>&)> &callback) {
    size_t max_e = ext ? alph_size_ext : alph_size;
    std::vector<std::tuple<kmer_t, size_t, unsigned char, size_t, std::vector<size_t>>> kmer_stack;
    kmer_stack.emplace_back(0, 0, alph[0], 0, std::vector<size_t>(max_e, 0));

    while (kmer_stack.size()) {
        auto [prev_kmer, prev_k, prev_c, prev_e, prev_counts] = kmer_stack.back();
        kmer_stack.pop_back();

        size_t cur_k = prev_k + 1;
        call_successors<ext>(prev_kmer, [&](kmer_t cur_kmer, unsigned char c, size_t e) {
            auto &cur_counts = std::get<4>(kmer_stack.emplace_back(
                cur_kmer, cur_k, c, e, prev_counts
            ));
            ++cur_counts[e];

            callback(prev_kmer, cur_k, cur_kmer, c, e, cur_counts);

            if (cur_k == max_k)
                kmer_stack.pop_back();
        });
    }
}

static constexpr size_t entropy_k = 3;
static constexpr long double alpha = 1;
static const std::vector<std::vector<std::pair<long double, bool>>> l2probs_kmer = []() {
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

inline void call_kmer_l2probs(std::string_view str,
                              size_t k,
                              const std::function<void(kmer_t, long double)> &callback) {
    assert(k < l2probs_kmer.size());

    kmer_t kmer = 0;
    kmer_t kmer_mask = 0;

    assert(kmer < l2probs_kmer[0].size());
    assert(l2probs_kmer[0][kmer].first == 0.0L);

    for (size_t i = 0; i < str.size(); ++i) {
        size_t cur_k = std::min(i + 1, k);
        if (cur_k < k)
            kmer_mask = ((kmer_mask + 1) << bits_per_char) - 1;

        kmer = shift_kmer(kmer, kmer_mask, str[i]);

        assert(kmer < l2probs_kmer[cur_k].size());
        callback(kmer, l2probs_kmer[cur_k][kmer].first);
    }
}

static const std::vector<std::vector<long double>> kernels_kmer = []() {
    std::vector<std::vector<long double>> kernels(entropy_k + 1);
    size_t nkmers = 1;
    for (size_t k = 0; k < kernels.size(); ++k) {
        kernels[k].resize(nkmers, 0.0L);
        nkmers <<= bits_per_char;
    }

    generate_kmers<true>(kernels.size(), [&](kmer_t prev_kmer, size_t cur_k, kmer_t cur_kmer, unsigned char, size_t e, const auto &) {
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
        long double entry = std::exp2((l2prob - prev_l2prob) * 2);
        assert(std::isfinite(entry));

        assert(std::isfinite(kernels[prev_k][prev_kmer]));
        kernels[prev_k][prev_kmer] += entry;
        assert(std::isfinite(kernels[prev_k][prev_kmer]));
    });

    #ifndef NDEBUG
    for (size_t k = 0; k < kernels.size(); ++k) {
        for (kmer_t kmer = 0; kmer < kernels[k].size(); ++kmer) {
            assert(kernels[k][kmer] >= 0.0);
            assert(kernels[k][kmer] <= 1.0);
            assert(!l2probs_kmer[k][kmer].second || kernels[k][kmer] * alph_size >= 1.0);
        }
    }
    #endif

    return kernels;
}();

static const std::vector<std::pair<long double, long double>> exp_entropy_kmer = []() {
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
        size_t cur_k = std::min(i + 1, k);
        if (cur_k < k)
            kmer_mask = ((kmer_mask + 1) << bits_per_char) - 1;

        kmer_t prev_kmer = kmer;
        kmer = shift_kmer(kmer, kmer_mask, str[i]);

        assert(prev_kmer < kernels_kmer[prev_k].size());
        long double l2kernel = std::log2(kernels_kmer[prev_k][prev_kmer]);
        assert(std::isfinite(l2kernel));
        callback(kmer, l2kernel);
        prev_k = cur_k;
    }
}