#pragma once

#include "helpers_alphabet.hpp"

#include <bit>
#include <functional>
#include <string_view>
#include <tuple>
#include <vector>

#include <cstddef>
#include <cstdint>

using kmer_t = uint64_t;
static const size_t bits_per_char = std::bit_width(alph_size_ext);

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

template <bool ext = false>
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

template <bool ext = false>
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