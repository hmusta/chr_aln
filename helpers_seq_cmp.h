#pragma once

#include "helpers_seq_enc.h"

#include <utility>

using SeqPair = std::pair<std::string_view, std::string_view>;

bool is_reverse_complement(std::string_view fw, std::string_view rc);

struct nuc_cmp_n_eq {
    bool operator()(unsigned char a, unsigned char b) const {
        assert(seq_ntext_table[a] < alph_size_ext);
        assert(seq_ntext_table[b] < alph_size_ext);
        return a == b || a == 'N' || b == 'N';
    }
};

template <typename T, typename U>
inline T get_mismatch_it(T q_begin, T q_end, U t_begin, U t_end) {
    auto it = q_begin;
    auto jt = t_begin;
    while (it != q_end && jt != t_end) {
        std::tie(it, jt) = std::mismatch(it, q_end, jt, t_end);
        bool found = false;
        while (it != q_end && jt != t_end && (*it == 'N' || *jt == 'N')) {
            found = true;
            ++it;
            ++jt;
        }

        if (!found)
            break;
    }

    return it;
}

inline int match_char(int v, int h, void* stringview_pair) {
    const auto& [q, t] = *reinterpret_cast<const SeqPair*>(stringview_pair);

    int qlen = q.size();
    int rlen = t.size();

    // Check boundaries
    if (v >= qlen || h >= rlen)
        return 0;

    assert(v < qlen && h < rlen);

    // Compare arrays
    return q[v] == t[h] || q[v] == 'N' || t[h] == 'N';
}

inline bool has_large_gap(std::string_view query,
                          std::string_view target,
                          size_t cutoff = 10000) {
    size_t n_count = 0;
    for (char c : query) {
        if (c == 'N') {
            ++n_count;
            if (n_count >= cutoff)
                break;
        }
    }

    if (n_count >= cutoff)
        return true;

    n_count = 0;
    for (char c : target) {
        if (c == 'N') {
            ++n_count;
            if (n_count >= cutoff)
                break;
        }
    }

    return n_count >= cutoff;
}