#pragma once

#include <algorithm>
#include <array>
#include <functional>
#include <string>
#include <string_view>
#include <utility>

#include <cassert>
#include <cctype>
#include <cstddef>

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