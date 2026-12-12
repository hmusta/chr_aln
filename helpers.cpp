#include "helpers.hpp"

#include <array>
#include <numeric>
#include <optional>
#include <unordered_map>

#include <cctype>

const std::array<std::string, 4> ScoreModel::model_type_str {
        "Edit distance", "Gap linear", "Gap affine", "2-piece gap affine"
    };

static_assert((1llu << (sizeof(unsigned char) * 8)) == 256);
static std::array<unsigned char, 256> RC_MAP = []() {
    std::array<unsigned char, 256> rc_map;

    // by default, the identity map
    std::iota(rc_map.begin(), rc_map.end(), 0);

    rc_map['A'] = 'T';
    rc_map['a'] = 't';
    rc_map['T'] = 'A';
    rc_map['t'] = 'a';

    rc_map['G'] = 'C';
    rc_map['g'] = 'c';
    rc_map['C'] = 'G';
    rc_map['c'] = 'g';

    // A or G <-> T or C
    rc_map['R'] = 'Y';
    rc_map['r'] = 'y';
    rc_map['Y'] = 'R';
    rc_map['y'] = 'r';

    // G or T <-> C or A
    rc_map['K'] = 'M';
    rc_map['k'] = 'm';
    rc_map['M'] = 'K';
    rc_map['m'] = 'k';

    // C or G or T <-> G or C or A
    rc_map['B'] = 'V';
    rc_map['b'] = 'v';
    rc_map['V'] = 'B';
    rc_map['v'] = 'b';

    // A or G or T <-> T or C or A
    rc_map['D'] = 'H';
    rc_map['d'] = 'h';
    rc_map['H'] = 'D';
    rc_map['h'] = 'd';

    // all others should be the identity, but double-check the remaining characters
    assert(rc_map['N'] == 'N');
    assert(rc_map['n'] == 'n');

    // G or C <-> C or G
    assert(rc_map['S'] == 'S');
    assert(rc_map['s'] == 's');

    // A or T <-> T or A
    assert(rc_map['W'] == 'W');
    assert(rc_map['w'] == 'w');

    return rc_map;
}();

std::string reverse_complement(std::string_view fw) {
    assert(std::all_of(fw.begin(), fw.end(), [](unsigned char c) { return c == std::toupper(c); }));

    std::string rc;
    rc.reserve(fw.size());
    std::transform(fw.rbegin(), fw.rend(), std::back_inserter(rc),
                   [](unsigned char c) { return RC_MAP[c]; });
    return rc;
}

bool is_reverse_complement(std::string_view fw, std::string_view rc) {
    return std::equal(fw.rbegin(), fw.rend(), rc.begin(), rc.end(), [](unsigned char f, unsigned char r) {
        assert(f == std::toupper(f));
        assert(r == std::toupper(r));
        return f == RC_MAP[r];
    });
}

std::vector<Ranges> rc_ranges(const std::vector<Ranges>& mummer_ranges,
                              SOffset query_size) {
    std::vector<Ranges> rc_mummer_ranges = mummer_ranges;
    for (auto &mum : rc_mummer_ranges) {
        mum.reverse_complement(query_size);
    }

    return rc_mummer_ranges;
}

using L2Probs = std::vector<std::vector<std::pair<long double, bool>>>;

static std::vector<std::vector<long double>> get_kernels(const L2Probs &l2probs) {
    std::vector<std::vector<long double>> kernels(entropy_k + 1);
    size_t nkmers = 1;
    for (size_t k = 0; k < kernels.size(); ++k) {
        kernels[k].resize(nkmers, 0.0L);
        nkmers <<= bits_per_char;
    }

    generate_kmers<true>(kernels.size(), [&](kmer_t prev_kmer, size_t cur_k, kmer_t cur_kmer, unsigned char c, size_t e, const auto &cur_counts) {
        if (e >= alph_size)
            return;

        assert(cur_k < l2probs.size());
        assert(cur_kmer < l2probs[cur_k].size());
        auto [l2prob, notext] = l2probs[cur_k][cur_kmer];

        assert(cur_k > 0);
        size_t prev_k = cur_k - 1;
        assert(prev_kmer < l2probs[cur_k - 1].size());
        auto [prev_l2prob, prev_notext] = l2probs[prev_k][prev_kmer];

        assert(prev_k < kernels.size());
        assert(prev_kmer < kernels[prev_k].size());

        // The probability of the nucleotide after the context. After nucleotides, it is
        // the one of l2probs, but not from the logarithms: those are off by a few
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
            if (!std::isfinite(l2probs[k][kmer].first))
                continue;

            assert(!l2probs[k][kmer].second || kernels[k][kmer] >= least_kernel);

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
}

static std::vector<std::pair<long double, long double>> get_exp_entropies(
        const L2Probs &l2probs, const std::vector<std::vector<long double>> &kernels) {
    std::vector<std::pair<long double, long double>> exp_entropies;
    exp_entropies.reserve(entropy_k + 1);

    for (size_t k = 0; k < kernels.size(); ++k) {
        assert(k + 1 < l2probs.size());

        long double m_ent = 0;
        long double m_ent_total_prob = 0;

        long double x_ent = 0;
        long double x_ent_total_prob = 0;

        for (kmer_t a = 0; a < kernels[k].size(); ++a) {
            assert(a < l2probs[k].size());
            if (!l2probs[k][a].second)
                continue;

            long double k_a = kernels[k][a];
            long double l2denom_a = l2probs[k][a].first;
            long double prob_a = std::exp2(l2denom_a);
            long double entry_a = -std::log2(k_a) * prob_a;
            assert(k == 0 || std::isfinite(entry_a));
            m_ent += entry_a;
            m_ent_total_prob += prob_a;

            assert(k == 0 || std::isfinite(m_ent));
            assert(k == 0 || std::isfinite(m_ent_total_prob));

            for (kmer_t b = a + 1; b < kernels[k].size(); ++b) {
                assert(b < l2probs[k].size());
                if (!l2probs[k][b].second)
                    continue;

                long double num = 0;
                long double l2denom_b = l2probs[k][b].first;
                call_successors<false>(b, [&](kmer_t next_b, unsigned char, size_t e) {
                    kmer_t next_a = (a << bits_per_char) + e;

                    assert(next_a < l2probs[k + 1].size());
                    assert(next_b < l2probs[k + 1].size());
                    assert(l2probs[k + 1][next_a].second);
                    assert(l2probs[k + 1][next_b].second);

                    long double l2num_a_c = l2probs[k + 1][next_a].first;
                    long double l2num_b_c = l2probs[k + 1][next_b].first;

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
}

const KmerEntropies &get_kmer_entropies() {
    // the probabilities of the k-mers, which the expected entropies after a context of
    // entropy_k characters need one more character of
    static const KmerEntropies entropies = []() {
        const L2Probs l2probs = get_l2probs_kmer(entropy_k + 1, alpha);
        KmerEntropies made;
        made.kernels = get_kernels(l2probs);
        made.exp_entropies = get_exp_entropies(l2probs, made.kernels);
        return made;
    }();

    return entropies;
}
