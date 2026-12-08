#pragma once

#include "helpers_seq_enc.h"

#include <limits>

struct SeqIndex {
    SeqIndex(const std::string &s, bool verbose = false) : seq(s) {
        if (verbose)
            std::cerr << "Indexing sequence of length " << seq.size() << std::endl;

        prefix_l2probs_kp1.reserve(seq.size() + 1);
        prefix_l2probs_k.reserve(seq.size() + 1);

        prefix_l2probs_kp1.emplace_back(0.0L);
        prefix_l2probs_k.emplace_back(0.0L);

        call_kmer_l2probs(seq, entropy_k + 1, [&](kmer_t, long double l2prob) {
            l2prob += prefix_l2probs_kp1.back();
            assert(!std::isnan(l2prob));
            assert(!std::isnan(-l2prob));
            assert(std::isfinite(l2prob));
            prefix_l2probs_kp1.emplace_back(l2prob);
        });

        call_kmer_l2probs(seq, entropy_k, [&](kmer_t, long double l2prob) {
            l2prob += prefix_l2probs_k.back();
            assert(!std::isnan(l2prob));
            assert(!std::isnan(-l2prob));
            assert(std::isfinite(l2prob));
            prefix_l2probs_k.emplace_back(l2prob);
        });

        if (verbose)
            std::cerr << "Done indexing!" << std::endl;
    }

    static long double get_match_score() { return -l2probs_kmer[1][init_kmer("A")]; }

    long double get_l2prob(size_t begin = 0,
                           size_t end = std::numeric_limits<size_t>::max()) const {
        if (end == std::numeric_limits<size_t>::max())
            end = seq.size();

        long double kp1_prob = prefix_l2probs_kp1[end] - prefix_l2probs_kp1[begin];
        long double k_prob = prefix_l2probs_k[end - 1] - prefix_l2probs_k[begin];

        return kp1_prob - k_prob;

        // size_t len = end - begin;
        // if (len < entropy_k + 1) {
        //     std::string_view seq_w(seq.data() + begin, len);
        //     long double l2prob = l2probs_kmer[seq_w.size()][init_kmer(seq_w)];
        //     assert(!std::isnan(l2prob));
        //     assert(!std::isnan(-l2prob));
        //     return l2prob;
        // }

        // size_t end_kp1 = end - (entropy_k + 1) + 1;
        // size_t end_k = end - entropy_k + 1;

        // assert(end_kp1 >= begin);
        // assert(end_k > 0);
        // assert(end_k - 1 >= begin + 1);

        // assert(end_kp1 < prefix_l2probs_kp1.size());
        // assert(begin < prefix_l2probs_kp1.size());

        // long double kp1_prob = prefix_l2probs_kp1[end_kp1] - prefix_l2probs_kp1[begin];
        // if (std::isnan(kp1_prob)) {
        //     std::cerr << "\n\n\nfooofooff\t" << end - begin << " " << prefix_l2probs_kp1[end_kp1] << " " << prefix_l2probs_kp1[begin] << std::endl;
        // }
        // assert(!std::isnan(kp1_prob));
        // assert(!std::isnan(-kp1_prob));

        // assert(end_k - 1 < prefix_l2probs_k.size());
        // assert(begin + 1 < prefix_l2probs_k.size());
        // long double k_prob = prefix_l2probs_k[end_k - 1] - prefix_l2probs_k[begin + 1];
        // assert(!std::isnan(k_prob));
        // assert(!std::isnan(-k_prob));

        // long double l2prob = kp1_prob - k_prob;
        // assert(!std::isnan(l2prob));
        // assert(!std::isnan(-l2prob));

        // return l2prob;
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
    std::vector<long double> prefix_l2probs_kp1;
    std::vector<long double> prefix_l2probs_k;
};