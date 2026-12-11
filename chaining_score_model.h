#pragma once

#include <string_view>
#include <vector>

#include <cassert>
#include <cmath>
#include <cstdint>

#include "helpers_score_model.h"
#include "helpers_seq_enc.h"
#include "helpers_seq_index.h"

using ChainScore = long double;
using ChainPenalty = long double;

struct ChainScoreModel {
    ChainScoreModel(size_t min_seed_len,
                    size_t gap_switch,
                    double exp_mismatch_frac_between_mum_bp = 0.01,
                    size_t mx_gap = max_offset)
          : match_s(1),
            mismatch_s(0),
            e(exp_mismatch_frac_between_mum_bp),
            c1(std::exp(-e * min_seed_len)),
            f(0.05),
            c2(f * c1),
            h(1.0),
            max_gap(mx_gap),
            inv_ext_s(0),
            inv_open_s(compute_inv_open_s(gap_switch)),
            min_len(min_seed_len) {
        assert(c1 > 0);
        assert(inv_ext_s <= 0);
        assert(inv_open_s <= 0);
    }

    ChainScoreModel(const ScoreModel &score_model,
                    size_t min_seed_len,
                    size_t mx_gap = max_offset,
                    bool verbose = false);

    ScoreModel get_connection_score_model(long double e_s,
                                          long double e_i,
                                          long double e,
                                          size_t long_indel_cutoff,
                                          bool verbose = false) const;

    long double get_mismatch_estimate(size_t len) const;

    ChainScore get_mismatch_score_logodds(const SeqIndex &idx, std::string_view seq) const;
    ChainScore get_match_score_logodds(const SeqIndex &idx, std::string_view seq) const;
    ChainScore get_gap_score(Offset gap_edits) const;

    ChainPenalty get_match_penalty(const SeqIndex &idx, std::string_view seq) const;
    ChainPenalty get_mismatch_penalty(const SeqIndex &idx, std::string_view seq) const;
    ChainPenalty get_gap_penalty(const SeqIndex &target_idx,
                                 std::string_view target_w,
                                 const SeqIndex &query_idx,
                                 std::string_view query_w) const;

    // the mismatch penalty of an unanchored stretch of len bases and the penalty of a
    // gap of gap_edits bases, which only depend on these
    ChainPenalty get_mismatch_penalty(SOffset len) const;
    ChainPenalty get_gap_penalty(SOffset gap_edits) const;

    // What the two have at least. Past the end of the table of estimates, the mismatch
    // penalty of a stretch grows by get_mismatch_penalty_slope() per base. A gap has
    // get_gap_penalty_base() plus get_gap_penalty_slope() per base, plus something for
    // the logarithm of its length, which is not negative if h is not
    ChainPenalty get_mismatch_penalty_slope() const;
    ChainPenalty get_gap_penalty_base() const;
    ChainPenalty get_gap_penalty_slope() const;

    // the penalty of an inversion of inv_len bases of the query, with or without what
    // opening it adds
    ChainPenalty get_inv_penalty(Offset inv_len, bool open) const;

    ChainScore compute_inv_open_s(size_t gap_switch) const {
        // if gap_switch == max_offset, then our scoring model has linear gap cost,
        // so use the beginning of the curve to estimate the slope
        // otherwise, estimate the slope from the long-gap part of the function
        size_t base_bp = gap_switch < max_offset ? gap_switch : 1;

        // slope = -get_gap_score'(base_bp)
        long double inv_slope = c1 + h * std::numbers::ln2_v<double> / base_bp;

        // get y-intercept
        long double inv_open = -get_gap_score(base_bp) - inv_slope * base_bp;

        return inv_open * -2;
    }

    long double get_sub_rate_est() const {
        return (est_mismatches.back() + 1) / est_mismatches.size();
    }

    ChainScore match_s;
    ChainScore mismatch_s;
    double e;
    double c1;
    double f;
    double c2;
    double h;
    double lambda;
    double open = 0.0;
    long double m = 0.0;
    long double x = 0.0;
    long double xx = 0.0;
    long double lxstar = 0.0;
    long double mk = 0.0;
    long double xk = 0.0;
    long double b = 0.0;
    long double mp = 0.0;
    long double mbp = 0.0;
    long double xp = 0.0;

    // A penalty is mk for each base that it is for, less twice the score. With that
    // alone, an anchor of which the bases add more to the entropy than expected has a
    // negative penalty. So each base of the target and of the query has this on top:
    // what a base adds to the entropy at most, less what is expected. Each of them is
    // in one anchor, stretch or gap of a chain, so all chains of two sequences get the
    // same on top, and no penalty is negative
    long double base_p = 0.0;
    SOffset max_gap;

    ChainScore inv_ext_s;
    ChainScore inv_open_s;

    size_t min_len;
    std::vector<double> est_mismatches;
};

inline std::ostream& operator<<(std::ostream &out, const ChainScoreModel &a) {
    out << "chain params: "
        << "m: " << a.m << "\t"
        << "x: " << a.x << "\t"
        << "mk: " << a.mk << "\t"
        << "xk: " << a.xk << "\t"
        << "base_p: " << a.base_p << "\t"
        << "gopen: " << a.open << "\t"
        << "c1 (lin.): " << a.c1 << "\t"
        << "c2 (mm.): " << a.c2 << "\t"
        << "f: " << a.f << "\t"
        << "h (log.): " << a.h << "\t"
        << "max gap: " << a.max_gap << "\t"
        << "inv_open_s: " << a.inv_open_s << "\t"
        << "inv_ext_s: " << a.inv_ext_s << "\t"
        << "est. sub. rate: " << a.get_sub_rate_est();

    return out;
}