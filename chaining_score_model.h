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

    long double get_mismatch_score_logodds(const SeqIndex &idx, std::string_view seq) const;

    long double get_match_score_logodds(const SeqIndex &idx, std::string_view seq) const;

    ChainScore get_gap_score(Offset gap_edits) const {
        ChainScore gap_score = gap_edits > 0 ? -get_gap_cost(gap_edits) : 0;
        assert(gap_score <= 0);
        assert(gap_edits == 0 || gap_score < 0);
        return gap_score;
    }

    long double get_gap_cost(double gap_edits) const {
        assert(gap_edits >= 1.0);
        return open + c1 * gap_edits + std::log2(gap_edits) * h;
    }

    ChainScore compute_inv_open_s(size_t gap_switch) const {
        // if gap_switch == max_offset, then our scoring model has linear gap cost,
        // so use the beginning of the curve to estimate the slope
        // otherwise, estimate the slope from the long-gap part of the function
        size_t base_bp = gap_switch < max_offset ? gap_switch : 1;

        // slope = get_gap_cost'(base_bp)
        long double inv_slope = c1 + h * std::numbers::ln2_v<double> / base_bp;

        // get y-intercept
        long double inv_open = get_gap_cost(base_bp) - inv_slope * base_bp;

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