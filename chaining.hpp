#pragma once

#include "chaining_score_model.h"
#include "helpers.hpp"
#include "cigar.hpp"
#include "offset_vector.hpp"

#include <algorithm>
#include <functional>
#include <numbers>
#include <numeric>
#include <ostream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <variant>
#include <mutex>
#include <vector>

#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include <omp.h>
#include <progress_bar.hpp>

inline std::ostream& operator<<(std::ostream &out, const ChainScoreModel &a) {
    out << "chain params: "
        // << "match: " << (a.m != 0.0 ? a.get_match_score("A") : a.match_s) << "\t"
        << "m: " << a.m << "\t"
        << "x: " << a.x << "\t"
        << "gopen: " << a.open << "\t"
        << "c1 (lin.): " << a.c1 << "\t"
        << "c2 (mm.): " << a.c2 << "\t"
        << "f: " << a.f << "\t"
        << "h (log.): " << a.h << "\t"
        << "max gap: " << a.max_gap << "\t"
        << "inv_open_s: " << a.inv_open_s << "\t"
        << "inv_ext_s: " << a.inv_ext_s;

    return out;
}

void print_chain(std::ostream &out,
                 std::string_view theader,
                 std::string_view target,
                 std::string_view qheader,
                 std::string_view query,
                 const std::vector<Ranges> &chain,
                 Score chain_score);

enum LastOp : uint8_t { CLIPPED, INSERT, DELETE, MATCH, MISMATCH, INVERTED };
static_assert(sizeof(LastOp) == 1);

inline char op_to_char(LastOp op) {
    switch (op) {
        case LastOp::CLIPPED: { return N_OP; } break;
        case LastOp::INSERT: { return QUERY_CONSUME_OP; } break;
        case LastOp::DELETE: { return TARGET_CONSUME_OP; } break;
        case LastOp::MATCH: { return EQ_OP; } break;
        case LastOp::MISMATCH: { return NEQ_OP; } break;
        case LastOp::INVERTED: { return INV_OP; } break;
    }

    assert(false && "This should not happen");
    return 0;
}

struct ChainTableElem {
    static constexpr size_t npos = std::numeric_limits<size_t>::max() / 2;
    using It = typename std::vector<Ranges>::const_iterator;

    ChainTableElem(Score cs, Score csi, It i,
                   size_t l = ChainTableElem::npos,
                   size_t li = ChainTableElem::npos,
                   size_t si = ChainTableElem::npos,
                   LastOp lo = LastOp::CLIPPED,
                   LastOp loi = LastOp::CLIPPED)
        : chain_score(cs), chain_score_inv(csi), it(i),
          last(l), last_inv(li), start_inv(si),
          last_op(lo), last_op_inv(loi) { assert_valid(); }

    void assert_valid() const {
        assert((last == npos) == (last_op == LastOp::CLIPPED));
        assert((last_inv == npos) == (last_op_inv == LastOp::CLIPPED));
        assert(last == npos || last_op == LastOp::MATCH || last_op == LastOp::INVERTED);
        assert(last_inv == npos || last_op_inv == LastOp::MATCH || last_op_inv == LastOp::INVERTED);
    }

    Score chain_score;
    Score chain_score_inv;
    It it;
    size_t last;
    size_t last_inv;
    size_t start_inv;
    LastOp last_op;
    LastOp last_op_inv;
};

inline bool operator<(const ChainTableElem &a, const ChainTableElem &b) {
    return *a.it < *b.it;
}

std::tuple<bool, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_continue(std::string_view target,
                          std::string_view query,
                          std::string_view query_rc,
                          const std::vector<Ranges>& best_chain,
                          size_t i);

template <bool is_close>
inline std::tuple<bool, std::string_view, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_switch(std::string_view target,
                        std::string_view query,
                        std::string_view query_rc,
                        const std::vector<Ranges>& ranges,
                        size_t i_prev,
                        size_t i_start,
                        size_t i_end,
                        size_t i_next = ChainTableElem::npos) {
    if (i_next == ChainTableElem::npos)
        i_next = ranges.size();

    assert(i_prev < ranges.size());
    assert(i_start < ranges.size());
    assert(i_end < ranges.size());
    assert(i_next <= ranges.size());
    assert(!is_close || i_next < ranges.size());

    const auto& [rbegin_prev, rend_prev, rorientation_prev, qbegin_prev, qend_prev, qorientation_prev, left_trim_prev,
                 right_trim_prev, entropy_prev] = ranges[i_prev];
    const auto& [rbegin_start, rend_start, rorientation_start, qbegin_start, qend_start, qorientation_start, left_trim_start,
                 right_trim_start, entropy_start] = ranges[i_start];
    const auto& [rbegin_end, rend_end, rorientation_end, qbegin_end, qend_end, qorientation_end, left_trim_end,
                 right_trim_end, entropy_end] = ranges[i_end];

    assert(qorientation_prev != qorientation_start);

    const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation, left_trim,
                 right_trim, entropy] = ranges[!is_close ? i_start : i_next];

    SOffset mum_length = rend - rbegin;
    SOffset target_begin;
    SOffset target_end;

    if constexpr (!is_close) {
        target_begin = rend_prev;
        target_end = std::max(rbegin, rend_prev);
    } else {
        assert(qorientation_end != qorientation);
        target_begin = std::min(rend_end, rbegin);
        target_end = rbegin;
    }

    assert(target_begin <= target_end);

    std::string_view target_w = target.substr(target_begin, target_end - target_begin);

    std::string_view query_w;
    std::string_view query_rc_w;

    SOffset inv_earliest_qbegin = qend_prev;
    SOffset inv_latest_qbegin = std::max(qbegin_end, qend_prev);
    assert(inv_earliest_qbegin <= inv_latest_qbegin);

    SOffset inv_earliest_qend;
    SOffset inv_latest_qend;
    SOffset query_begin;

    // if there's an overlap, forward takes priority
    if constexpr (!is_close) {
        if (i_next < ranges.size()) {
            const auto& [rbegin_next, rend_next, rorientation_next, qbegin_next, qend_next, qorientation_next, left_trim_next,
                         right_trim_next, entropy_next] = ranges[i_next];
            assert(qorientation_end != qorientation_next);
            // assert(rend_end <= rbegin_next);
            // assert(qend_start <= qbegin_next);
            // assert(rbegin_end < rbegin_next && rend_end < rend_next);
            // assert(qbegin_start < qbegin_next && qend_start < qend_next);
            inv_earliest_qend = std::min(qend_start, qbegin_next);
            assert(inv_latest_qbegin < inv_earliest_qend);

            inv_latest_qend = qbegin_next;
        } else {
            inv_earliest_qend = qend_start;
            assert(inv_latest_qbegin < inv_earliest_qend);

            inv_latest_qend = inv_earliest_qend;
        }
        assert(inv_earliest_qend <= inv_latest_qend);

        query_rc_w = query_rc.substr(query_rc.size() - inv_latest_qend, inv_latest_qend - inv_earliest_qend);

        query_w = query.substr(inv_earliest_qbegin, inv_latest_qbegin - inv_earliest_qbegin);
        query_begin = inv_earliest_qbegin;
    } else {
        const auto& [rbegin_next, rend_next, rorientation_next, qbegin_next, qend_next, qorientation_next, left_trim_next,
                     right_trim_next, entropy_next] = ranges[i_next];
        assert(qorientation_end != qorientation_next);

        inv_earliest_qend = std::min(qend_start, qbegin_next);
        assert(inv_latest_qbegin < inv_earliest_qend);

        inv_latest_qend = qbegin_next;
        assert(inv_earliest_qend <= inv_latest_qend);

        query_rc_w = query.substr(inv_earliest_qend, inv_latest_qend - inv_earliest_qend);

        query_w = query_rc.substr(query_rc.size() - inv_latest_qbegin, inv_latest_qbegin - inv_earliest_qbegin);
        query_begin = inv_earliest_qend;
    }

    SOffset o1 = rend - std::max(rbegin, target_begin);
    SOffset o2 = qend - std::max(qbegin, query_begin);
    SOffset overlap = std::min(o1, o2);

    return std::make_tuple(!qorientation,
                           query_w, query_rc_w,
                           target_w,
                           mum_length,
                           query_begin, target_begin,
                           overlap);
}

std::pair<std::vector<Ranges>, Score> chain_ranges(const SeqIndex &target_idx,
                                                   const SeqIndex &query_idx,
                                                   const SeqIndex &query_rc_idx,
                                                   std::string_view target,
                                                   std::string_view query,
                                                   std::string_view query_rc,
                                                   std::vector<Ranges>& ranges,
                                                   const ChainScoreModel &chain_score_model,
                                                   bool chain_inversions = false,
                                                   size_t nthreads = 1,
                                                   bool show_progress = false);

void reseed_large_gaps(const SeqIndex &target_idx,
                       const SeqIndex &query_idx,
                       const SeqIndex &query_rc_idx,
                       const ChainScoreModel &local_chain_score_model,
                       std::vector<Ranges>& best_chain,
                       std::vector<size_t>& inv_starts,
                       std::vector<size_t>& inv_ends,
                       SOffset k,
                       const std::function<bool(SOffset, SOffset)> &check_if_heuristics,
                    //    SOffset max_gap = max_offset,
                       double exp_mismatch_frac_between_mum_bp = 0.01,
                       bool check_inversions = false,
                       size_t nthreads = 1,
                       bool show_progress = false,
                       bool show_progress_per_chaining = false);

std::pair<Diag, Diag> compute_diag(const std::string& target,
                                   const std::string& query,
                                   const std::string& query_rc,
                                   const std::vector<Ranges>& best_chain,
                                   const std::vector<size_t>& inv_starts,
                                   const std::vector<size_t>& inv_ends);

std::pair<std::vector<size_t>, std::vector<size_t>>
compute_invs(std::string_view target,
             std::string_view query,
             std::string_view query_rc,
             std::vector<Ranges>& best_chain);