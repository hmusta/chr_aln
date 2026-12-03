#pragma once

#include "chaining_score_model.h"
#include "helpers.hpp"
#include "cigar.hpp"
#include "offset_vector.hpp"

#include <algorithm>
#include <functional>
#include <limits>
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

void print_chain(std::ostream &out,
                 std::string_view theader,
                 std::string_view target,
                 std::string_view qheader,
                 std::string_view query,
                 const std::vector<Ranges> &chain,
                 ChainScore chain_score);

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

    ChainTableElem(ChainScore cs, ChainScore cse, ChainScore csi, ChainScore csie, It i,
                   size_t l = ChainTableElem::npos,
                   size_t li = ChainTableElem::npos,
                   size_t lie = ChainTableElem::npos,
                   size_t si = ChainTableElem::npos,
                   LastOp lo = LastOp::CLIPPED,
                   LastOp loi = LastOp::CLIPPED)
        : chain_score(cs), chain_score_ext(cse), chain_score_inv(csi), chain_score_inv_ext(csie), it(i),
          last(l), last_inv(li), last_inv_ext(lie), start_inv(si),
          last_op(lo), last_op_inv(loi) { assert_valid(); }

    void assert_valid() const {
        assert((last == npos) == (last_op == LastOp::CLIPPED));
        assert((last_inv == npos) == (last_op_inv == LastOp::CLIPPED));
        assert((last_inv_ext == npos) == (start_inv == npos));
        assert((last_inv_ext == npos) == (prev_inv == npos));
        assert((last_ext == npos) == (start_ext == npos));
        assert((last_ext == npos) == (prev_ext == npos));
        assert(last == npos || last_op == LastOp::MATCH || last_op == LastOp::INVERTED);
        assert(last_inv == npos || last_op_inv == LastOp::MATCH);
    }

    // the best score of a chain that ends at this anchor. If the anchor is in an
    // inversion, this is an estimate of the score with the inversion closed after it,
    // and the best one over opening the inversion at this anchor and extending it to it
    ChainScore chain_score;

    // the best closed estimate if the last operation was an inversion extension. The
    // unclosed score of that extension is not stored, since it can be found from this
    ChainScore chain_score_ext;

    // the unclosed score of an anchor in an inversion, i.e., the score before the
    // inversion is closed, if the last operation was an inversion open
    ChainScore chain_score_inv;

    // the unclosed score if the last operation was an inversion extension
    ChainScore chain_score_inv_ext;

    It it;

    // the anchor before this one in the chain that chain_score is from. For an anchor
    // in an inversion, this is always a forward anchor that the inversion can be opened
    // after, the one with the best closed estimate
    size_t last;

    // for an anchor in an inversion, the forward anchor that the inversion can be
    // opened after with the best unclosed score. For a forward anchor that closes an
    // inversion, the forward anchor before that inversion
    size_t last_inv;

    // for an anchor that extended an inversion, the extension with the best closed
    // estimate: the anchor that it was extended from, the anchor that opened the
    // inversion, and the forward anchor before the inversion
    size_t last_ext = npos;
    size_t start_ext = npos;
    size_t prev_ext = npos;

    // the same for the extension with the best unclosed score
    size_t last_inv_ext;
    size_t start_inv;
    size_t prev_inv = npos;

    // for a forward anchor that closes an inversion, this is MATCH if the last anchor
    // of the inversion opened it and INVERTED if that anchor extended it
    LastOp last_op;

    // TODO: remove this. It is MATCH exactly when last_inv is set, so it carries no
    // information of its own
    LastOp last_op_inv;

    // an anchor that extended an inversion has two extensions, and these tell which one
    // of them was continued: the one with the best unclosed score if true, the one with
    // the best closed estimate if false. They are for the extension of last that a
    // forward anchor closed, and for the extensions of last_ext and last_inv_ext that
    // this anchor extended
    bool last_from_inv = false;
    bool last_ext_from_inv = false;
    bool last_inv_ext_from_inv = false;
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

    // If the forward anchor before the inversion overlaps it, that anchor takes
    // priority. The one after it does too here, but compute_invs() trims that one, so
    // in a chain that it has trimmed there is no such overlap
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

// Finds the best co-linear chain of the anchors in ranges, which can have inversions if
// chain_inversions is set.
//
// What an inversion scores is only known once it is closed, and it depends on the
// forward anchor before the inversion and on the anchor that opened it. An anchor in an
// inversion keeps the ways to get to it for the pairs of these of which both anchors
// are among the inv_lookback anchors before it, in the order in which the anchors are
// chained, and the inversion is extended and closed from each. Of the ways to get to it
// with any other pair, it only keeps the one with the best unclosed score, which is
// used if it is better than all of the others. With 0, that best one is all there is.
// With the number of anchors, which is what the default stands for, all pairs are
// kept. This gives the best chain, but the run time can then grow with the fourth power
// of the number of anchors, or the fifth if forward anchors overlap the inversions after
// them in the query, and the memory with the third power of it. With anything less, the
// chain can score lower.
//
// Anchors of the chain can overlap. compute_invs() trims them around inversions, and the
// chain is scored as it is after that
std::pair<std::vector<Ranges>, ChainScore> chain_ranges(const SeqIndex &target_idx,
                                                   const SeqIndex &query_idx,
                                                   const SeqIndex &query_rc_idx,
                                                   std::string_view target,
                                                   std::string_view query,
                                                   std::string_view query_rc,
                                                   std::vector<Ranges>& ranges,
                                                   const ChainScoreModel &chain_score_model,
                                                   bool chain_inversions = false,
                                                   size_t inv_lookback = std::numeric_limits<size_t>::max(),
                                                   size_t nthreads = 1,
                                                   bool show_progress = false);

// The chainer that chain_ranges() replaced. It scores chains in the same way, but an
// anchor in an inversion only keeps a fixed few of the ways to get to it, which are
// picked before the forward anchor that closes the inversion is known. Its chain can
// score lower than the one from chain_ranges() without a limit, and never higher
std::pair<std::vector<Ranges>, ChainScore> chain_ranges_approx(const SeqIndex &target_idx,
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
                       size_t inv_lookback = std::numeric_limits<size_t>::max(),
                       size_t nthreads = 1,
                       bool show_progress = false,
                       bool show_progress_per_chaining = false);

std::pair<Diag, Diag> compute_diag(const std::string& target,
                                   const std::string& query,
                                   const std::string& query_rc,
                                   const std::vector<Ranges>& best_chain,
                                   const std::vector<size_t>& inv_starts,
                                   const std::vector<size_t>& inv_ends);

// For each anchor of best_chain that is in an inversion, finds the first and the last
// anchor of that inversion, and trims the anchors around each inversion so that they
// don't overlap in the target or in the query. Where the forward anchor before an
// inversion overlaps it, the inversion is trimmed: the start of its first anchor for the
// target, the end of its last anchor for the query. Where the forward anchor after it
// overlaps what is left, the start of that forward anchor is trimmed
std::pair<std::vector<size_t>, std::vector<size_t>>
compute_invs(std::string_view target,
             std::string_view query,
             std::string_view query_rc,
             std::vector<Ranges>& best_chain);