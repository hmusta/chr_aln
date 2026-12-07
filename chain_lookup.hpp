#pragma once

#include "chaining_score_model.h"
#include "helpers.hpp"
#include "max_tree.hpp"

#include <algorithm>
#include <limits>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <cassert>
#include <cstddef>
#include <cstdint>

// The gaps between an anchor and the anchor after it in a chain: the target and the query
// from the end of the first one to the part of the second one that is left after what
// overlaps the first one is trimmed off it, and how many bases of the second one are left.
// left is negative if the second one cannot follow the first one
struct ChainStep {
    std::string_view target_gap;
    std::string_view query_gap;
    SOffset left = -1;
};

// The steps between the anchors of a target and a query and their penalties, and the
// anchors up to which the least penalty of a chain is known, for looking up which of
// them an anchor is best chained after.
//
// Adding an anchor after another one has a penalty that is never negative: the gap
// penalty for the difference in length between the target and the query between them,
// and the mismatch penalty for the unanchored stretch, which is as long as the shorter
// one of the two. An anchor itself has none. If the anchor overlaps the one before it,
// it is trimmed, and then the penalty is that of a gap as long as their diagonals are
// apart.
//
// The anchors before an anchor are looked up in the order of the least penalty that a
// chain through them can have, so that once that is more than the best one so far, the
// rest can be left out. A step has at least a penalty per base of the unanchored
// stretch, plus one per base that the diagonals of the two anchors are apart, plus the
// entropy of the bases in the gap. The stretch is as long as the gap in the query if the
// anchor before is on a lower diagonal, and as long as the one in the target if it is on
// a higher one. So in both cases, the first two are something for the anchor before plus
// something for the anchor after, and the anchors are kept in trees with their part of
// it, in the order of their diagonals.
//
// The gap begins where the anchor before ends, in the target if that anchor is on a
// lower diagonal, and it is as long as the diagonals are apart. So it ends at where that
// anchor ends in the query plus the diagonal of the anchor after. Its entropy is at
// least the sum of what each base adds given the bases before it, from its begin to its
// end. A base can take away from that sum, but from one position to a later one, it does
// not get less by more than what get_max_drop() finds. So the anchors on lower diagonals
// are looked up in the order of their query ends too: a block of them has at least the
// entropy up to where the gap of its first one would end, less that drop. See
// MaxTree2D. For the anchors on higher diagonals, it is the same with the query and
// their target ends.
//
// The anchors that overlap an anchor, or that it begins right after, are not looked up
// like this: they are the anchors right before it in the order of their target ends and
// the ones that end inside it in the query, and all of them are given.
//
// The sequences can be any two of which the anchors are in order in both, so for the
// anchors of an inversion, the query is its reverse complement. Any anchor can be given
// a penalty to start from, and all of them can be taken out again.
class ChainLookup {
  public:
    using TreeRanges = std::vector<MaxTreeBase<ChainPenalty>::TreeRange>;

    // the least penalty that a lookup gives for a chain can be above the penalty of that
    // chain by rounding, but not by more than this
    static constexpr ChainPenalty slack = 1e-6L;

    // anchors are in the order of their target ends, and have to be there for as long
    // as this is
    ChainLookup(const SeqIndex &target_idx,
                const SeqIndex &query_idx,
                std::string_view target,
                std::string_view query,
                const ChainScoreModel &chain_score_model,
                const std::vector<Ranges> &anchors)
          : target_idx_(target_idx), query_idx_(query_idx), target_(target), query_(query),
            chain_score_model_(chain_score_model), anchors_(anchors),
            has_lookups_(chain_score_model.h >= 0 && anchors.size() < MaxTree2D<ChainPenalty>::none),
            target_offset_(target.data() - target_idx.seq.data()),
            query_offset_(query.data() - query_idx.seq.data()),
            tree_same_(0), tree_low_(std::vector<uint32_t>()), tree_high_(std::vector<uint32_t>()) {
        assert(std::is_sorted(anchors.begin(), anchors.end()));
        assert(target.empty() || get_stretch_penalty(1) == chain_score_model.get_mismatch_penalty(target_idx, target.substr(0, 1)));

        // A stretch of len bases has a mismatch penalty of at least stretch_base +
        // stretch_slope * len, and of at least stretch_rate * len, and a gap of
        // gap_edits bases a penalty of at least gap_base + gap_slope * gap_edits, which
        // leaves out the entropy of its bases and the logarithm of its length. Past the
        // end of the table of estimates, the mismatch penalty only grows by the slope
        stretch_slope_ = 2 * (chain_score_model.m - chain_score_model.x) * chain_score_model.c2;
        stretch_base_ = std::numeric_limits<ChainPenalty>::infinity();
        stretch_rate_ = stretch_slope_;
        for (size_t len = 1; len < chain_score_model.est_mismatches.size() + 2; ++len) {
            stretch_base_ = std::min(stretch_base_, get_stretch_penalty(len) - stretch_slope_ * len);
            stretch_rate_ = std::min(stretch_rate_, get_stretch_penalty(len) / len);
        }

        gap_slope_ = chain_score_model.m + 2 * chain_score_model.c1;
        gap_base_ = 2 * chain_score_model.open;
        target_drop_ = get_max_drop(target_idx, target_offset_, target.size());
        query_drop_ = get_max_drop(query_idx, query_offset_, query.size());
        if (!has_lookups_)
            return;

        const size_t size = anchors.size();
        places_.resize(size);
        by_diag_.resize(size);
        by_qend_.resize(size);
        added_penalties_.assign(size, std::numeric_limits<ChainPenalty>::infinity());
        for (size_t i = 0; i < size; ++i) {
            places_[i].diag = anchors[i].rend - anchors[i].qend;
            by_diag_[i] = i;
            by_qend_[i] = { anchors[i].qend, i };
        }

        std::sort(by_diag_.begin(), by_diag_.end(), [&](size_t a, size_t b) {
            return std::make_pair(places_[a].diag, a) < std::make_pair(places_[b].diag, b);
        });
        for (size_t begin = 0; begin < size; ) {
            size_t end = begin;
            while (end < size && places_[by_diag_[end]].diag == places_[by_diag_[begin]].diag) {
                ++end;
            }

            for (size_t leaf = begin; leaf < end; ++leaf) {
                Place &place = places_[by_diag_[leaf]];
                place.leaf = leaf;
                place.diag_begin = begin;
                place.diag_end = end;
            }

            begin = end;
        }

        // the anchors are in the order of their target ends already. For the ones on
        // higher diagonals, the leaves are in the order of the diagonals from the
        // highest one down, since a lookup is among the first leaves
        std::sort(by_qend_.begin(), by_qend_.end());
        std::vector<uint32_t> low_leaf_of_qend_rank(size);
        std::vector<uint32_t> high_leaf_of_rend_rank(size);
        for (size_t rank = 0; rank < size; ++rank) {
            places_[by_qend_[rank].second].qend_rank = rank;
            low_leaf_of_qend_rank[rank] = places_[by_qend_[rank].second].leaf;
            high_leaf_of_rend_rank[rank] = size - 1 - places_[rank].leaf;
        }

        tree_same_ = MaxTree<ChainPenalty>(size);
        tree_low_ = MaxTree2D<ChainPenalty>(low_leaf_of_qend_rank);
        tree_high_ = MaxTree2D<ChainPenalty>(high_leaf_of_rend_rank);
    }

    // Whether anchors can be looked up. If not, there are only the steps and their
    // penalties
    bool has_lookups() const { return has_lookups_; }

    // the step from the anchor a to the anchor b
    ChainStep get_step(const Ranges &a, const Ranges &b) const {
        ChainStep step;
        if (a == b)
            return step;

        // both sequences have to advance
        if (a.size() > 0 && b.size() > 0
                && (a.rbegin >= b.rbegin || a.rend >= b.rend || a.qbegin >= b.qbegin || a.qend >= b.qend))
            return step;

        const SOffset left = std::min(b.rend - std::max(b.rbegin, a.rend), b.qend - std::max(b.qbegin, a.qend));
        if (left < 0 || (b.size() > 0 && !left))
            return step;

        step.left = left;
        step.target_gap = target_.substr(a.rend, b.rend - left - a.rend);
        step.query_gap = query_.substr(a.qend, b.qend - left - a.qend);
        return step;
    }

    // the unanchored stretch of a step, which is in the sequence with the shorter gap
    std::pair<const SeqIndex&, std::string_view> get_stretch(const ChainStep &step) const {
        if (step.target_gap.size() <= step.query_gap.size())
            return { target_idx_, step.target_gap };

        return { query_idx_, step.query_gap };
    }

    // the penalty of a step, which is never negative
    ChainPenalty get_penalty(const ChainStep &step) const {
        auto [stretch_idx, stretch] = get_stretch(step);
        const ChainPenalty gap_penalty
            = chain_score_model_.get_gap_penalty(target_idx_, step.target_gap, query_idx_, step.query_gap);
        const ChainPenalty mismatch_penalty = chain_score_model_.get_mismatch_penalty(stretch_idx, stretch);
        assert(gap_penalty >= 0);
        assert(mismatch_penalty >= 0);

        const ChainPenalty penalty = gap_penalty + mismatch_penalty;
        assert(penalty >= 0);
        return penalty;
    }

    // the mismatch penalty of a stretch of len bases, which only depends on len
    ChainPenalty get_stretch_penalty(SOffset len) const {
        if (!len)
            return 0;

        return 2 * (chain_score_model_.m - chain_score_model_.x)
                * (chain_score_model_.get_match_mismatch_estimate(len - 1).second + 1);
    }

    // the gap penalty without the entropy of the bases in the gap, which is never negative
    ChainPenalty get_min_gap_penalty(SOffset gap_edits) const {
        return gap_edits ? chain_score_model_.m * gap_edits - chain_score_model_.get_gap_score(gap_edits) * 2 : 0;
    }

    // A base of the target or of the query that is in no anchor of a chain is in the
    // gaps of one of its steps. Of the longer one of the two gaps of a step, the first
    // bases are the ones that are gapped, and all other bases of the two are in the
    // unanchored stretch, which has at least this per base
    ChainPenalty get_min_stretch_rate() const { return has_min_penalties() ? stretch_rate_ : 0; }

    // The bases that are gapped in a step are a run of bases of the target, or of the
    // query if in_query. The gap has gap_base, gap_slope per base, and the entropy of
    // the bases, which is at least the sum of what each one adds to it but for the
    // first one and the last entropy_k ones. If no base adds more than half of
    // gap_base makes up for at these, the gap has at least get_min_run_base() plus the
    // sum of get_min_run_rate() over all bases of the run, so that is what a base adds
    // at most here. If what a base adds can be negative, the entropy is left out for
    // all bases. And if a gap can have less than gap_base and gap_slope per base give
    // it, all of these are nothing
    ChainPenalty get_min_run_base() const { return has_min_penalties() ? gap_base_ / 2 : 0; }

    ChainPenalty get_min_run_rate(bool in_query, SOffset pos) const {
        if (!has_min_penalties())
            return 0;

        ChainPenalty rate = gap_slope_;
        if (has_added_entropy(in_query))
            rate += std::min(get_base_entropy(in_query, pos), gap_base_ / (2 * (entropy_k + 1)));

        return rate;
    }

    // The least penalty of a chain up to the anchor i is penalty, or it starts from
    // that, so the anchors after it can look it up
    void add(size_t i, ChainPenalty penalty) {
        assert(has_lookups_);
        assert(!is_added(i));
        assert(penalty < std::numeric_limits<ChainPenalty>::infinity());
        const Place &place = places_[i];
        const Ranges &anchor = anchors_[i];
        tree_same_.set(place.leaf, -(penalty - stretch_slope_ * anchor.rend));
        tree_low_.set(place.qend_rank, place.leaf,
                      -(penalty - stretch_slope_ * anchor.qend - gap_slope_ * place.diag
                         - get_added_entropy(target_idx_, target_offset_, anchor.rend + 1)));
        tree_high_.set(i, anchors_.size() - 1 - place.leaf,
                       -(penalty - stretch_slope_ * anchor.rend + gap_slope_ * place.diag
                          - get_added_entropy(query_idx_, query_offset_, anchor.qend + 1)));
        added_penalties_[i] = penalty;
        added_.emplace_back(i);
    }

    // whether the anchor i was added
    bool is_added(size_t i) const {
        return added_penalties_[i] < std::numeric_limits<ChainPenalty>::infinity();
    }

    // takes all anchors out again
    void clear() {
        for (size_t i : added_) {
            const Place &place = places_[i];
            tree_same_.unset(place.leaf);
            tree_low_.unset(place.qend_rank, place.leaf);
            tree_high_.unset(i, anchors_.size() - 1 - place.leaf);
            added_penalties_[i] = std::numeric_limits<ChainPenalty>::infinity();
        }

        added_.clear();
    }

    // Calls try_anchor for the anchors before the anchor i that were added, each with
    // the least penalty that a chain up to i through it can have. For the ones that
    // overlap i or end where it begins, this is what they were added with. These come
    // first and are all given. The others come in the order of that least penalty, the
    // lowest first, until try_anchor returns false for one. tree_ranges is what the
    // lookup works with, one for each thread that looks up
    template <typename TryAnchor>
    void for_each_before(size_t i, TreeRanges &tree_ranges, const TryAnchor &try_anchor) const {
        assert(has_lookups_);
        const Place &place = places_[i];
        for_each_before(anchors_[i], i, place.diag, place.diag_begin, place.diag_end, tree_ranges, try_anchor);
    }

    // The same for the anchors that were added before to, which is any anchor or
    // position of the two sequences and need not be one of the anchors. The ones that
    // end after it in the target are left out
    template <typename TryAnchor>
    void for_each_before(const Ranges &to, TreeRanges &tree_ranges, const TryAnchor &try_anchor) const {
        assert(has_lookups_);
        const size_t end = std::partition_point(anchors_.begin(), anchors_.end(), [&](const Ranges &anchor) {
            return anchor.rend <= to.rend;
        }) - anchors_.begin();
        const SOffset diag = to.rend - to.qend;
        const size_t diag_begin = std::partition_point(by_diag_.begin(), by_diag_.end(), [&](size_t j) {
            return places_[j].diag < diag;
        }) - by_diag_.begin();
        const size_t diag_end = std::partition_point(by_diag_.begin() + diag_begin, by_diag_.end(), [&](size_t j) {
            return places_[j].diag == diag;
        }) - by_diag_.begin();
        for_each_before(to, end, diag, diag_begin, diag_end, tree_ranges, try_anchor);
    }

  private:
    // The lookup for to, among the anchors before end. Its diagonal is diag, and the
    // anchors on that diagonal are from diag_begin to before diag_end in their order
    template <typename TryAnchor>
    void for_each_before(const Ranges &to, size_t end, SOffset diag, size_t diag_begin, size_t diag_end,
                         TreeRanges &tree_ranges, const TryAnchor &try_anchor) const {
        const size_t size = anchors_.size();

        // The anchors that this one does not begin after in the target, and the ones
        // that it does not begin after in the query. It is trimmed for these, or there
        // is no unanchored stretch
        const size_t first_overlap = std::partition_point(anchors_.begin(), anchors_.begin() + end,
                                                          [&](const Ranges &anchor) {
                                                              return anchor.rend < to.rbegin;
                                                          }) - anchors_.begin();
        for (size_t j = first_overlap; j < end; ++j) {
            if (is_added(j))
                try_anchor(j, added_penalties_[j]);
        }

        const auto qend_overlap = std::lower_bound(by_qend_.begin(), by_qend_.end(),
                                                   std::make_pair(to.qbegin, static_cast<size_t>(0)));
        for (auto it = qend_overlap;
                it != by_qend_.end() && (it->first < to.qend || it->first == to.qbegin); ++it) {
            if (it->second < first_overlap && is_added(it->second))
                try_anchor(it->second, added_penalties_[it->second]);
        }

        // the others end before this one begins in both
        auto try_before = [&](size_t j, ChainPenalty min_penalty) {
            if (j >= first_overlap)
                return true;

            assert(anchors_[j].qend < to.qbegin);
            return try_anchor(j, min_penalty);
        };

        // on its diagonal: a stretch and no gap
        const ChainPenalty min_same = stretch_slope_ * to.rbegin + stretch_base_;
        tree_same_.for_each_best(diag_begin, diag_end, tree_ranges, [&](size_t leaf, ChainPenalty value) {
            return try_before(by_diag_[leaf], min_same - value);
        });

        // on a lower diagonal: the gap is in the target, and ends at the query end of
        // the anchor before plus this diagonal
        const ChainPenalty min_low = stretch_slope_ * to.qbegin + stretch_base_ + gap_slope_ * diag + gap_base_;
        tree_low_.for_each_best(qend_overlap - by_qend_.begin(), diag_begin, tree_ranges,
                                [&](size_t rank) {
            return target_drop_ - get_added_entropy(target_idx_, target_offset_,
                                                    by_qend_[rank].first + diag - entropy_k);
        }, [&](size_t leaf, ChainPenalty value) {
            return try_before(by_diag_[leaf], min_low - value);
        });

        // on a higher diagonal: the gap is in the query, and ends at the target end of
        // the anchor before minus this diagonal
        const ChainPenalty min_high = stretch_slope_ * to.rbegin + stretch_base_ - gap_slope_ * diag + gap_base_;
        tree_high_.for_each_best(first_overlap, size - diag_end, tree_ranges,
                                 [&](size_t rank) {
            return query_drop_ - get_added_entropy(query_idx_, query_offset_,
                                                   anchors_[rank].rend - diag - entropy_k);
        }, [&](size_t leaf, ChainPenalty value) {
            return try_before(by_diag_[size - 1 - leaf], min_high - value);
        });
    }

    // Where an anchor is for the lookups: its diagonal, where it is among the anchors
    // in the order of their diagonals, from where to before where the ones on its
    // diagonal are, and where it is in the order of their query ends
    struct Place {
        SOffset diag = 0;
        size_t leaf = 0;
        size_t diag_begin = 0;
        size_t diag_end = 0;
        size_t qend_rank = 0;
    };

    // The entropy of the bases of a sequence from begin to before end is that of its
    // first entropy_k + 1 bases, which is not negative, plus what each further base
    // adds to it. This is the sum of what the bases add over the first pos of these, so
    // the entropy is at least this for end - entropy_k minus this for begin + 1 if
    // there are more than entropy_k bases. offset is where the sequence begins in the
    // indexed one
    static ChainPenalty get_added_entropy(const SeqIndex &idx, SOffset offset, SOffset pos) {
        const SOffset last = idx.prefix_l2probs_kp1.size() - 1;
        const size_t at = std::clamp<SOffset>(pos + offset, 0, last);
        return idx.prefix_l2probs_k[at] - idx.prefix_l2probs_kp1[at];
    }

    // What a base adds can be negative, so the sum can get less from one position to a
    // later one. This is the most that it does in a sequence of len bases. With this
    // taken off it, the difference above is not more than the entropy of fewer bases
    // either, which is not negative, and not more than that of any bases that end later
    static ChainPenalty get_max_drop(const SeqIndex &idx, SOffset offset, SOffset len) {
        ChainPenalty highest = -std::numeric_limits<ChainPenalty>::infinity();
        ChainPenalty max_drop = 0;
        for (SOffset pos = -static_cast<SOffset>(entropy_k); pos <= len + 1; ++pos) {
            const ChainPenalty added = get_added_entropy(idx, offset, pos);
            max_drop = std::max(max_drop, highest - added);
            highest = std::max(highest, added);
        }

        return max_drop;
    }

    // whether an unanchored base has more than nothing: a gap has at least gap_base and
    // gap_slope per base, and a stretch at least stretch_rate per base
    bool has_min_penalties() const {
        return chain_score_model_.h >= 0 && gap_slope_ >= 0 && gap_base_ >= 0 && stretch_rate_ >= 0;
    }

    // whether no base of the target, or of the query, takes away from the entropy of
    // the bases before it, and what the base at pos adds to it then
    bool has_added_entropy(bool in_query) const { return (in_query ? query_drop_ : target_drop_) <= 0; }

    ChainPenalty get_base_entropy(bool in_query, SOffset pos) const {
        const SeqIndex &idx = in_query ? query_idx_ : target_idx_;
        const SOffset offset = in_query ? query_offset_ : target_offset_;
        return get_added_entropy(idx, offset, pos + 1) - get_added_entropy(idx, offset, pos);
    }

    const SeqIndex &target_idx_;
    const SeqIndex &query_idx_;
    std::string_view target_;
    std::string_view query_;
    const ChainScoreModel &chain_score_model_;
    const std::vector<Ranges> &anchors_;
    bool has_lookups_;

    // where the two sequences begin in the indexed ones, and the most that the sum of
    // what their bases add to the entropy drops
    SOffset target_offset_;
    SOffset query_offset_;
    ChainPenalty target_drop_ = 0;
    ChainPenalty query_drop_ = 0;

    ChainPenalty stretch_slope_ = 0;
    ChainPenalty stretch_base_ = 0;
    ChainPenalty stretch_rate_ = 0;
    ChainPenalty gap_slope_ = 0;
    ChainPenalty gap_base_ = 0;

    // the anchors in the order of their diagonals, and in that of their query ends
    std::vector<Place> places_;
    std::vector<size_t> by_diag_;
    std::vector<std::pair<SOffset, size_t>> by_qend_;

    // The anchors that were added: for the anchors on their diagonal, for the ones on a
    // higher one, which they are on a lower one for, and for the ones on a lower one.
    // The trees give the highest value first, so they have what is taken off the penalty
    MaxTree<ChainPenalty> tree_same_;
    MaxTree2D<ChainPenalty> tree_low_;
    MaxTree2D<ChainPenalty> tree_high_;
    // what each of them was added with, which is infinite for the others
    std::vector<size_t> added_;
    std::vector<ChainPenalty> added_penalties_;
};
