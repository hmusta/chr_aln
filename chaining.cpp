#include "chaining.hpp"

#include "chain_lookup.hpp"
#include "max_tree.hpp"
#include "repeat_aligner.hpp"

#include <array>
#include <bit>
#include <future>
#include <numeric>
#include <span>
#include <tuple>

#include <omp.h>
#include <progress_bar.hpp>


// Co-linear chaining of forward anchors by penalty, with the algorithm of Rizzo, Cáceres
// and Mäkinen, "Practical colinear chaining on sequences revisited" (2025).
//
// A chain goes from an empty anchor at the start of both sequences to one at their end.
// The best one is the one with the least penalty in total, where adding an anchor after
// another one has the penalty of the step between them, see ChainLookup. The best chain
// up to each anchor is found from the ones up to the anchors before it. Not all of them
// are tried.
//
// In the paper, there is one bound for the whole chain: if the best chain has a penalty
// of at most bound in total, then so has each of its steps, so only the anchors that an
// anchor can come after with a penalty of at most bound are needed. No step over a
// distance in the target has less than a penalty that grows with the distance, so
// these are in a window of the anchors that end last before the anchor begins, plus the
// ones that overlap it. The bound starts from a guess and is multiplied until the chain
// that is found is within it, which is then the best one. This is chain_within(). For
// long sequences, the bound gets so high that the window has all anchors, so it is only
// used if the lookups below cannot be.
//
// With chain_with_lookups(), the anchors before an anchor are instead looked up in the
// order of the least that a chain through them can have, and once that is more than the
// best one so far, the rest are left out. See ChainLookup for what that is. The bound
// of the paper is kept for these too: no step has a negative penalty, so if the best
// chain is within the bound, then so is what it has up to each of its anchors. So an
// anchor that no chain within the bound gets to is left out for the anchors after it,
// and the anchors before one are not looked up past the bound. Here the bound does not
// have to be low for a window to be short, so it starts from the penalty of the chain
// without anchors, which the best chain is always within: there is one pass, and what
// it leaves out are the anchors that are worse to get to than no chain at all. A lower
// bound leaves out a few more, but the pass that finds it takes longer than that saves.
//
// ChainX, which the paper starts from, had the same passes with another window: the
// anchors that begin at most as many bases before an anchor in the target as the bound
// is. An anchor that begins long before another one can end right before it, so that
// can leave out the anchor of the best chain. It is kept as ForwardChaining::CHAINX, for
// tests that show this.
//
// In the paper, the anchors that overlap an anchor are looked up by their diagonals,
// with one anchor at most per diagonal after anchors on one diagonal have been merged.
// Here all of them are tried, so nothing is merged.
std::pair<std::vector<Ranges>, ChainScore>
chain_forward_ranges(const SeqIndex &target_idx,
                     const SeqIndex &query_idx,
                     std::string_view target,
                     std::string_view query,
                     const std::vector<Ranges> &ranges,
                     const ChainScoreModel &chain_score_model,
                     size_t nthreads,
                     bool show_progress,
                     ForwardChaining method,
                     ChainPenalty first_bound) {
    const size_t npos = nidx;
    const size_t num_threads = std::max<size_t>(nthreads, 1);
    const ChainPenalty inf = std::numeric_limits<ChainPenalty>::infinity();

    // the forward anchors and the two endpoints, in the order of their target ends
    std::vector<Ranges> anchors;
    anchors.reserve(ranges.size() + 2);
    for (const Ranges &range : ranges) {
        if (!range.qorientation)
            anchors.emplace_back(range);
    }

    anchors.emplace_back(0, 0, false, 0, 0, false);
    anchors.emplace_back(target.size(), target.size(), false, query.size(), query.size(), false);
    std::sort(anchors.begin(), anchors.end());
    const size_t size = anchors.size();
    assert(!anchors[0].rend && !anchors[0].qend);
    assert(anchors.back().rbegin == static_cast<SOffset>(target.size())
            && anchors.back().qbegin == static_cast<SOffset>(query.size()));

    // the steps between the anchors and their penalties, and the lookups
    ChainLookup lookup(target_idx, query_idx, target, query, chain_score_model, anchors);

    // Neither the penalty of a gap nor that of a stretch gets less with more bases if
    // none of what a gap has at least is negative, and if no stretch has less than a
    // shorter one. Otherwise there is no window, and all anchors are tried
    bool has_window = chain_score_model.get_gap_penalty_base() >= 0 && chain_score_model.get_gap_penalty_slope() >= 0
                        && chain_score_model.h >= 0 && chain_score_model.get_mismatch_penalty_slope() >= 0;
    for (size_t len = 1; has_window && len < chain_score_model.est_mismatches.size() + 2; ++len) {
        has_window = chain_score_model.get_mismatch_penalty(len) >= chain_score_model.get_mismatch_penalty(len - 1);
    }

    // No step from an anchor that ends dist bases before another one begins in the
    // target has a penalty of less than this. If the two overlap in the query, the gap
    // is longer than dist. If not, then at least half of the dist bases are in the
    // unanchored stretch, or at least half of them are in the gap
    auto get_min_penalty = [&](SOffset dist) -> ChainPenalty {
        const SOffset half = (dist + 1) / 2;
        return std::min(chain_score_model.get_gap_penalty(half), chain_score_model.get_mismatch_penalty(half));
    };

    // the most that two such anchors can be apart for a penalty of at most bound
    auto get_max_dist = [&](ChainPenalty bound) -> SOffset {
        if (!has_window)
            return target.size();

        SOffset begin = 0;
        SOffset end = target.size();
        while (begin < end) {
            const SOffset mid = begin + (end - begin + 1) / 2;
            if (get_min_penalty(mid) <= bound) {
                begin = mid;
            } else {
                end = mid - 1;
            }
        }

        return begin;
    };

    // The first bound: one and a half times what the target bases would have as a
    // penalty if the ones that no anchor has were in unanchored stretches and the others
    // in anchors, as the paper has it for a penalty of one per base that no anchor has.
    // Then four times as much each time
    const ChainPenalty ramp_up = 4;
    ChainPenalty bound = 100;
    {
        SOffset covered_end = 0;
        SOffset num_uncovered = 0;
        ChainPenalty covered_penalty = 0;
        std::vector<std::pair<SOffset, SOffset>> spans;
        spans.reserve(size);
        for (const Ranges &anchor : anchors) {
            spans.emplace_back(anchor.rbegin, anchor.rend);
        }

        std::sort(spans.begin(), spans.end());
        for (const auto &[rbegin, rend] : spans) {
            num_uncovered += std::max<SOffset>(rbegin - covered_end, 0);
            if (rend > covered_end)
                covered_penalty += lookup.get_match_penalty(std::max(rbegin, covered_end), rend);

            covered_end = std::max(covered_end, rend);
        }

        bound = std::max<ChainPenalty>(bound, 1.5L * (chain_score_model.get_mismatch_penalty(num_uncovered) + covered_penalty));
    }

    // the least penalty of a chain up to each anchor, and the anchor before it in that
    // chain. Of the anchors that give the same penalty, the nearest one is kept
    struct Best {
        ChainPenalty penalty;
        size_t last;
    };

    std::vector<Best> bests(size);
    auto is_better = [](const Best &a, const Best &b) {
        return a.penalty < b.penalty || (a.penalty == b.penalty && a.last != nidx && (b.last == nidx || a.last > b.last));
    };

    // The anchor i after the anchor j, if that step has a penalty of at most
    // max_penalty. This is the penalty of the chain then, or inf if i cannot follow j
    auto try_step = [&](size_t j, size_t i, ChainPenalty max_penalty, Best &best) {
        if (bests[j].penalty == inf)
            return inf;

        const ChainStep step = lookup.get_step(anchors[j], anchors[i]);
        if (step.left < 0)
            return inf;

        const ChainPenalty penalty = lookup.get_penalty(step);
        assert(!has_window || anchors[j].rend > anchors[i].rbegin
                || penalty >= get_min_penalty(anchors[i].rbegin - anchors[j].rend));

        const Best next{ bests[j].penalty + penalty, j };
        if (penalty <= max_penalty && is_better(next, best))
            best = next;

        return next.penalty;
    };

    // one pass over the anchors for a bound. Without one, all anchors before each one
    // are tried
    const size_t min_parallel_steps = size_t(1) << 14;
    std::vector<Best> thread_bests(num_threads);

    // each pass has its own progress bar, which shows at most 20 characters of this
    size_t num_passes = 0;
    auto get_pass_name = [&]() { return "Fwd chaining pass " + std::to_string(++num_passes); };
    enum class Window { NONE, BY_END, BY_START };
    auto chain_within = [&](ChainPenalty max_penalty, Window window) {
        // By their ends, the anchors are the ones that a step from can be within the
        // bound. By their starts, as in ChainX, the bound itself is taken as a number
        // of bases
        const SOffset max_dist = window == Window::BY_END ? get_max_dist(max_penalty)
            : window == Window::BY_START ? static_cast<SOffset>(std::min<ChainPenalty>(max_penalty, target.size()))
            : static_cast<SOffset>(target.size());
        auto is_in_window = [&](size_t j, size_t i) {
            return window != Window::BY_START || anchors[i].rbegin - anchors[j].rbegin <= max_dist;
        };

        std::fill(bests.begin(), bests.end(), Best{ inf, npos });
        bests[0].penalty = 0;

        ProgressBar progress_bar(size - 1, get_pass_name(), std::cerr, !show_progress);
        for (size_t i = 1; i < size; ++i) {
            ++progress_bar;
            Best best{ inf, npos };

            // right after the start
            if (is_in_window(0, i))
                try_step(0, i, max_penalty, best);

            // the anchors that end at most max_dist bases before this one begins in the
            // target, and the ones that end after that, which overlap it
            const size_t first = std::partition_point(anchors.begin() + 1, anchors.begin() + i,
                                                      [&](const Ranges &anchor) {
                                                          return anchor.rend < anchors[i].rbegin - max_dist;
                                                      }) - anchors.begin();
            if (i - first < min_parallel_steps || num_threads == 1) {
                for (size_t j = first; j < i; ++j) {
                    if (is_in_window(j, i))
                        try_step(j, i, max_penalty, best);
                }
            } else {
                std::fill(thread_bests.begin(), thread_bests.end(), Best{ inf, npos });
                #pragma omp parallel for num_threads(num_threads) schedule(static)
                for (size_t j = first; j < i; ++j) {
                    if (is_in_window(j, i))
                        try_step(j, i, max_penalty, thread_bests[omp_get_thread_num()]);
                }

                for (const Best &thread_best : thread_bests) {
                    if (is_better(thread_best, best))
                        best = thread_best;
                }
            }

            bests[i] = best;
        }
    };

    // One pass over the anchors for a bound, each after the best one of the anchors
    // before it, which are looked up in the order of the least penalty that a chain
    // through them can have. Only the chains of at most max_penalty are kept. The best
    // chain up to an anchor goes through the best one up to the anchor before it, which
    // does not have more, so for each anchor that a chain within the bound gets to, this
    // finds what it would find without a bound, and the others are left out
    ChainLookup::TreeRanges tree_ranges;
    auto chain_with_lookups = [&](ChainPenalty max_penalty) {
        std::fill(bests.begin(), bests.end(), Best{ inf, npos });
        bests[0].penalty = 0;
        lookup.clear();
        lookup.add(0, 0);

        ProgressBar progress_bar(size - 1, get_pass_name(), std::cerr, !show_progress);
        for (size_t i = 1; i < size; ++i) {
            ++progress_bar;
            Best best{ inf, npos };
            lookup.for_each_before(i, tree_ranges, [&](size_t j, ChainPenalty min_penalty) {
                if (min_penalty - ChainLookup::slack > std::min(best.penalty, max_penalty))
                    return false;

                const ChainPenalty penalty = try_step(j, i, inf, best);
                assert(penalty >= min_penalty - ChainLookup::slack);
                std::ignore = penalty;
                return true;
            });

            if (best.penalty > max_penalty)
                continue;

            bests[i] = best;
            lookup.add(i, best.penalty);
        }
    };

    // The passes with a bound that is raised until the chain is within it, which is
    // the best one then. The lookups start from the penalty of the chain without anchors
    const bool with_lookups = lookup.has_lookups() && method == ForwardChaining::LOOKUPS;
    if (first_bound > 0) {
        bound = first_bound;
    } else if (with_lookups) {
        bound = lookup.get_penalty(lookup.get_step(anchors.front(), anchors.back()));
    }

    auto chain_with_bounds = [&](const auto &chain_within_bound) {
        for (ChainPenalty max_penalty = bound; true; max_penalty *= ramp_up) {
            chain_within_bound(max_penalty);
            if (bests.back().penalty <= max_penalty)
                return;
        }
    };

    if (method == ForwardChaining::CHAINX) {
        chain_with_bounds([&](ChainPenalty max_penalty) { chain_within(max_penalty, Window::BY_START); });
    } else if (with_lookups) {
        chain_with_bounds(chain_with_lookups);
    } else {
        chain_with_bounds([&](ChainPenalty max_penalty) { chain_within(max_penalty, Window::BY_END); });
    }

    #ifndef NDEBUG
    // for few anchors, the passes with a bound and trying all anchors have to give the
    // same penalty as the lookups, and the lookups have to find the same for each anchor
    // that they kept as they do without a bound
    if (size <= 2048 && method != ForwardChaining::CHAINX) {
        const std::vector<Best> found = bests;
        auto is_same = [&]() {
            return std::abs(bests.back().penalty - found.back().penalty)
                    <= 1e-9L * std::max<ChainPenalty>(1, found.back().penalty);
        };

        if (lookup.has_lookups()) {
            chain_with_lookups(inf);
            for (size_t i = 0; i < size; ++i) {
                assert(bests[i].penalty < inf);
                assert(found[i].penalty == inf
                        || (found[i].penalty == bests[i].penalty && found[i].last == bests[i].last));
            }
        }

        chain_with_bounds([&](ChainPenalty max_penalty) { chain_within(max_penalty, Window::BY_END); });
        assert(is_same());
        chain_within(inf, Window::NONE);
        assert(is_same());
        bests = found;
    }
    #endif

    // The chain, from its end. What is returned with it as its score is its penalty,
    // negated, so that the chain with the higher score is still the better one. A chain
    // without anchors has the penalty of the step from one end of the sequences to the
    // other
    const ChainScore chain_score = -bests.back().penalty;
    std::vector<Ranges> chain;
    for (size_t i = size - 1; i != npos; i = bests[i].last) {
        chain.emplace_back(anchors[i]);
    }

    std::reverse(chain.begin(), chain.end());
    assert(chain.size() >= 2 && chain.front() == anchors.front());
    if (std::all_of(chain.begin(), chain.end(), [](const Ranges &anchor) { return !anchor.size(); }))
        chain.clear();

    return std::make_pair(std::move(chain), chain_score);
}

// The chain with the least penalty if it can have inversions.
//
// A chain goes from one end of the two sequences to the other through forward anchors.
// Between two forward anchors that follow each other in it, there can be an inversion:
// one or more inverted anchors that are in order in the target and in the reverse
// complement of the query. A forward anchor after another one has the penalty of that
// step, as in chain_forward_ranges(). An inversion between the forward anchors prev
// and next has:
//
// - the penalty of opening it and of each base of the query from where its last anchor
//   begins to where its first one ends,
// - the penalties of the steps between its anchors, which are steps between forward
//   anchors in the target and the reverse complement of the query,
// - the penalties of the gaps before and after it. These are either the ones that the
//   query is not inverted in: before it, the target from prev to its first anchor with
//   the query from prev to its last anchor, and after it, the target from its last
//   anchor to next with the query from its first anchor to next. Or the ones that the
//   query is inverted in too: before it, that target with the query from its first
//   anchor to next, and after it, that target with the query from prev to its last
//   anchor. The lesser of the two is taken.
//
// An anchor has its match penalty, for the bases of the target that are left of it. The
// forward anchors are not trimmed for an inversion, the inversion is trimmed for them:
// its first anchor at its start, by the bases that prev has of it in the target or next
// has of it in the query, and its last anchor at its end, by the bases that prev has of
// it in the query or next has of it in the target. What is trimmed off is in the gaps.
// What is left of the two has to be in order with the anchors next to them, so only the
// first anchor can be trimmed at its start and only the last one at its end.
//
// The forward anchors are gone through in the order of their target ends. All anchors
// that one can come after are before it, so their penalties are final: the best
// forward anchor before it is looked up, and then the inversions before it that can
// give less than that.
//
// What is looked at is limited from both sides. No chain with inversions has more than
// the best chain without them, which is found first, and what a chain has at least
// from each forward anchor to the end is found in a pass from the last one back. A
// forward anchor that a chain up to it has more for than that leaves is in no best
// chain and is left out, and an inversion before a forward anchor is only looked for
// if it can give less than that, too.
//
// An inversion between prev and next has at least the penalty of opening it plus what
// the unanchored bases of the target between the two have at least, which are all the
// ones that no inverted anchor has, and the same for the query. If the two are on
// different diagonals, it has more, see Bound. The sum over the bases before a position
// is known for all positions that an anchor begins or ends at, so each of these is the
// difference of something for prev and something for next, and what can come before
// next is looked up by its part of it, the one with the least first. Once that is not
// less than what next can have, nothing else can be better.
//
// With the query as it is in the gaps, the gap before an inversion does not depend on
// next and the gap after it does not depend on prev, so the chains of inverted anchors
// from each first anchor are shared by all forward anchors, see Row. With the query
// inverted in the gaps, each gap depends on both, so each pair of forward anchors is
// looked at, with the steps between the inverted anchors from the same rows.
//
// With more than one thread, what does not depend on each other is done at the same
// time: before the forward anchors are gone through, the chain without inversions, the
// two lookups and the bounds of the two sequences, and for a forward anchor, the rows
// before it and the pairs with it if there are many. The chain is the same for any
// number of threads.
static std::pair<std::vector<Ranges>, ChainScore>
chain_inverted_ranges(const SeqIndex &target_idx,
                      const SeqIndex &query_idx,
                      const SeqIndex &query_rc_idx,
                      std::string_view target,
                      std::string_view query,
                      std::string_view query_rc,
                      const std::vector<Ranges> &ranges,
                      const ChainScoreModel &chain_score_model,
                      size_t nthreads,
                      bool show_progress) {
    const size_t npos = nidx;
    const uint32_t none = std::numeric_limits<uint32_t>::max();
    const ChainPenalty inf = std::numeric_limits<ChainPenalty>::infinity();
    const SOffset target_len = target.size();
    const SOffset query_len = query.size();
    const size_t num_threads = std::max<size_t>(nthreads, 1);

    // What is started while num_running threads are at work is done on another thread
    // if there is one left, and when it is asked for if not
    auto get_launch = [&](size_t num_running) {
        return num_threads > num_running ? std::launch::async : std::launch::deferred;
    };

    // The penalty of the best chain without inversions, which no chain with inversions
    // has more than. It does not depend on anything here
    std::future<ChainPenalty> max_chain_penalty_found = std::async(get_launch(1), [&] {
        return -chain_forward_ranges(target_idx, query_idx, target, query, ranges, chain_score_model,
                                     nthreads, false).second;
    });

    // the forward anchors with the two endpoints, and the inverted anchors, each in the
    // order of their target ends
    std::vector<Ranges> fwd;
    std::vector<Ranges> inv;
    for (const Ranges &range : ranges) {
        (range.qorientation ? inv : fwd).emplace_back(range);
    }

    fwd.emplace_back(0, 0, false, 0, 0, false);
    fwd.emplace_back(target_len, target_len, false, query_len, query_len, false);
    std::sort(fwd.begin(), fwd.end());
    std::sort(inv.begin(), inv.end());
    const size_t num_fwd = fwd.size();
    const size_t num_inv = inv.size();
    assert(num_inv > 0 && num_inv < none);

    // the inverted anchors that are before each forward anchor in that order. The ones
    // between two forward anchors are from the number of the first to before that of the
    // second
    std::vector<size_t> inv_before(num_fwd);
    for (size_t f = 0; f < num_fwd; ++f) {
        inv_before[f] = std::lower_bound(inv.begin(), inv.end(), fwd[f]) - inv.begin();
    }

    // the inverted anchors in the target and the reverse complement of the query
    std::vector<Ranges> inv_rc;
    inv_rc.reserve(num_inv);
    for (const Ranges &r : inv) {
        inv_rc.emplace_back(r.rbegin, r.rend, false, query_len - r.qend, query_len - r.qbegin, false);
    }

    // The steps and their penalties. Forward anchors are added to fwd_lookup once
    // their penalty is final. The steps between the anchors of an inversion are the
    // ones between forward anchors in the target and the reverse complement of the query
    std::future<ChainLookup> inv_steps_found = std::async(get_launch(2), [&] {
        return ChainLookup(target_idx, query_rc_idx, target, query_rc, chain_score_model, inv_rc);
    });
    ChainLookup fwd_lookup(target_idx, query_idx, target, query, chain_score_model, fwd);
    const ChainLookup inv_steps = inv_steps_found.get();

    // the penalty of the gaps between the target from t_a to t_b and the query from q_a
    // to q_b, and the same if the query is inverted
    auto get_gap_penalty = [&](SOffset t_a, SOffset t_b, SOffset q_a, SOffset q_b) -> ChainPenalty {
        assert(0 <= t_a && t_a <= t_b && t_b <= target_len && 0 <= q_a && q_a <= q_b && q_b <= query_len);
        return fwd_lookup.get_penalty(ChainStep{ target.substr(t_a, t_b - t_a), query.substr(q_a, q_b - q_a), 0 });
    };

    auto get_inv_gap_penalty = [&](SOffset t_a, SOffset t_b, SOffset q_a, SOffset q_b) -> ChainPenalty {
        assert(0 <= t_a && t_a <= t_b && t_b <= target_len && 0 <= q_a && q_a <= q_b && q_b <= query_len);
        return inv_steps.get_penalty(ChainStep{ target.substr(t_a, t_b - t_a),
                                                query_rc.substr(query_len - q_b, q_b - q_a), 0 });
    };

    // the match penalty of the bases of the target from begin to before end, which are
    // in an anchor
    auto get_match_penalty = [&](SOffset begin, SOffset end) { return fwd_lookup.get_match_penalty(begin, end); };

    // The penalty of the step from the inverted anchor a to the inverted anchor b in an
    // inversion, if start_trim bases are trimmed off the start of a and end_trim bases
    // off the end of b, or inf if b cannot come after a then. What is left of the two
    // has to be in order. The gaps between them are the same as without the trims, and
    // the match penalty is for what is left of b
    auto get_inv_step_penalty = [&](size_t a, SOffset start_trim, size_t b, SOffset end_trim) -> ChainPenalty {
        Ranges from = inv_rc[a];
        Ranges to = inv_rc[b];
        from.rbegin += start_trim;
        from.qbegin += start_trim;
        to.rend -= end_trim;
        to.qend -= end_trim;
        assert(from.rbegin < from.rend && to.rbegin < to.rend);
        const ChainStep step = inv_steps.get_step(from, to);
        if (step.left <= 0)
            return inf;

        return inv_steps.get_penalty(step) + chain_score_model.get_inv_penalty(inv[a].qbegin - inv[b].qbegin, false);
    };

    // whether an inversion that starts with the inverted anchor start can come after the
    // forward anchor prev at all
    auto can_open = [](const Ranges &prev, const Ranges &start) {
        return !prev.size() || (prev.rbegin < start.rbegin && prev.rend < start.rend
                                    && prev.qbegin < start.qbegin && prev.qend < start.qend);
    };

    // What the forward anchors prev and next trim off the inverted anchor r if it is
    // the first anchor of an inversion between them, and if it is the last one, and
    // whether it can be each of these
    struct Trims {
        SOffset start = 0;
        SOffset end = 0;
        bool can_start = false;
        bool can_end = false;
    };

    auto get_trims = [&](const Ranges &prev, const Ranges &next, const Ranges &r) {
        Trims trims;
        const SOffset len = r.size();
        trims.start = std::max<SOffset>({ prev.rend - r.rbegin, r.qend - next.qbegin, 0 });
        trims.end = std::max<SOffset>({ prev.qend - r.qbegin, r.rend - next.rbegin, 0 });

        // the query has to advance from the first anchor to next, and the target from
        // the last one
        trims.can_start = trims.start < len && can_open(prev, r)
                            && (!next.size() || (r.qend < next.qend && r.qbegin < next.qbegin));
        trims.can_end = trims.end < len && (!next.size() || (r.rbegin < next.rbegin && r.rend < next.rend));
        return trims;
    };

    // the penalty of the gap before an inversion between prev and next with the query
    // inverted in the gaps, of which the first anchor is first, trimmed by start_trim
    // bases, and that of the gap after it, of which the last one is last, trimmed by
    // end_trim bases
    auto get_inv_start_penalty = [&](const Ranges &prev, const Ranges &next, const Ranges &first,
                                     SOffset start_trim) -> ChainPenalty {
        return get_inv_gap_penalty(prev.rend, first.rbegin + start_trim, first.qend - start_trim, next.qbegin);
    };

    auto get_inv_end_penalty = [&](const Ranges &prev, const Ranges &next, const Ranges &last,
                                   SOffset end_trim) -> ChainPenalty {
        return get_inv_gap_penalty(last.rend - end_trim, next.rbegin, prev.qend, last.qbegin + end_trim);
    };

    // The least that the bases before each position that an anchor begins or ends at
    // have if they are unanchored: all of them, the ones that no inverted anchor has,
    // and the ones that no anchor has at all. A step has at least the sum of this over
    // the bases of its target gap, and at least the sum over the bases of its query
    // gap, but not the two together.
    //
    // A base of a stretch has stretch_rate at least. The bases that are gapped in a
    // step are a run of bases of one sequence, which has at least run_base plus the
    // sum of ChainLookup::get_min_run_rate() over them. So a run has at least a given
    // rate per base, less something for each of its bases that is nothing for most of
    // them, see set_bounds(). With stretch_rate as that rate, a base has that less its
    // part whether it is gapped or not, which is what the three above are sums of.
    //
    // run_rate is a rate that is not below that, and runs is the sum of what the bases
    // before a position take off it: a run from a to before b has run_rate per base at
    // least, less what runs is at b over what it is at a. For the query, a run can be
    // one of the query or of its reverse complement, and all of this holds for both
    struct Bound {
        ChainPenalty all = 0;
        ChainPenalty uncovered = 0;
        ChainPenalty free = 0;
        ChainPenalty runs = 0;
    };

    struct AnchorBounds {
        Bound t_begin;
        Bound t_end;
        Bound q_begin;
        Bound q_end;
    };

    const ChainPenalty stretch_rate = fwd_lookup.get_min_stretch_rate();
    const ChainPenalty run_base = fwd_lookup.get_min_run_base();
    const ChainPenalty run_rate = std::max(stretch_rate, fwd_lookup.get_min_run_rate());

    std::vector<AnchorBounds> fwd_bounds(num_fwd);
    std::vector<AnchorBounds> inv_bounds(num_inv);
    {
        // For a rate: by how much the bases so far are short of it in all, which goes
        // up and down, and a value that follows this. It is never above it and never
        // below it by more than run_base, and only moves if it has to. A run from a to
        // before b has the rate per base, less what the first is at b over what it is
        // at a, plus run_base, and the second rises by at least that less run_base
        // between the two. So the run has the rate per base less what the second
        // rises by at each of its bases, which is never more than the rate
        struct Walk {
            ChainPenalty short_by = 0;
            ChainPenalty follower = 0;
        };

        // what the value that follows rises by at a base that is short of the rate by
        // short_by
        auto get_rise = [&](Walk &walk, ChainPenalty short_by) -> ChainPenalty {
            walk.short_by += short_by;
            ChainPenalty rise = 0;
            if (walk.follower < walk.short_by - run_base) {
                rise = walk.short_by - run_base - walk.follower;
                walk.follower = walk.short_by - run_base;
            } else if (walk.follower > walk.short_by) {
                walk.follower = walk.short_by;
            }

            return rise;
        };

        // One pass over the positions of a sequence that is read in num_ways ways,
        // with the anchors that are inverted and all anchors, each in the order of
        // where they begin. get_run_rate gives what a base has if it is gapped
        using Slots = std::vector<std::pair<SOffset, Bound*>>;
        using Spans = std::vector<std::pair<SOffset, SOffset>>;
        auto set_bounds = [&](SOffset len, Slots &slots, Spans &inv_spans, Spans &spans, size_t num_ways,
                              const auto &get_run_rate) {
            std::sort(slots.begin(), slots.end());
            std::sort(inv_spans.begin(), inv_spans.end());
            std::sort(spans.begin(), spans.end());
            Bound bound;
            SOffset inv_end = 0;
            SOffset covered_end = 0;
            auto slot = slots.begin();
            auto inv_span = inv_spans.begin();
            auto span = spans.begin();
            std::array<Walk, 2> stretch_walks;
            std::array<Walk, 2> run_walks;
            assert(num_ways <= stretch_walks.size());
            for (SOffset pos = 0; slot != slots.end(); ++pos) {
                for (; slot != slots.end() && slot->first == pos; ++slot) {
                    *slot->second = bound;
                }

                if (pos >= len)
                    break;

                for (; inv_span != inv_spans.end() && inv_span->first <= pos; ++inv_span) {
                    inv_end = std::max(inv_end, inv_span->second);
                }

                for (; span != spans.end() && span->first <= pos; ++span) {
                    covered_end = std::max(covered_end, span->second);
                }

                ChainPenalty unanchored = stretch_rate;
                for (size_t way = 0; way < num_ways; ++way) {
                    const ChainPenalty rate = get_run_rate(way, pos);
                    assert(rate >= 0);
                    unanchored = std::min(unanchored,
                                          stretch_rate - get_rise(stretch_walks[way], stretch_rate - rate));
                    bound.runs += get_rise(run_walks[way], run_rate - rate);
                }

                unanchored = std::max<ChainPenalty>(unanchored, 0);
                bound.all += unanchored;
                if (pos >= inv_end)
                    bound.uncovered += unanchored;

                if (pos >= covered_end)
                    bound.free += unanchored;
            }

            assert(slot == slots.end());
        };

        Slots t_slots;
        Slots q_slots;
        Spans t_inv_spans;
        Spans q_inv_spans;
        Spans t_spans;
        Spans q_spans;
        for (size_t f = 0; f < num_fwd; ++f) {
            t_slots.emplace_back(fwd[f].rbegin, &fwd_bounds[f].t_begin);
            t_slots.emplace_back(fwd[f].rend, &fwd_bounds[f].t_end);
            q_slots.emplace_back(fwd[f].qbegin, &fwd_bounds[f].q_begin);
            q_slots.emplace_back(fwd[f].qend, &fwd_bounds[f].q_end);
            t_spans.emplace_back(fwd[f].rbegin, fwd[f].rend);
            q_spans.emplace_back(fwd[f].qbegin, fwd[f].qend);
        }

        for (size_t x = 0; x < num_inv; ++x) {
            t_slots.emplace_back(inv[x].rbegin, &inv_bounds[x].t_begin);
            t_slots.emplace_back(inv[x].rend, &inv_bounds[x].t_end);
            q_slots.emplace_back(inv[x].qbegin, &inv_bounds[x].q_begin);
            q_slots.emplace_back(inv[x].qend, &inv_bounds[x].q_end);
            t_inv_spans.emplace_back(inv[x].rbegin, inv[x].rend);
            q_inv_spans.emplace_back(inv[x].qbegin, inv[x].qend);
            t_spans.emplace_back(inv[x].rbegin, inv[x].rend);
            q_spans.emplace_back(inv[x].qbegin, inv[x].qend);
        }

        // the two sequences have nothing in common
        std::future<void> query_bounds_set = std::async(get_launch(2), [&] {
            set_bounds(query_len, q_slots, q_inv_spans, q_spans, 2, [&](size_t way, SOffset) {
                return way ? inv_steps.get_min_run_rate() : fwd_lookup.get_min_run_rate();
            });
        });
        set_bounds(target_len, t_slots, t_inv_spans, t_spans, 1, [&](size_t, SOffset) {
            return fwd_lookup.get_min_run_rate();
        });
        query_bounds_set.get();
    }

    // the least that the bases from one position to a later one have, which is nothing
    // if the second one is not later
    auto get_min_between = [](ChainPenalty from, ChainPenalty to) { return std::max<ChainPenalty>(to - from, 0); };

    // a bound can be above what it is a bound of by rounding, but not by more than this
    const ChainPenalty slack = ChainLookup::slack;

    // no inversion has less than the penalty of opening one
    const ChainPenalty min_open_penalty = chain_score_model.get_inv_penalty(0, true);

    // A forward anchor after an inversion is not trimmed, so the inversion has its
    // match penalty after it
    auto get_fwd_penalty = [&](size_t f) { return get_match_penalty(fwd[f].rbegin, fwd[f].rend); };

    // The last anchor of an inversion can be trimmed at its end, which takes the match
    // penalty of what is trimmed off it from the penalty of a chain up to it. This is
    // the most that this can be
    ChainPenalty max_end_penalty = 0;
    for (const Ranges &r : inv) {
        max_end_penalty = std::max(max_end_penalty, get_match_penalty(r.rbegin, r.rend));
    }

    // Most of the inverted anchors between two forward anchors in the target are not
    // between them in the query. So that these are not gone through, the inverted
    // anchors are also kept in the order of where they begin in the query: for each
    // power of two, the ones of each block of that many in the order of their target
    // ends
    std::vector<std::vector<uint32_t>> inv_by_query;
    SOffset max_inv_len = 0;
    {
        auto begins_before = [&](uint32_t a, uint32_t b) {
            return std::make_pair(inv[a].qbegin, a) < std::make_pair(inv[b].qbegin, b);
        };
        std::vector<uint32_t> blocks(num_inv);
        std::iota(blocks.begin(), blocks.end(), 0);
        inv_by_query.emplace_back(blocks);
        for (size_t width = 2; width / 2 < num_inv; width *= 2) {
            const std::vector<uint32_t> &halves = inv_by_query.back();
            for (size_t begin = 0; begin < num_inv; begin += width) {
                const size_t mid = std::min(begin + width / 2, num_inv);
                const size_t end = std::min(begin + width, num_inv);
                std::merge(halves.begin() + begin, halves.begin() + mid, halves.begin() + mid, halves.begin() + end,
                           blocks.begin() + begin, begins_before);
            }

            inv_by_query.emplace_back(blocks);
        }

        for (const Ranges &r : inv) {
            max_inv_len = std::max<SOffset>(max_inv_len, r.size());
        }
    }

    // Whether is_it holds for one of the inverted anchors from begin to before end that
    // begins in the query at q_begin or after it and before q_end. They are tried in
    // no order, up to the first that it holds for
    auto any_inv_within = [&](size_t begin, size_t end, SOffset q_begin, SOffset q_end, const auto &is_it) {
        while (begin < end) {
            // the largest block that begins here and does not go past end
            size_t level = begin ? std::min<size_t>(std::countr_zero(begin), inv_by_query.size() - 1)
                                 : inv_by_query.size() - 1;
            while ((static_cast<size_t>(1) << level) > end - begin) {
                --level;
            }

            const auto first = inv_by_query[level].begin() + begin;
            const auto last = first + (static_cast<size_t>(1) << level);
            for (auto it = std::partition_point(first, last, [&](uint32_t x) { return inv[x].qbegin < q_begin; });
                    it != last && inv[*it].qbegin < q_end; ++it) {
                if (is_it(*it))
                    return true;
            }

            begin += static_cast<size_t>(1) << level;
        }

        return false;
    };

    // calls callback for each of them
    auto for_each_inv_within = [&](size_t begin, size_t end, SOffset q_begin, SOffset q_end, const auto &callback) {
        any_inv_within(begin, end, q_begin, q_end, [&](uint32_t x) {
            callback(x);
            return false;
        });
    };

    // What the unanchored bases of one sequence between two positions have at least if
    // num_gapped of them or more are gapped, in runs between the two: these have
    // run_rate per base less what runs rises by between the two, which is runs, and the
    // others have what a base of a stretch has at least, where unanchored is what all
    // of them have at least without this
    auto get_min_gapped = [&](SOffset num_gapped, ChainPenalty runs, ChainPenalty unanchored) {
        return run_rate * num_gapped - runs + std::max<ChainPenalty>(unanchored - stretch_rate * num_gapped, 0);
    };

    // What a step from the forward anchor a to the forward anchor b has at least, and
    // what an inversion between the two has at least on top of opening it: the
    // unanchored bases of the target between them, and those of the query, which for
    // an inversion are the ones that no inverted anchor has. And if the query advances
    // by more bases than the target from one to the other, at least that many more of
    // its bases are gapped, in runs between the two, each of which has run_rate per
    // base less what runs says. The other unanchored bases of the query have what a
    // base of a stretch has at least. The same holds for the target if it advances by
    // more. b can be trimmed in a step, so the runs of a step are before where it ends
    struct MinStep {
        ChainPenalty forward;
        ChainPenalty inverted;
    };

    auto get_min_step = [&](size_t a, size_t b) {
        const AnchorBounds &from = fwd_bounds[a];
        const AnchorBounds &to = fwd_bounds[b];
        const SOffset diff = (fwd[b].qend - fwd[b].rend) - (fwd[a].qend - fwd[a].rend);
        const ChainPenalty t_all = get_min_between(from.t_end.all, to.t_begin.all);
        const ChainPenalty q_all = get_min_between(from.q_end.all, to.q_begin.all);
        const ChainPenalty t_uncovered = get_min_between(from.t_end.uncovered, to.t_begin.uncovered);
        const ChainPenalty q_uncovered = get_min_between(from.q_end.uncovered, to.q_begin.uncovered);
        MinStep min_step{ std::max(t_all, q_all), std::max(t_uncovered, q_uncovered) };
        if (diff) {
            const ChainPenalty runs = diff > 0 ? to.q_end.runs - from.q_end.runs : to.t_end.runs - from.t_end.runs;
            const ChainPenalty runs_between = diff > 0 ? get_min_between(from.q_end.runs, to.q_begin.runs)
                                                       : get_min_between(from.t_end.runs, to.t_begin.runs);
            min_step.forward = std::max(min_step.forward,
                                        get_min_gapped(std::abs(diff), runs, diff > 0 ? q_all : t_all));
            min_step.inverted = std::max(min_step.inverted,
                                         get_min_gapped(std::abs(diff), runs_between,
                                                        diff > 0 ? q_uncovered : t_uncovered));
        }

        return min_step;
    };

    // No chain with inversions has more than the best chain without them has, so a
    // forward anchor is only of use if a chain up to it and on to the end can have that
    // or less. What a chain has at least from a forward anchor to the end is found
    // for all of them from the last one back: the least over the forward anchors
    // after it of what that one has to the end, plus the penalty of the step to it,
    // or what an inversion between the two has at least, if there is an inverted anchor
    // that can be in one. So each forward anchor has a penalty above which no chain
    // through it is the best one. It is left out if it has more, and an inversion
    // before it is only looked for if it can give that or less.
    //
    // The forward anchors after one are gone through in the order of their target
    // ends, up to where the target bases in between that no inverted anchor has rule
    // out all further ones. One that a chain up to it has too much for already, by
    // the bases that are gapped and the ones that no anchor has, has none after it.
    //
    // A step or an inversion from an anchor to a later one has at least the
    // difference of what the two have to the end here, so if an anchor is not left
    // out, then neither are the anchors of the best chain up to it, and its penalty
    // is the least one.
    std::vector<ChainPenalty> max_useful(num_fwd, -inf);
    {
        const ChainPenalty max_chain_penalty = max_chain_penalty_found.get();
        assert(max_chain_penalty >= 0);

        // with what rounding can add to the sums
        const ChainPenalty max_total = max_chain_penalty * (1 + 1e-9L) + slack;

        // whether an inverted anchor can be in an inversion between two forward anchors
        auto has_inv_between = [&](size_t a, size_t b) {
            return any_inv_within(inv_before[a], inv_before[b], fwd[a].qend - max_inv_len + 1, fwd[b].qbegin,
                                  [&](uint32_t x) {
                return inv[x].qend > fwd[a].qend && inv[x].rbegin < fwd[b].rbegin;
            });
        };

        // What a chain has at least from each forward anchor to the end, and for the
        // anchors from each one on, the least of that plus what the target bases
        // before where the anchor begins have that no inverted anchor has
        std::vector<ChainPenalty> min_to_end(num_fwd, inf);
        std::vector<ChainPenalty> min_from(num_fwd, inf);
        min_to_end[num_fwd - 1] = 0;
        min_from[num_fwd - 1] = fwd_bounds[num_fwd - 1].t_begin.uncovered;
        for (size_t f = num_fwd - 1; f-- > 0; ) {
            const AnchorBounds &bounds = fwd_bounds[f];
            const SOffset diff = fwd[f].qend - fwd[f].rend;
            const ChainPenalty min_before = std::max({
                bounds.t_begin.free,
                bounds.q_begin.free,
                diff > 0 ? run_rate * diff - bounds.q_end.runs : run_rate * -diff - bounds.t_end.runs
            });

            // the most that is of use, then the least so far
            ChainPenalty best = max_total - min_before;
            bool found = false;
            for (size_t b = f + 1; b < num_fwd; ++b) {
                if (min_from[b] - bounds.t_end.uncovered - slack > best)
                    break;

                if (min_to_end[b] == inf)
                    continue;

                const MinStep min_step = get_min_step(f, b);
                if (min_to_end[b] + min_step.forward - slack <= best) {
                    const ChainStep step = fwd_lookup.get_step(fwd[f], fwd[b]);
                    if (step.left >= 0 && min_to_end[b] + fwd_lookup.get_penalty(step) <= best) {
                        best = min_to_end[b] + fwd_lookup.get_penalty(step);
                        found = true;
                    }
                }

                const ChainPenalty inverted = min_to_end[b] + min_open_penalty + min_step.inverted
                                                + get_fwd_penalty(b);
                if (inverted <= best && fwd[f].rend < fwd[b].rbegin && fwd[f].qend < fwd[b].qbegin
                        && has_inv_between(f, b)) {
                    best = inverted;
                    found = true;
                }
            }

            if (found) {
                min_to_end[f] = best;
                max_useful[f] = max_total - best;
            }

            min_from[f] = std::min(min_from[f + 1], bounds.t_begin.uncovered + min_to_end[f]);
        }

        max_useful[num_fwd - 1] = max_total;
    }

    // The least penalty of a chain up to each forward anchor, the forward anchor before
    // it in that chain, and the anchors of the inversion between the two, from its last
    // one to its first one, if there is one. Of the forward anchors that give the same
    // penalty without an inversion, the nearest one is kept, and an inversion is only
    // kept if it gives less than that. A forward anchor that is left out has none
    struct Best {
        ChainPenalty penalty;
        size_t last;
        std::vector<uint32_t> inv;
    };

    std::vector<Best> bests(num_fwd, Best{ inf, npos, {} });
    bests[0].penalty = 0;

    // The inversions with the query as it is in the gaps are not looked for between
    // one pair of forward anchors at a time. The gap before such an inversion is
    // between the target up to its first anchor and the query up to its last one, so
    // it does not depend on the forward anchor after it. The gap after it, between the
    // target from its last anchor and the query from its first one, does not depend
    // on the forward anchor before it, and the steps between its anchors depend on
    // neither.
    //
    // So the chains of inverted anchors from one first anchor are a row that all
    // forward anchors share: the least penalty from opening the inversion up to each
    // anchor that can come after the first one. For a first and a last anchor, the
    // best forward anchor before them is looked up once, as it is for a forward anchor,
    // for the position at which the gap before the inversion ends. A forward anchor
    // after them only adds its gap to that. A row is built as far as the forward
    // anchors that look at it need it: up to the inverted anchors before them, and up
    // to the penalty below which an inversion can still be of use to them. If a later
    // one needs a higher penalty, the row is built again from its first anchor.
    //
    // What is trimmed off the first and the last anchor is what the two forward
    // anchors take of them, see get_trims(). The first anchor of a row that all
    // forward anchors share is not trimmed. If the forward anchor after trims the last
    // anchor, the gap before ends later in the query, and the forward anchor before
    // is looked up for that. The forward anchors before that trim it more are the ones
    // that end inside it in the query, and are tried one by one. For each forward
    // anchor that ends inside a first anchor in the target, there is a row with that
    // trimmed off it, which is for that forward anchor before only. And for a forward
    // anchor that begins inside a first anchor in the query, a row with that trimmed
    // off is built for that forward anchor after alone.
    //
    // An anchor of a row: which one it is, the anchor of the row before it in the
    // chain with the least penalty, and that penalty. And for the inversions that it
    // is the last anchor of without being trimmed: the least penalty of a chain up to
    // the gap before them, with that gap, and its last forward anchor. before is
    // negative as long as this has not been looked up
    struct RowAnchor {
        uint32_t x;
        uint32_t last;
        ChainPenalty penalty;
        ChainPenalty before;
        size_t prev;
    };

    // A row: its first anchor, what is trimmed off the start of that, and the forward
    // anchor before if it is for one only. The least penalty that a chain up to the
    // gap before can have with that gap, by the target. The least that a chain through
    // the row can have by the query, without the bases before the forward anchor
    // after, and the same by each sequence with the bases that are gapped, see
    // get_shifts(). The penalty up to which it was built, and what that penalty less
    // get_row_shift() was at most, the inverted anchor up to before which it was built,
    // and its anchors, in their order
    struct Row {
        uint32_t first = 0;
        SOffset trim = 0;
        size_t prev = nidx;
        ChainPenalty min_before = 0;
        ChainPenalty min_by_query = 0;
        ChainPenalty min_by_target_shift = 0;
        ChainPenalty min_by_query_shift = 0;
        ChainPenalty max_penalty = 0;
        ChainPenalty max_shifted = 0;
        size_t end = 0;
        std::vector<RowAnchor> anchors;
    };

    // for each of some elements, the numbers of the ones that go with it
    struct Lists {
        std::vector<size_t> begins;
        std::vector<uint32_t> items;

        // from pairs of an element and one that goes with it
        Lists(size_t size, std::vector<std::pair<uint32_t, uint32_t>> &pairs) : begins(size + 1) {
            std::sort(pairs.begin(), pairs.end());
            items.reserve(pairs.size());
            for (const auto &[element, item] : pairs) {
                ++begins[element + 1];
                items.emplace_back(item);
            }

            std::partial_sum(begins.begin(), begins.end(), begins.begin());
        }

        std::span<const uint32_t> operator[](size_t element) const {
            return { items.data() + begins[element], begins[element + 1] - begins[element] };
        }
    };

    // The forward anchors that trim an inverted anchor: the ones that end inside it in
    // the target, each with a row for it as the first anchor, the ones that end inside
    // it in the query, which trim it as the last anchor of an inversion after them, and
    // the ones that begin inside it in the query, which trim it as the first anchor of
    // an inversion before them
    assert(num_fwd < none);
    std::vector<Row> prev_rows;
    std::vector<std::pair<uint32_t, uint32_t>> row_pairs;
    std::vector<std::pair<uint32_t, uint32_t>> last_pairs;
    std::vector<std::pair<uint32_t, uint32_t>> first_pairs;
    {
        std::vector<std::pair<SOffset, uint32_t>> by_qend;
        std::vector<std::pair<SOffset, uint32_t>> by_qbegin;
        for (size_t f = 0; f < num_fwd; ++f) {
            if (fwd[f].size()) {
                by_qend.emplace_back(fwd[f].qend, f);
                by_qbegin.emplace_back(fwd[f].qbegin, f);
            }
        }

        std::sort(by_qend.begin(), by_qend.end());
        std::sort(by_qbegin.begin(), by_qbegin.end());
        auto for_each_inside = [&](const auto &by_pos, SOffset begin, SOffset end, const auto &callback) {
            for (auto it = std::upper_bound(by_pos.begin(), by_pos.end(), std::make_pair(begin, none));
                    it != by_pos.end() && it->first < end; ++it) {
                callback(it->second);
            }
        };

        for (size_t x = 0; x < num_inv; ++x) {
            const Ranges &r = inv[x];
            const size_t begin = std::partition_point(fwd.begin(), fwd.end(), [&](const Ranges &anchor) {
                return anchor.rend <= r.rbegin;
            }) - fwd.begin();
            for (size_t f = begin; f < num_fwd && fwd[f].rend < r.rend; ++f) {
                if (fwd[f].size() && can_open(fwd[f], r)) {
                    row_pairs.emplace_back(f, prev_rows.size());
                    Row &row = prev_rows.emplace_back();
                    row.first = x;
                    row.trim = fwd[f].rend - r.rbegin;
                    row.prev = f;
                }
            }

            for_each_inside(by_qend, r.qbegin, r.qend, [&](uint32_t f) { last_pairs.emplace_back(x, f); });
            for_each_inside(by_qbegin, r.qbegin, r.qend, [&](uint32_t f) { first_pairs.emplace_back(f, x); });
        }
    }

    const Lists rows_of_prev(num_fwd, row_pairs);
    const Lists prevs_in_last(num_inv, last_pairs);
    const Lists firsts_at_next(num_fwd, first_pairs);

    // The rows that all forward anchors share, one for each inverted anchor, and the
    // one that is built for a forward anchor after alone. A row can be looked at once
    // the forward anchors that can be before it are final: the ones before num_rows of
    // the first, and the ones of prev_rows of which the forward anchor is. These are
    // in a tree each, with what the target bases before where their first anchor ends
    // have if no inverted anchor has them, less the least that a chain up to there has
    std::vector<Row> rows(num_inv);
    size_t num_rows = 0;
    Row next_row;
    MaxTree<ChainPenalty> row_tree(num_inv);
    MaxTree<ChainPenalty> prev_row_tree(prev_rows.size());
    ChainLookup::TreeRanges row_ranges;
    ChainLookup::TreeRanges tree_ranges;

    // If the query advances by more bases than the target from a forward anchor to a
    // later one, at least that many more bases of the query are gapped between the two
    // than of the target, whatever is between them. A base that is gapped has run_rate
    // and not stretch_rate, less what runs says, so that is on top of what the
    // unanchored bases of the query between the two have. It is the difference of
    // something for the second anchor and something for the first, which is the first
    // of these two, and it is never more than there is if the target advances by more.
    // The second is the same for the target
    struct Shifts {
        ChainPenalty query;
        ChainPenalty target;
    };

    auto get_shifts = [&](size_t f, bool at_end) {
        const AnchorBounds &bounds = fwd_bounds[f];
        const ChainPenalty shift = (run_rate - stretch_rate) * (fwd[f].qend - fwd[f].rend);
        return Shifts{ shift - (at_end ? bounds.q_end : bounds.q_begin).runs,
                       -shift - (at_end ? bounds.t_end : bounds.t_begin).runs };
    };

    // For the forward anchors up to each one that are not left out: the most that the
    // query bases before where one ends have that no inverted anchor has, less its
    // penalty, and the same less its shift
    struct MaxByQuery {
        ChainPenalty plain;
        ChainPenalty shift;
    };

    std::vector<MaxByQuery> max_by_query(num_fwd, MaxByQuery{ -inf, -inf });

    // The forward anchors that are not left out, with what the target bases before
    // where one ends have, less its penalty. The gap before an inversion has the
    // target up to its first anchor, and the forward anchor before ends before that
    // anchor in both sequences, so these are looked up among the ones that end before
    // a position in the target and before one in the query
    std::vector<SOffset> fwd_qends(num_fwd);
    std::vector<uint32_t> qend_ranks(num_fwd);
    std::vector<uint32_t> by_qend(num_fwd);
    std::iota(by_qend.begin(), by_qend.end(), 0);
    std::sort(by_qend.begin(), by_qend.end(), [&](uint32_t a, uint32_t b) {
        return std::make_pair(fwd[a].qend, a) < std::make_pair(fwd[b].qend, b);
    });
    for (size_t rank = 0; rank < num_fwd; ++rank) {
        fwd_qends[rank] = fwd[by_qend[rank]].qend;
        qend_ranks[by_qend[rank]] = rank;
    }

    MaxTree2D<ChainPenalty> before_tree(by_qend);
    MaxTree2D<ChainPenalty> before_shift_tree(by_qend);
    ChainLookup::TreeRanges before_ranges;

    // how many of the first num forward anchors end before or at a target position
    auto get_num_before = [&](size_t num, SOffset pos) -> size_t {
        return std::partition_point(fwd.begin(), fwd.begin() + num, [&](const Ranges &anchor) {
            return anchor.rend <= pos;
        }) - fwd.begin();
    };

    // The least that a chain up to the gap before an inversion has with that gap, by
    // the target, if the gap ends at t in the target and before q in the query. The
    // forward anchor before is among the first num_final, which are final. It is inf
    // if there is none
    auto get_min_before = [&](const MaxTree2D<ChainPenalty> &tree, size_t num_final, SOffset t, ChainPenalty t_all,
                              SOffset q) -> ChainPenalty {
        const size_t num_ranks = std::lower_bound(fwd_qends.begin(), fwd_qends.end(), q) - fwd_qends.begin();
        ChainPenalty min_before = inf;
        tree.for_each_best(num_ranks, get_num_before(num_final, t), before_ranges, [&](size_t, ChainPenalty value) {
            min_before = t_all - value;
            return false;
        });
        return min_before;
    };

    // The row of the inverted anchor x can be looked at: all forward anchors that end
    // before it begins are among the first num_final, which are final
    auto add_row = [&](size_t x, size_t num_final) {
        const size_t num_before = get_num_before(num_final, inv[x].rbegin);
        assert(num_before);
        const AnchorBounds &bounds = inv_bounds[x];
        const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(inv[x].size(), true);
        Row &row = rows[x];
        row.first = x;
        row.min_before = std::max<ChainPenalty>(get_min_before(before_tree, num_final, inv[x].rbegin,
                                                               bounds.t_begin.all, inv[x].qend), 0);
        row.min_by_query = bounds.q_begin.uncovered - max_by_query[num_before - 1].plain + open_penalty
                            - bounds.q_end.all;
        row.min_by_target_shift = get_min_before(before_shift_tree, num_final, inv[x].rbegin, bounds.t_begin.all,
                                                 inv[x].qend) + open_penalty - bounds.t_end.uncovered;
        row.min_by_query_shift = bounds.q_begin.uncovered - max_by_query[num_before - 1].shift + open_penalty
                                    - bounds.q_end.all;
        if (row.min_before < inf)
            row_tree.set(x, bounds.t_end.uncovered - row.min_before - open_penalty);
    };

    // A row with only its first anchor, for the anchors up to which the chain from it
    // has a penalty of max_penalty at most. No chain through an anchor with more has
    // less, since no step has a negative penalty, so the others have the least penalty
    // that there is. The penalty of a chain up to an anchor is with all of that anchor.
    // If it is the last one and trimmed, see get_row_end(), the chain has less, so a
    // row is built for max_end_penalty more than what an inversion can have
    auto start_row = [&](Row &row, ChainPenalty max_penalty, ChainPenalty max_shifted) {
        const Ranges &first = inv[row.first];
        row.max_penalty = max_penalty;
        row.max_shifted = max_shifted;
        row.anchors.clear();
        row.anchors.emplace_back(row.first, none,
                                 chain_score_model.get_inv_penalty(first.size(), true)
                                    + get_match_penalty(first.rbegin + row.trim, first.rend),
                                 -1, npos);
        row.end = row.first + 1;
    };

    // A chain from the first anchor of a row up to the inverted anchor x has at least
    // this on top of opening the inversion. The target bases between where the two
    // anchors end that no inverted anchor has are unanchored. And from one to the
    // other, the target advances by some bases more than the query goes back, so at
    // least that many of its bases are gapped, which have run_rate and not
    // stretch_rate, less what runs says. If the query goes back by more, that many are
    // taken off: an inversion between two forward anchors has at least as many bases
    // of the target gapped as the target has more bases between the two than the
    // query, so the gaps after x have that many more of them then.
    //
    // No step takes the penalty of a chain less this down, so if that is too much up
    // to an anchor, it is too much for all chains through that anchor, and a row is
    // only built for the anchors for which it is not, see extend_row()
    auto get_row_shift = [&](const Row &row, size_t x) -> ChainPenalty {
        const Ranges &first = inv[row.first];
        const Ranges &r = inv[x];
        const Bound &from = inv_bounds[row.first].t_end;
        const Bound &to = inv_bounds[x].t_end;
        return (to.uncovered - from.uncovered) - (to.runs - from.runs)
                + (run_rate - stretch_rate) * ((r.rend + r.qbegin) - (first.rend + first.qbegin));
    };

    // The last anchor of an inversion can be trimmed by the forward anchors around it,
    // and of the bases that are gapped after it, as many as are trimmed off it can be
    // inside it, where what is left for the gaps after it does not count them. This is
    // more than they can add to it
    const ChainPenalty max_trim_shift = 2 * run_rate * max_inv_len;

    // the inverted anchor x at the end of a row, if a chain from the first anchor up
    // to it has a penalty that the row is for. The anchors before it are in the row
    auto add_to_row = [&](Row &row, size_t x) {
        // after what is left of the first anchor in the target, and before it in the
        // query
        const Ranges &first = inv[row.first];
        const Ranges &r = inv[x];
        if (r.rbegin <= first.rbegin + row.trim || r.qend >= first.qend - row.trim)
            return;

        // the bases between the two that no inverted anchor has are unanchored
        const AnchorBounds &first_bounds = inv_bounds[row.first];
        if (row.anchors[0].penalty
                + std::max(get_min_between(first_bounds.t_end.uncovered, inv_bounds[x].t_begin.uncovered),
                           get_min_between(inv_bounds[x].q_end.uncovered, first_bounds.q_begin.uncovered))
                - slack > row.max_penalty)
            return;

        ChainPenalty penalty = inf;
        uint32_t last = none;
        for (uint32_t k = 0; k < row.anchors.size(); ++k) {
            const RowAnchor &anchor = row.anchors[k];
            if (anchor.penalty >= penalty)
                continue;

            const ChainPenalty step_penalty = get_inv_step_penalty(anchor.x, k ? 0 : row.trim, x, 0);
            if (anchor.penalty + step_penalty < penalty) {
                penalty = anchor.penalty + step_penalty;
                last = k;
            }
        }

        if (penalty <= row.max_penalty && penalty - get_row_shift(row, x) - slack <= row.max_shifted)
            row.anchors.emplace_back(x, last, penalty, -1, npos);
    };

    // Builds a row up to before the inverted anchor end, for a penalty of max_penalty
    // at least, and for max_shifted at least of that less get_row_shift(). If it was
    // built for less of one of them, it is built again, for twice that or more
    auto extend_row = [&](Row &row, size_t end, ChainPenalty max_penalty, ChainPenalty max_shifted) {
        if (row.anchors.empty()) {
            start_row(row, max_penalty, max_shifted);
        } else if (max_penalty > row.max_penalty || max_shifted > row.max_shifted) {
            auto get_more = [](ChainPenalty needed, ChainPenalty built) {
                return needed > built ? std::max(needed, 2 * built) : built;
            };
            start_row(row, get_more(max_penalty, row.max_penalty), get_more(max_shifted, row.max_shifted));
        }

        for (size_t x = row.end; x < end; ++x) {
            add_to_row(row, x);
        }

        row.end = std::max(row.end, end);
    };

    // The penalty of the steps of an inversion up to the anchor k of a row as its last
    // anchor, with end_trim bases trimmed off its end, and the anchor of the row
    // before it. These are the ones of the row if the anchor before it there is before
    // what is left of it too, less the match penalty of what is trimmed off. If not, it
    // is after the best one that is. The penalty is inf if there is no inversion like
    // that
    auto get_row_end = [&](const Row &row, uint32_t k, SOffset end_trim) {
        const RowAnchor &anchor = row.anchors[k];
        std::pair<ChainPenalty, uint32_t> end(anchor.penalty, anchor.last);

        // an anchor that is trimmed at both ends has to have bases left
        const Ranges &last = inv[anchor.x];
        const SOffset len = last.size();
        if (end_trim >= len || (!k && row.trim + end_trim >= len)) {
            end.first = inf;
        } else if (k && end_trim
                    && get_inv_step_penalty(row.anchors[end.second].x, end.second ? 0 : row.trim, anchor.x, end_trim)
                        == inf) {
            end.first = inf;
            for (uint32_t j = 0; j < k; ++j) {
                const ChainPenalty step_penalty
                    = get_inv_step_penalty(row.anchors[j].x, j ? 0 : row.trim, anchor.x, end_trim);
                if (row.anchors[j].penalty + step_penalty < end.first)
                    end = { row.anchors[j].penalty + step_penalty, j };
            }
        } else if (end_trim) {
            end.first = std::max<ChainPenalty>(end.first - get_match_penalty(last.rend - end_trim, last.rend), 0);
        }

        return end;
    };

    // the anchors of an inversion of a row that ends with its anchor k, after the
    // anchor before of the row, from the last one to the first one
    auto get_row_anchors = [&](const Row &row, uint32_t k, uint32_t before, std::vector<uint32_t> &anchors) {
        anchors.assign(1, row.anchors[k].x);
        for (uint32_t j = before; k; j = row.anchors[j].last) {
            anchors.emplace_back(row.anchors[j].x);
            if (!j)
                break;
        }
    };

    // The forward anchor before an inversion with the first anchor first of which the
    // gap before ends at t in the target and at q in the query, for which the chain
    // up to there has the least penalty, if that is less than max_penalty. It is
    // among the first num_final forward anchors, which are final. lookup_ranges is for
    // the lookup, and is not shared between threads
    auto get_before = [&](const Ranges &first, SOffset t, SOffset q, size_t num_final, ChainPenalty max_penalty,
                          ChainLookup::TreeRanges &lookup_ranges) {
        std::pair<ChainPenalty, size_t> before(inf, npos);
        auto try_prev = [&](size_t j, ChainPenalty min_penalty) {
            if (min_penalty - slack > std::min(before.first, max_penalty))
                return false;

            const Ranges &prev = fwd[j];
            if (prev.rend > t || prev.qend > q || !can_open(prev, first))
                return true;

            const ChainPenalty penalty = bests[j].penalty + get_gap_penalty(prev.rend, t, prev.qend, q);
            assert(penalty >= min_penalty - slack);
            if (penalty < before.first)
                before = { penalty, j };

            return true;
        };

        if (fwd_lookup.has_lookups()) {
            fwd_lookup.for_each_before(Ranges(t, t, false, q, q, false), lookup_ranges, try_prev);
        } else {
            for (size_t j = 0; j < num_final; ++j) {
                if (bests[j].penalty < inf)
                    try_prev(j, 0);
            }
        }

        return before;
    };

    // The inversions of a row before the forward anchor f, with the query as it is in
    // the gaps. best has the least penalty of a chain up to f so far, and max_penalty
    // is the most that is of use. If one of them gives less than both, best is that.
    // Of what is shared, only the row is changed, so rows can be tried at the same time
    auto try_row = [&](Row &row, size_t f, Best &best, ChainPenalty max_penalty,
                       ChainLookup::TreeRanges &lookup_ranges) {
        const Ranges &next = fwd[f];
        const AnchorBounds &next_bounds = fwd_bounds[f];
        const Ranges &first = inv[row.first];
        const ChainPenalty next_penalty = get_fwd_penalty(f);
        auto get_limit = [&] { return std::min(best.penalty, max_penalty); };

        // The forward anchor after must not trim the first anchor by more than the row
        // has, and the query has to advance from the first anchor to it
        if (first.qend - row.trim > next.qbegin
                || (next.size() && (first.qend >= next.qend || first.qbegin >= next.qbegin)))
            return;

        // the gap after has the query from the first anchor to the forward anchor,
        // whichever anchor is the last one
        const SOffset t_in = first.rbegin + row.trim;
        const SOffset q_out = first.qend - row.trim;
        const SOffset q_after = next.qbegin - q_out;
        const ChainPenalty min_after_in_query = get_min_between(inv_bounds[row.first].q_end.all,
                                                                next_bounds.q_begin.all);
        if (row.min_before + min_after_in_query + next_penalty - slack >= get_limit())
            return;

        // By the target with the bases that are gapped, see get_shifts(), an inversion
        // of the row has at least min_by_target_shift, which has the penalty of
        // opening for its chain. A chain up to an anchor has its penalty less
        // get_row_shift() in place of that
        const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(first.size(), true);
        const ChainPenalty max_inv_penalty = get_limit() - next_penalty + max_end_penalty + slack;
        extend_row(row, inv_before[f], max_inv_penalty - row.min_before - min_after_in_query,
                   max_inv_penalty - (row.min_by_target_shift - open_penalty) - next_bounds.t_begin.uncovered
                        - get_shifts(f, false).target + max_trim_shift);
        for (uint32_t k = 0; k < row.anchors.size() && row.anchors[k].x < inv_before[f]; ++k) {
            RowAnchor &anchor = row.anchors[k];
            const Ranges &last = inv[anchor.x];

            // the target has to advance from the last anchor to the forward anchor after
            if (next.size() && (last.rbegin >= next.rbegin || last.rend >= next.rend))
                continue;

            // If the gap after has more bases of the target than of the query, that
            // many of them are gapped, and they are after where the last anchor ends,
            // also if it is trimmed
            const AnchorBounds &last_bounds = inv_bounds[anchor.x];
            const ChainPenalty min_after_in_target = get_min_between(last_bounds.t_end.all, next_bounds.t_begin.all);
            const SOffset t_after = next.rbegin - last.rend;
            ChainPenalty min_after = std::max(min_after_in_target, min_after_in_query);
            if (t_after > q_after) {
                min_after = std::max(min_after,
                                     get_min_gapped(t_after - q_after,
                                                    get_min_between(last_bounds.t_end.runs, next_bounds.t_begin.runs),
                                                    min_after_in_target));
            }

            // The last anchor is trimmed by what the two forward anchors take of it. The
            // penalty of the row is with all of it, so what is trimmed off at most is
            // taken off that
            const SOffset next_trim = std::max<SOffset>(last.rend - next.rbegin, 0);
            SOffset max_end_trim = next_trim;
            if (row.prev != npos) {
                max_end_trim = std::max(max_end_trim, fwd[row.prev].qend - last.qbegin);
            } else {
                for (uint32_t prev : prevs_in_last[anchor.x]) {
                    if (prev < f && bests[prev].penalty < inf)
                        max_end_trim = std::max(max_end_trim, fwd[prev].qend - last.qbegin);
                }
            }

            max_end_trim = std::min<SOffset>(max_end_trim, last.size());
            const ChainPenalty max_trimmed = max_end_trim > 0 ? get_match_penalty(last.rend - max_end_trim, last.rend)
                                                              : 0;
            if (row.min_before + anchor.penalty - max_trimmed + min_after + next_penalty - slack >= get_limit())
                continue;

            // The inversion that ends with this anchor with end_trim bases trimmed off
            // it, after the forward anchor prev, or after the best one if that is npos
            auto try_end = [&](SOffset end_trim, size_t prev) {
                auto [penalty, before] = get_row_end(row, k, end_trim);
                if (penalty == inf)
                    return;

                const SOffset q_in = last.qbegin + end_trim;
                penalty += get_gap_penalty(last.rend - end_trim, next.rbegin, q_out, next.qbegin) + next_penalty;
                if (row.min_before + penalty - slack >= get_limit())
                    return;

                if (prev != npos) {
                    const Ranges &r = fwd[prev];
                    if (r.rend > t_in || r.qend > q_in || !can_open(r, first))
                        return;

                    penalty += bests[prev].penalty + get_gap_penalty(r.rend, t_in, r.qend, q_in);
                } else if (!row.trim && !end_trim) {
                    // the same for all forward anchors after
                    if (anchor.before < 0)
                        std::tie(anchor.before, anchor.prev) = get_before(first, t_in, q_in, f, inf, lookup_ranges);

                    penalty += anchor.before;
                    prev = anchor.prev;
                } else {
                    const auto [before_penalty, before_prev]
                        = get_before(first, t_in, q_in, f, get_limit() - penalty, lookup_ranges);
                    penalty += before_penalty;
                    prev = before_prev;
                }

                if (penalty >= get_limit())
                    return;

                best.penalty = penalty;
                best.last = prev;
                get_row_anchors(row, k, before, best.inv);
            };

            if (row.prev != npos) {
                try_end(std::max(next_trim, fwd[row.prev].qend - last.qbegin), row.prev);
                continue;
            }

            try_end(next_trim, npos);
            for (uint32_t prev : prevs_in_last[anchor.x]) {
                if (prev < f && bests[prev].penalty < inf && fwd[prev].qend - last.qbegin > next_trim)
                    try_end(fwd[prev].qend - last.qbegin, prev);
            }
        }
    };

    // What a thread has for what it tries before a forward anchor, rows or pairs: the
    // best inversion of the ones so far and which of them it is of, and the one of what
    // it is at. For a row, the ranges of its lookups, and for a pair, where each
    // inverted anchor is among the ones of the pair, and the row of a first anchor that
    // the pair trims
    struct Thread {
        Best best;
        size_t item = 0;
        Best tried;
        ChainLookup::TreeRanges lookup_ranges;
        std::vector<uint32_t> pair_slots;
        Row pair_row;
    };

    std::vector<Thread> threads(num_threads);
    for (Thread &thread : threads) {
        thread.pair_slots.resize(num_inv);
    }

    // how many rows, and how many pairs, there have to be for all threads
    const size_t min_parallel_rows = 64;
    const size_t min_parallel_pairs = 16;

    // Calls run with each of num things and the thread that it is on: on all threads
    // if there are min_parallel of them, and on this one if not
    auto run_all = [&](size_t num, size_t min_parallel, const auto &run) {
        if (num_threads == 1 || num < min_parallel) {
            for (size_t i = 0; i < num; ++i) {
                run(i, threads[0]);
            }

            return;
        }

        #pragma omp parallel for num_threads(num_threads) schedule(dynamic)
        for (size_t i = 0; i < num; ++i) {
            run(i, threads[omp_get_thread_num()]);
        }
    };

    // Tries num things before a forward anchor, each of which can give an inversion
    // with less than best, on all threads if there are min_parallel of them. try_one
    // gets which of them and the thread, and tries it with what the thread has as
    // tried for best. Of the ones that give the least penalty, the first is kept, as
    // if they were tried in their order. So a thread that has found an inversion goes
    // on with a limit right above the penalty with it, and not with that penalty: one
    // before it that gives the same was not found if not
    auto try_all = [&](size_t num, size_t min_parallel, Best &best, const auto &try_one) {
        if (!num)
            return;

        for (Thread &thread : threads) {
            thread.best.penalty = best.penalty;
            thread.item = npos;
        }

        run_all(num, min_parallel, [&](size_t i, Thread &thread) {
            const ChainPenalty limit = thread.item == npos ? thread.best.penalty
                                                           : std::nextafter(thread.best.penalty, inf);
            thread.tried.penalty = limit;
            try_one(i, thread);
            if (thread.tried.penalty < limit && (thread.tried.penalty < thread.best.penalty || i < thread.item)) {
                std::swap(thread.best, thread.tried);
                thread.item = i;
            }
        });

        Thread *least = nullptr;
        for (Thread &thread : threads) {
            if (thread.item != npos && (!least || std::tie(thread.best.penalty, thread.item)
                                                    < std::tie(least->best.penalty, least->item)))
                least = &thread;
        }

        if (least) {
            best.penalty = least->best.penalty;
            best.last = least->best.last;
            std::swap(best.inv, least->best.inv);
        }
    };

    // An inverted anchor between two forward anchors that can be in an inversion between
    // them: which one it is, what is trimmed off it as the first and as the last anchor
    // and whether it can be these, and the penalties of the gap before it if it is the
    // first one and of the gap after it if it is the last one, with the query inverted
    // in the gaps. The first is inf if no inversion from it can give less, and the
    // second is negative as long as it was not asked for
    struct PairAnchor {
        uint32_t x;
        Trims trims;
        ChainPenalty start_penalty;
        ChainPenalty end_penalty;
    };

    // A pair of forward anchors that is looked at: the first of the two, the inverted
    // anchors between them, and the ones of these that can be first or last
    struct Pair {
        size_t f_prev = 0;
        std::vector<uint32_t> between;
        std::vector<PairAnchor> anchors;
    };

    // The least that the gaps of an inversion between the forward anchors f_prev and f
    // have at an inverted anchor with the query inverted in them, by the target and by
    // the query: the gap before it as the first anchor, the gap after it as the last
    // one, and what is after it as the first one, which has the target from where it
    // ends to f, and the query from f_prev to where it begins. The gaps after it have
    // as many bases of the target that are not in a stretch as of the query, less how
    // many more the target has there. So if it has more, at least that many of its
    // bases are gapped, and they are after where the anchor ends, also if it is the
    // last one and trimmed. The same holds for the query
    auto get_min_pair_start = [&](size_t f_prev, size_t f, uint32_t x) {
        return std::max(get_min_between(fwd_bounds[f_prev].t_end.all, inv_bounds[x].t_begin.all),
                        get_min_between(inv_bounds[x].q_end.all, fwd_bounds[f].q_begin.all));
    };

    auto get_min_pair_end = [&](size_t f_prev, size_t f, uint32_t x) {
        return std::max(get_min_between(inv_bounds[x].t_end.all, fwd_bounds[f].t_begin.all),
                        get_min_between(fwd_bounds[f_prev].q_end.all, inv_bounds[x].q_begin.all));
    };

    auto get_min_pair_rest = [&](size_t f_prev, size_t f, uint32_t x) {
        const AnchorBounds &prev_bounds = fwd_bounds[f_prev];
        const AnchorBounds &next_bounds = fwd_bounds[f];
        const AnchorBounds &bounds = inv_bounds[x];
        const ChainPenalty t_uncovered = get_min_between(bounds.t_end.uncovered, next_bounds.t_begin.uncovered);
        const ChainPenalty q_uncovered = get_min_between(prev_bounds.q_end.uncovered, bounds.q_begin.uncovered);
        const SOffset t_left = fwd[f].rbegin - inv[x].rend;
        const SOffset q_left = inv[x].qbegin - fwd[f_prev].qend;
        ChainPenalty min_rest = std::max(t_uncovered, q_uncovered);
        if (t_left > std::max<SOffset>(q_left, 0)) {
            min_rest = std::max(min_rest,
                                get_min_gapped(t_left - std::max<SOffset>(q_left, 0),
                                               get_min_between(bounds.t_end.runs, next_bounds.t_begin.runs),
                                               t_uncovered));
        } else if (q_left > std::max<SOffset>(t_left, 0)) {
            min_rest = std::max(min_rest,
                                get_min_gapped(q_left - std::max<SOffset>(t_left, 0),
                                               get_min_between(prev_bounds.q_end.runs, bounds.q_begin.runs),
                                               q_uncovered));
        }

        return min_rest;
    };

    // What an inversion between them from the inverted anchor x as its first anchor,
    // which is not trimmed, has at least after a chain from it, on top of the penalty
    // of that chain less get_row_shift(): the target bases from where x ends to f that
    // no inverted anchor has, and the bases that are gapped, of which there are as many
    // more as the target has more bases from where x begins to f than the query has
    // from f_prev to where x ends
    auto get_min_pair_shift = [&](size_t f_prev, size_t f, uint32_t x) -> ChainPenalty {
        const Bound &from = inv_bounds[x].t_end;
        const Bound &to = fwd_bounds[f].t_begin;
        return (to.uncovered - from.uncovered) - (to.runs - from.runs)
                + (run_rate - stretch_rate) * ((fwd[f].rbegin - inv[x].rbegin) - (inv[x].qend - fwd[f_prev].qend));
    };

    // The inversions between two forward anchors with the query inverted in the gaps.
    // Then the gap before one is between the target up to its first anchor and the
    // query after that anchor, and the gap after it between the target from its last
    // anchor and the query before that anchor. Both depend on both forward anchors, so
    // each pair is looked at, but the steps between the anchors do not, and are the
    // ones of the rows. So that pairs can be looked at at the same time, this is in
    // three steps: the anchors of each pair and the gaps before the first ones, then
    // the rows that the pairs share, each built once for the most that a pair needs it
    // for, and then the inversions of each pair, for which nothing that is shared is
    // changed.
    //
    // The first step for a pair before the forward anchor f. limit is what an
    // inversion between the two has to have less than
    auto set_pair_anchors = [&](Pair &pair, size_t f, ChainPenalty limit) {
        const Ranges &prev = fwd[pair.f_prev];
        const Ranges &next = fwd[f];
        pair.between.clear();
        pair.anchors.clear();
        if (prev.rend >= next.rbegin || prev.qend >= next.qbegin)
            return;

        // An anchor of an inversion between the two ends after prev ends in the
        // query, and begins before next begins there: if not, all of it is trimmed off
        for_each_inv_within(inv_before[pair.f_prev], inv_before[f], prev.qend - max_inv_len + 1, next.qbegin,
                            [&](uint32_t x) {
            if (inv[x].qend > prev.qend)
                pair.between.emplace_back(x);
        });
        std::sort(pair.between.begin(), pair.between.end());
        for (uint32_t x : pair.between) {
            const Trims trims = get_trims(prev, next, inv[x]);
            if (trims.can_start || trims.can_end)
                pair.anchors.emplace_back(x, trims, inf, -1);
        }

        for (PairAnchor &start : pair.anchors) {
            if (!start.trims.can_start)
                continue;

            const Ranges &first = inv[start.x];
            const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(first.size(), true);
            const ChainPenalty min_rest = get_min_pair_rest(pair.f_prev, f, start.x);
            if (open_penalty + get_min_pair_start(pair.f_prev, f, start.x) + min_rest - slack >= limit)
                continue;

            const ChainPenalty start_penalty = get_inv_start_penalty(prev, next, first, start.trims.start);
            if (open_penalty + start_penalty + min_rest - slack < limit)
                start.start_penalty = start_penalty;
        }
    };

    // The last step for a pair before the forward anchor f, on a thread. best has the
    // least penalty of a chain up to f so far, and max_penalty is the most that is of
    // use. If one of the inversions gives less than both, best is that
    auto try_pair = [&](Pair &pair, size_t f, Best &best, ChainPenalty max_penalty, Thread &thread) {
        const size_t f_prev = pair.f_prev;
        const Ranges &prev = fwd[f_prev];
        const Ranges &next = fwd[f];

        // what the inversion alone has to have less than, without the forward anchor
        // after it
        const ChainPenalty next_penalty = get_fwd_penalty(f);
        auto get_limit = [&] { return std::min(best.penalty, max_penalty) - bests[f_prev].penalty - next_penalty; };

        for (uint32_t slot = 0; slot < pair.anchors.size(); ++slot) {
            thread.pair_slots[pair.anchors[slot].x] = slot;
        }

        for (const PairAnchor &start : pair.anchors) {
            const ChainPenalty start_penalty = start.start_penalty;
            if (start_penalty == inf)
                continue;

            const Ranges &first = inv[start.x];
            if (chain_score_model.get_inv_penalty(first.size(), true) + start_penalty
                    + get_min_pair_rest(f_prev, f, start.x) - slack >= get_limit())
                continue;

            // The row of the first anchor. If it is trimmed, that is one for this
            // pair, of the anchors of the pair
            const Row *row = &rows[start.x];
            if (start.trims.start) {
                thread.pair_row.first = start.x;
                thread.pair_row.trim = start.trims.start;
                start_row(thread.pair_row, get_limit() - start_penalty + max_end_penalty, inf);
                for (uint32_t x : pair.between) {
                    if (x > start.x)
                        add_to_row(thread.pair_row, x);
                }

                row = &thread.pair_row;
            }

            for (uint32_t k = 0; k < row->anchors.size() && row->anchors[k].x < inv_before[f]; ++k) {
                // the last anchor is one of the pair that can be that
                const uint32_t x = row->anchors[k].x;
                const uint32_t slot = thread.pair_slots[x];
                if (slot >= pair.anchors.size() || pair.anchors[slot].x != x || !pair.anchors[slot].trims.can_end)
                    continue;

                // the penalty of the row is with all of it
                PairAnchor &end = pair.anchors[slot];
                const ChainPenalty trimmed = end.trims.end ? get_match_penalty(inv[x].rend - end.trims.end, inv[x].rend)
                                                           : 0;
                if (start_penalty + row->anchors[k].penalty - trimmed + get_min_pair_end(f_prev, f, x) - slack
                        >= get_limit())
                    continue;

                const auto [penalty, before] = get_row_end(*row, k, end.trims.end);
                if (start_penalty + penalty >= get_limit())
                    continue;

                if (end.end_penalty < 0)
                    end.end_penalty = get_inv_end_penalty(prev, next, inv[x], end.trims.end);

                if (start_penalty + penalty + end.end_penalty >= get_limit())
                    continue;

                best.penalty = bests[f_prev].penalty + start_penalty + penalty + end.end_penalty + next_penalty;
                best.last = f_prev;
                get_row_anchors(*row, k, before, best.inv);
            }
        }
    };

    // The three steps for the pairs of each of some forward anchors and the forward
    // anchor f, a number of pairs at a time, which is the most that are kept. The rows
    // are built for what the pairs can need them for at most, which is known before
    // any of the pairs is tried. If the pairs are not for all threads, that is one
    // pair at a time, so that each pair has the limit that the ones before it leave
    struct RowBudget {
        ChainPenalty penalty;
        ChainPenalty shifted;
    };

    std::vector<Pair> pairs;
    std::vector<RowBudget> row_budgets(num_inv, RowBudget{ -inf, -inf });
    std::vector<uint32_t> pair_rows;
    const size_t max_pairs = 256;
    auto try_pairs = [&](const std::vector<size_t> &f_prevs, size_t f, Best &best, ChainPenalty max_penalty) {
        const size_t num_at_once = num_threads == 1 || f_prevs.size() < min_parallel_pairs ? 1 : max_pairs;
        for (size_t begin = 0; begin < f_prevs.size(); begin += num_at_once) {
            const size_t num = std::min(num_at_once, f_prevs.size() - begin);
            const ChainPenalty limit = std::min(best.penalty, max_penalty) - get_fwd_penalty(f);
            if (pairs.size() < num)
                pairs.resize(num);

            run_all(num, min_parallel_pairs, [&](size_t i, Thread&) {
                pairs[i].f_prev = f_prevs[begin + i];
                set_pair_anchors(pairs[i], f, limit - bests[pairs[i].f_prev].penalty);
            });

            pair_rows.clear();
            for (size_t i = 0; i < num; ++i) {
                for (const PairAnchor &start : pairs[i].anchors) {
                    if (start.start_penalty == inf || start.trims.start)
                        continue;

                    RowBudget &budget = row_budgets[start.x];
                    if (budget.penalty == -inf)
                        pair_rows.emplace_back(start.x);

                    const ChainPenalty max_row_penalty = limit - bests[pairs[i].f_prev].penalty
                                                            - start.start_penalty;
                    budget.penalty = std::max(budget.penalty, max_row_penalty);
                    budget.shifted = std::max(budget.shifted,
                                              max_row_penalty - get_min_pair_shift(pairs[i].f_prev, f, start.x));
                }
            }

            run_all(pair_rows.size(), min_parallel_rows, [&](size_t i, Thread&) {
                RowBudget &budget = row_budgets[pair_rows[i]];
                extend_row(rows[pair_rows[i]], inv_before[f], budget.penalty + max_end_penalty,
                           budget.shifted + max_end_penalty + max_trim_shift + slack);
                budget = RowBudget{ -inf, -inf };
            });

            try_all(num, min_parallel_pairs, best, [&](size_t i, Thread &thread) {
                try_pair(pairs[i], f, thread.tried, max_penalty, thread);
            });
        }
    };

    // The forward anchors of which the penalty is final, with that penalty less the
    // least that the target bases before where they end have if no inverted anchor has
    // them. The tree gives the highest value first, so it has this negated
    MaxTree<ChainPenalty> prev_tree(num_fwd);
    auto add_final = [&](size_t f) {
        const ChainPenalty penalty = bests[f].penalty;
        const AnchorBounds &bounds = fwd_bounds[f];
        assert(penalty < inf);
        if (fwd_lookup.has_lookups())
            fwd_lookup.add(f, penalty);

        prev_tree.set(f, bounds.t_end.uncovered - penalty);
        const Shifts shifts = get_shifts(f, true);
        before_tree.set(qend_ranks[f], f, bounds.t_end.all - penalty);
        before_shift_tree.set(qend_ranks[f], f, bounds.t_end.all - penalty + shifts.target);
        max_by_query[f] = { bounds.q_end.uncovered - penalty, bounds.q_end.uncovered - penalty + shifts.query };
        if (f) {
            max_by_query[f].plain = std::max(max_by_query[f].plain, max_by_query[f - 1].plain);
            max_by_query[f].shift = std::max(max_by_query[f].shift, max_by_query[f - 1].shift);
        }

        // its rows: the gap before them has no target bases
        for (uint32_t r : rows_of_prev[f]) {
            Row &row = prev_rows[r];
            const AnchorBounds &first_bounds = inv_bounds[row.first];
            const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(inv[row.first].size(), true);
            row.min_before = penalty;
            row.min_by_query = penalty - bounds.q_end.uncovered + first_bounds.q_begin.uncovered + open_penalty
                                - first_bounds.q_end.all;
            row.min_by_target_shift = penalty - shifts.target + open_penalty - first_bounds.t_end.uncovered;
            row.min_by_query_shift = row.min_by_query - shifts.query;
            prev_row_tree.set(r, first_bounds.t_end.uncovered - penalty - open_penalty);
        }
    };

    add_final(0);

    std::vector<size_t> prevs;
    std::vector<Row*> tried_rows;
    ProgressBar progress_bar(num_fwd - 1, "Inversion chaining", std::cerr, !show_progress);
    for (size_t f = 1; f < num_fwd; ++f) {
        ++progress_bar;
        Best &best = bests[f];
        const Ranges &next = fwd[f];
        const AnchorBounds &next_bounds = fwd_bounds[f];

        // no chain through it is the best one
        if (max_useful[f] < 0) {
            max_by_query[f] = max_by_query[f - 1];
            continue;
        }

        // after another forward anchor
        auto try_step = [&](size_t before, ChainPenalty min_penalty) {
            if (min_penalty - slack > best.penalty)
                return false;

            const ChainStep step = fwd_lookup.get_step(fwd[before], next);
            if (step.left < 0)
                return true;

            const ChainPenalty penalty = bests[before].penalty + fwd_lookup.get_penalty(step);
            assert(penalty >= min_penalty - slack);
            if (penalty < best.penalty || (penalty == best.penalty && (best.last == npos || before > best.last))) {
                best.penalty = penalty;
                best.last = before;
            }

            return true;
        };

        if (fwd_lookup.has_lookups()) {
            fwd_lookup.for_each_before(f, tree_ranges, try_step);
        } else {
            for (size_t before = 0; before < f; ++before) {
                if (bests[before].penalty < inf)
                    try_step(before, 0);
            }
        }

        assert(best.penalty < inf);

        // an inversion before it has to give less than that, and not more than what
        // is of use
        const ChainPenalty max_penalty = max_useful[f];
        const ChainPenalty next_penalty = get_fwd_penalty(f);
        auto get_limit = [&] { return std::min(best.penalty, max_penalty); };
        const size_t num_inv_before = inv_before[f];
        for (; num_rows < num_inv_before; ++num_rows) {
            add_row(num_rows, f);
        }

        if (num_inv_before) {
            // The rows that an inversion of can give less: the ones for which it has
            // the least by the target first. By the query it can have more, which is
            // checked for each of them
            const ChainPenalty min_by_target = next_bounds.t_begin.uncovered + next_penalty;
            const ChainPenalty min_by_query = next_bounds.q_begin.all + next_penalty;
            const Shifts shifts = get_shifts(f, false);
            auto can_be_less = [&](const Row &row) {
                return row.min_by_query + min_by_query - slack < get_limit()
                        && row.min_by_target_shift + min_by_target + shifts.target - slack < get_limit()
                        && row.min_by_query_shift + min_by_query + shifts.query - slack < get_limit();
            };

            tried_rows.clear();
            row_tree.for_each_best(0, num_inv_before, row_ranges, [&](size_t x, ChainPenalty value) {
                if (min_by_target - value - slack >= get_limit())
                    return false;

                if (can_be_less(rows[x]))
                    tried_rows.emplace_back(&rows[x]);

                return true;
            });
            prev_row_tree.for_each_best(0, prev_rows.size(), row_ranges, [&](size_t r, ChainPenalty value) {
                if (min_by_target - value - slack >= get_limit())
                    return false;

                Row &row = prev_rows[r];
                if (row.first < num_inv_before && can_be_less(row))
                    tried_rows.emplace_back(&row);

                return true;
            });
            try_all(tried_rows.size(), min_parallel_rows, best, [&](size_t i, Thread &thread) {
                try_row(*tried_rows[i], f, thread.tried, max_penalty, thread.lookup_ranges);
            });

            // the rows of the first anchors that this forward anchor trims
            for (uint32_t x : firsts_at_next[f]) {
                if (x >= num_inv_before)
                    continue;

                next_row.first = x;
                next_row.trim = inv[x].qend - next.qbegin;
                next_row.min_before = std::max<ChainPenalty>(get_min_before(before_tree, f,
                                                                            inv[x].rbegin + next_row.trim,
                                                                            inv_bounds[x].t_begin.all,
                                                                            next.qbegin), 0);
                next_row.min_by_target_shift = -inf;
                next_row.anchors.clear();

                // the target bases from where the first anchor ends to where this
                // one begins that no inverted anchor has are unanchored
                if (next_row.min_before + min_open_penalty
                        + get_min_between(inv_bounds[x].t_end.uncovered, next_bounds.t_begin.uncovered)
                        + next_penalty - slack < get_limit())
                    try_row(next_row, f, best, max_penalty, tree_ranges);
            }
        }

        // The forward anchors that an inversion between them and this one with the
        // query inverted in the gaps can give less: the ones for which it has the
        // least by the target first. By the query it can have more, which is checked
        // for each of them
        const ChainPenalty min_after = min_open_penalty + next_bounds.t_begin.uncovered + next_penalty;
        prevs.clear();
        if (num_inv_before) {
            prev_tree.for_each_best(0, f, tree_ranges, [&](size_t before, ChainPenalty value) {
                if (min_after - value - slack >= get_limit())
                    return false;

                if (inv_before[before] < num_inv_before
                        && bests[before].penalty + min_open_penalty + get_min_step(before, f).inverted
                            + next_penalty - slack < get_limit())
                    prevs.emplace_back(before);

                return true;
            });
        }

        try_pairs(prevs, f, best, max_penalty);

        // no chain through it is the best one
        if (best.penalty > max_penalty) {
            best = Best{ inf, npos, {} };
            max_by_query[f] = max_by_query[f - 1];
            continue;
        }

        add_final(f);
    }

    #ifndef NDEBUG
    // the penalty of the gaps around an inversion between prev and next with the query
    // as it is, of which the first anchor is first, trimmed by start_trim bases, and
    // the last one last, trimmed by end_trim bases
    auto get_gaps_penalty = [&](const Ranges &prev, const Ranges &next, const Ranges &first, SOffset start_trim,
                                const Ranges &last, SOffset end_trim) -> ChainPenalty {
        return get_gap_penalty(prev.rend, first.rbegin + start_trim, prev.qend, last.qbegin + end_trim)
                + get_gap_penalty(last.rend - end_trim, next.rbegin, first.qend - start_trim, next.qbegin);
    };

    // The penalty of an inversion as it is, of the anchors from its last one to its
    // first one, or inf if it is not one
    auto get_inversion_penalty = [&](size_t f_prev, size_t f_next, const std::vector<uint32_t> &anchors) {
        const Ranges &prev = fwd[f_prev];
        const Ranges &next = fwd[f_next];
        const Ranges &first = inv[anchors.back()];
        const Ranges &last = inv[anchors.front()];
        const Trims first_trims = get_trims(prev, next, first);
        const Trims last_trims = get_trims(prev, next, last);
        if (prev.qend >= next.qbegin || !first_trims.can_start || !last_trims.can_end)
            return inf;

        if (anchors.size() == 1 && first_trims.start + last_trims.end >= static_cast<SOffset>(first.size()))
            return inf;

        // what is left of the first anchor, then each one after it, and the forward
        // anchor after the inversion
        ChainPenalty penalty = chain_score_model.get_inv_penalty(first.size(), true)
                                + get_match_penalty(first.rbegin + first_trims.start,
                                                    first.rend - (anchors.size() == 1 ? last_trims.end : 0))
                                + get_fwd_penalty(f_next);
        for (size_t k = anchors.size() - 1; k > 0; --k) {
            penalty += get_inv_step_penalty(anchors[k], k == anchors.size() - 1 ? first_trims.start : 0,
                                            anchors[k - 1], k == 1 ? last_trims.end : 0);
        }

        if (penalty == inf)
            return inf;

        return penalty + std::min(get_gaps_penalty(prev, next, first, first_trims.start, last, last_trims.end),
                                  get_inv_start_penalty(prev, next, first, first_trims.start)
                                    + get_inv_end_penalty(prev, next, last, last_trims.end));
    };

    auto is_same = [](ChainPenalty a, ChainPenalty b) {
        return std::abs(a - b) <= 1e-9L * std::max<ChainPenalty>({ 1, std::abs(a), std::abs(b) });
    };

    // each step of the chain that was found has to have the penalty that it was given
    for (size_t f = num_fwd - 1; bests[f].last != npos; f = bests[f].last) {
        const size_t last = bests[f].last;
        ChainPenalty penalty = inf;
        if (bests[f].inv.empty()) {
            const ChainStep step = fwd_lookup.get_step(fwd[last], fwd[f]);
            assert(step.left >= 0);
            penalty = fwd_lookup.get_penalty(step);
        } else {
            penalty = get_inversion_penalty(last, f, bests[f].inv);
        }

        assert(is_same(bests[f].penalty, bests[last].penalty + penalty));
        std::ignore = penalty;
    }

    // For few anchors, the least penalty has to be what trying everything gives: each
    // forward anchor after each one before it, with every inversion between the two,
    // which is every chain of the inverted anchors from each of them, for both ways
    // that the gaps can be
    if (num_fwd * num_fwd * num_inv * num_inv * num_inv <= (size_t(1) << 22)) {
        auto get_min_inversion_penalty = [&](size_t f_prev, size_t f_next) {
            const Ranges &prev = fwd[f_prev];
            const Ranges &next = fwd[f_next];
            ChainPenalty min_penalty = inf;
            if (prev.qend >= next.qbegin)
                return min_penalty;

            const size_t lo = inv_before[f_prev];
            const size_t hi = inv_before[f_next];
            for (size_t s = lo; s < hi; ++s) {
                const Trims first_trims = get_trims(prev, next, inv[s]);
                if (!first_trims.can_start)
                    continue;

                // the least penalty up to each anchor if it is not the last one
                std::vector<ChainPenalty> row(hi - s, inf);
                const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(inv[s].size(), true)
                                                    + get_fwd_penalty(f_next);
                row[0] = open_penalty + get_match_penalty(inv[s].rbegin + first_trims.start, inv[s].rend);
                for (size_t b = s; b < hi; ++b) {
                    const Trims last_trims = get_trims(prev, next, inv[b]);
                    ChainPenalty to_last = inf;
                    for (size_t a = s; a < b; ++a) {
                        if (row[a - s] == inf)
                            continue;

                        const SOffset start_trim = a == s ? first_trims.start : 0;
                        row[b - s] = std::min(row[b - s], row[a - s] + get_inv_step_penalty(a, start_trim, b, 0));
                        if (last_trims.can_end) {
                            to_last = std::min(to_last, row[a - s]
                                                            + get_inv_step_penalty(a, start_trim, b, last_trims.end));
                        }
                    }

                    if (b == s && last_trims.can_end
                            && first_trims.start + last_trims.end < static_cast<SOffset>(inv[s].size())) {
                        to_last = open_penalty + get_match_penalty(inv[s].rbegin + first_trims.start,
                                                                   inv[s].rend - last_trims.end);
                    }

                    if (to_last == inf)
                        continue;

                    min_penalty = std::min(min_penalty, to_last
                        + std::min(get_gaps_penalty(prev, next, inv[s], first_trims.start, inv[b], last_trims.end),
                                   get_inv_start_penalty(prev, next, inv[s], first_trims.start)
                                    + get_inv_end_penalty(prev, next, inv[b], last_trims.end)));
                }
            }

            return min_penalty;
        };

        std::vector<ChainPenalty> min_penalties(num_fwd, inf);
        min_penalties[0] = 0;
        for (size_t f = 1; f < num_fwd; ++f) {
            for (size_t before = 0; before < f; ++before) {
                const ChainStep step = fwd_lookup.get_step(fwd[before], fwd[f]);
                if (step.left >= 0) {
                    min_penalties[f] = std::min(min_penalties[f],
                                                min_penalties[before] + fwd_lookup.get_penalty(step));
                }

                min_penalties[f] = std::min(min_penalties[f],
                                            min_penalties[before] + get_min_inversion_penalty(before, f));
            }

            // an anchor is left out if it has more than what is of use, and has the
            // least penalty if it is not
            if (bests[f].penalty < inf) {
                assert(is_same(min_penalties[f], bests[f].penalty));
            } else {
                assert(min_penalties[f] > max_useful[f] - 2 * slack);
            }
        }
    }
    #endif

    // The chain, from its end. What is returned with it as its score is its penalty,
    // negated, as chain_forward_ranges() has it
    const ChainScore chain_score = -bests.back().penalty;
    std::vector<Ranges> chain;
    for (size_t f = num_fwd - 1; f != npos; f = bests[f].last) {
        chain.emplace_back(fwd[f]);
        for (uint32_t x : bests[f].inv) {
            chain.emplace_back(inv[x]);
        }
    }

    std::reverse(chain.begin(), chain.end());
    assert(chain.size() >= 2 && chain.front() == fwd.front());
    if (std::all_of(chain.begin(), chain.end(), [](const Ranges &anchor) { return !anchor.size(); }))
        chain.clear();

    return std::make_pair(std::move(chain), chain_score);
}

std::pair<std::vector<Ranges>, ChainScore> chain_ranges(const SeqIndex &target_idx,
                                                   const SeqIndex &query_idx,
                                                   const SeqIndex &query_rc_idx,
                                                   std::string_view target,
                                                   std::string_view query,
                                                   std::string_view query_rc,
                                                   std::vector<Ranges>& ranges,
                                                   const ChainScoreModel &chain_score_model,
                                                   bool chain_inversions,
                                                   size_t nthreads,
                                                   bool show_progress) {
    if (ranges.empty())
        return std::make_pair(ranges, 0);

    #ifndef NDEBUG
    for (const auto &range : ranges) {
        range.assert_valid(false);
    }
    #endif

    // without inverted anchors, there are no inversions
    if (!chain_inversions || std::none_of(ranges.begin(), ranges.end(),
                                          [](const Ranges &range) { return range.qorientation; })) {
        return chain_forward_ranges(target_idx, query_idx, target, query, ranges, chain_score_model,
                                    nthreads, show_progress);
    }

    return chain_inverted_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges,
                                 chain_score_model, nthreads, show_progress);
}

void reseed_large_gaps(const SeqIndex &target_idx,
                       const SeqIndex &query_idx,
                       const SeqIndex &query_rc_idx,
                       const ChainScoreModel &local_chain_score_model,
                       std::vector<Ranges>& best_chain,
                       std::vector<size_t>& inv_starts,
                       std::vector<size_t>& inv_ends,
                       SOffset k,
                       const std::function<bool(SOffset, SOffset)> &check_if_heuristics,
                    //    SOffset max_gap,
                       double exp_mismatch_frac_between_mum_bp,
                       bool check_inversions,
                       size_t nthreads,
                       bool show_progress,
                       bool show_progress_per_chaining,
                       bool verbose) {
    std::string_view target = target_idx.seq;
    std::string_view query = query_idx.seq;
    std::string_view query_rc = query_rc_idx.seq;

    // TODO: implement a progress bar based on coords of old_chain_size
    std::ignore = show_progress;
    SeedType seed_type = SeedType::MEM;

    size_t old_chain_size = best_chain.size();
    for (size_t i = 1; i < best_chain.size(); ++i) {
        assert(inv_starts.size() == best_chain.size());
        assert(inv_ends.size() == best_chain.size());
        bool qorientation_last = best_chain[i - 1].qorientation;
        bool qorientation = best_chain[i].qorientation;

        // skip inversion close and inversion extensions since they're already handled by the inversion open case below
        if (qorientation_last)
            continue;

        if (!qorientation) { // staying in the same orientation
            auto [qorientation_last, query_w, target_w, mum_length, qi, ti, exact_match_length]
                    = extract_gap_seqs_continue(target, query, query_rc, best_chain, i);

            assert(ti == best_chain[i - 1].rend);
            assert(qi == best_chain[i - 1].qend);

            if (!check_if_heuristics(query_w.size(), target_w.size()))
                continue;

            SOffset tlen = target_w.size();
            SOffset qlen = query_w.size();

            if (tlen < k || qlen < k)
                continue;

            assert(qi + query_w.size() <= query_rc.size());
            std::string_view query_rc_w(query_rc.data() + query_rc.size() - qi - query_w.size(),
                                        query_w.size());
            assert(is_reverse_complement(query_w, query_rc_w));

            if (verbose) {
                std::cout << "Continue i: " << i << " in "
                        << ti+1 << "-" << ti + target_w.size() << "(" << target_w.size() << ")\t"
                        << qi+1 << "-" << qi + query_w.size() << "(" << query_w.size() << ")\t"
                        << std::endl;
            }
            std::vector<Ranges> mums;
            size_t num_fw_seeds = 0;
            size_t num_rc_seeds = 0;
            call_seeds(query_w, query_rc_w, target_idx, target_w, k, [&](Ranges&& mum) {
                num_fw_seeds += !mum.qorientation;
                num_rc_seeds += mum.qorientation;
                mums.emplace_back(std::move(mum));
            }, seed_type);
            if (verbose) {
                std::cout << "\tReseeding found "
                        << num_fw_seeds << " fw seeds and "
                        << num_rc_seeds << " rc seeds"
                        << std::endl;
            }

            if (mums.empty())
                continue;

            // ChainScoreModel local_chain_score_model(
            //     k,
            //     score_model.gap_switch,
            //     exp_mismatch_frac_between_mum_bp,
            //     max_gap
            // );
            std::ignore = exp_mismatch_frac_between_mum_bp;
            // ChainScoreModel local_chain_score_model(
            //     score_model_log,
            //     k,
            //     max_gap
            // );
            if (verbose)
                std::cout << "\tChaining" << std::endl;

            auto [local_chain, local_chain_score] = chain_ranges(
                target_idx, query_idx, query_rc_idx, target_w, query_w, query_rc_w, mums, local_chain_score_model,
                check_inversions,
                std::min<size_t>(nthreads, mums.size() * (mums.size() - 1)),
                show_progress_per_chaining
            );

            if (local_chain.empty()) {
                std::sort(mums.begin(), mums.end());
                if (verbose) {
                    std::cout << "Continue i: " << i << " no chain found.\n";
                    std::cout << "Has large gap: " << has_large_gap(query_w, target_w) << "\n";
                }
                continue;
            }

            if (verbose)
                std::cout << "\tDone!" << std::endl;

            assert(local_chain.size() > 2);

            local_chain[0].shift_start(ti, qi);
            local_chain.back().shift_start(ti, qi);
            assert(best_chain[i - 1].rend == local_chain[0].rbegin);
            assert(best_chain[i - 1].qend == local_chain[0].qbegin);
            assert(best_chain[i].rbegin == local_chain.back().rend);
            assert(best_chain[i].qbegin == local_chain.back().qend);

            auto jt_b = local_chain.begin() + 1;
            auto jt_e = local_chain.end() - 1;
            assert(jt_b < jt_e);

            size_t new_fw_seeds = 0;
            size_t new_rc_seeds = 0;
            std::for_each(jt_b, jt_e, [&](Ranges& mum) {
                new_fw_seeds += !mum.qorientation;
                new_rc_seeds += mum.qorientation;
                mum.shift_start(ti, qi);
                assert(mum.check_equal(target, query, query_rc));
            });

            assert(best_chain[i - 1].rend < jt_b->rend);
            assert(best_chain[i - 1].qend < jt_b->qend);
            assert(best_chain[i].size() == 0 || (jt_e - 1)->rend < best_chain[i].rend);
            assert(best_chain[i].size() == 0 || (jt_e - 1)->qend < best_chain[i].qend);

            size_t new_anchor_count = std::distance(jt_b, jt_e);

            Offset new_rbegin = jt_b->rbegin;
            Offset new_rend = (jt_e - 1)->rend;
            assert(new_rbegin < new_rend);
            size_t new_ref_coverage = new_rend - new_rbegin;

            Offset new_qbegin = std::min_element(jt_b, jt_e, [](const auto &a, const auto &b) { return a.qbegin < b.qbegin; })->qbegin;
            Offset new_qend = std::max_element(jt_b, jt_e, [](const auto &a, const auto &b) { return a.qend < b.qend; })->qend;

            assert(new_qbegin < new_qend);
            size_t new_qry_coverage = new_qend - new_qbegin;

            if (verbose) {
                std::cout << "Continue i: " << i << " "
                        << "(" << new_fw_seeds << " fwd and " << new_rc_seeds << " rc). "
                        << "rechaining locally: "
                        << new_anchor_count << " anchors. "
                        << "Ref coverage: "
                        << new_rbegin+1 << "-" << new_rend << " " << new_ref_coverage << " / " << target_w.size() << " "
                        << "Qry coverage: "
                        << new_qbegin+1 << "-" << new_qend << " " << new_qry_coverage << " / " << query_w.size()
                        << "\n";
            }

            best_chain.insert(best_chain.begin() + i, jt_b, jt_e);

            std::tie(inv_starts, inv_ends) = compute_invs(target, query, query_rc, best_chain);

            --i;
        } else { // inversion open
            assert(!qorientation_last && qorientation);

            auto [ql_1, query_w_1, query_rc_w_1, target_w_1, mum_length_1, qi_1, ti_1, eml_1]
                = extract_gap_seqs_switch<false>(target, query, query_rc,
                                                best_chain,
                                                inv_starts[i] - 1,
                                                inv_starts[i],
                                                inv_ends[i],
                                                inv_ends[i] + 1);
            assert(ql_1 != qorientation);

            auto [ql_2, query_w_2, query_rc_w_2, target_w_2, mum_length_2, qi_2, ti_2, eml_2]
                = extract_gap_seqs_switch<true>(target, query, query_rc,
                                                best_chain,
                                                inv_starts[i] - 1,
                                                inv_starts[i],
                                                inv_ends[i],
                                                inv_ends[i] + 1);
            assert(ql_2 == qorientation);

            assert(is_reverse_complement(query_w_1, query_w_2));
            assert(is_reverse_complement(query_rc_w_1, query_rc_w_2));

            if (!check_if_heuristics(
                        std::max(query_w_1.size(), query_rc_w_1.size()) + std::max(query_w_2.size(), query_rc_w_2.size()),
                        target_w_1.size() + target_w_2.size()
                    )) {
                continue;
            }

            SOffset prev_mum_length = 0;
            SOffset next_mum_length = 0;
            ssize_t prev_offset = 0;
            ssize_t next_offset = 0;
            assert(ti_1 >= prev_mum_length);
            assert(qi_1 >= prev_mum_length);
            ti_1 -= prev_mum_length;
            qi_1 -= prev_mum_length;

            assert(target_w_1.data() <= target_w_2.data() + target_w_2.size());
            SOffset tlen = target_w_2.data() + target_w_2.size() - target_w_1.data() + prev_mum_length + next_mum_length;
            std::string_view target_w(target_w_1.data() - prev_mum_length, tlen);

            assert(query_w_1.data() <= query_rc_w_2.data() + query_rc_w_2.size());
            assert(query_rc_w_1.data() <= query_w_2.data() + query_w_2.size());

            SOffset qlen = query_rc_w_2.data() + query_rc_w_2.size() - query_w_1.data();
            assert(qlen == query_w_2.data() + query_w_2.size() - query_rc_w_1.data());
            qlen += prev_mum_length + next_mum_length;

            std::string_view query_w(query_w_1.data() - prev_mum_length, qlen);
            assert(query_w.data() - query.data() == qi_1);
            assert(std::string_view(target_w.data(), prev_mum_length)
                    == std::string_view(query_w.data(), prev_mum_length));
            assert(std::string_view(target_w.data() + tlen - next_mum_length, next_mum_length)
                    == std::string_view(query_w.data() + qlen - next_mum_length, next_mum_length));

            std::string_view query_rc_w(query_rc_w_1.data() - next_mum_length, qlen);
            assert(is_reverse_complement(query_w, query_rc_w));

            if (tlen < k || qlen < k)
                continue;

            // add mums
            std::vector<Ranges> mums;
            size_t num_fw_seeds = 0;
            size_t num_rc_seeds = 0;

            auto push_mum = [&](Ranges&& mum) {
                assert(mum.size());
                mums.emplace_back(std::move(mum));
            };

            if (verbose) {
                std::cout << "Switch i: " << i << " in "
                        << ti_1+1 << "-" << ti_1 + tlen << "(" << tlen << ")\t"
                        << qi_1+1 << "-" << qi_1 + qlen << "(" << qlen << ")" << std::endl;

                std::cout << "\tfwd" << std::endl;
            }

            call_seeds(query_w, query_rc_w, target_idx, target_w, k, push_mum, seed_type);

            if (verbose)
                std::cout << "\trc" << std::endl;

            call_seeds(query_w, query_rc_w, target_idx, target_w, k, push_mum, seed_type,
                       0, query_w_1.size(),
                       0, query_rc_w_1.size(),
                       0, target_w_1.size());

            SOffset prev_covered = best_chain[i].size();
            for (size_t j = i + 1; j <= inv_ends[i]; ++j) {
                assert(best_chain[j - 1].qorientation);
                assert(best_chain[j].qorientation);
                auto [qorientation_last_j, query_w_j, target_w_j, mum_length_j, qi_j, ti_j, exact_match_length_j]
                        = extract_gap_seqs_continue(target, query, query_rc, best_chain, j);
                assert(qorientation_last_j);
                assert(best_chain[j].rend > best_chain[j - 1].rend);
                prev_covered += best_chain[j].rend - std::max(best_chain[j].rbegin, best_chain[j - 1].rend);
                if (!check_if_heuristics(query_w_j.size(), target_w_j.size()))
                    continue;

                assert(query_rc_w.begin() <= query_w_j.begin());
                assert(query_w_j.end() <= query_rc_w.end());
                assert(target_w.begin() <= target_w_j.begin());
                assert(target_w_j.end() <= target_w.end());
                if (verbose)
                    std::cout << "\tSwitch internal j: " << j << std::endl;
                call_seeds(query_w, query_rc_w, target_idx, target_w, k, push_mum, seed_type,
                           0, 0,
                           query_w_j.data() - query_rc_w.data(), query_w_j.data() - query_rc_w.data() + query_w_j.size(),
                           target_w_j.data() - target_w.data(), target_w_j.data() - target_w.data() + target_w_j.size());
            }

            assert(query_w.begin() <= query_rc_w_2.begin());
            assert(query_rc_w_2.end() <= query_w.end());
            assert(query_rc_w.begin() <= query_w_2.begin());
            assert(query_w_2.end() <= query_rc_w.end());
            assert(target_w.begin() <= target_w_2.begin());
            assert(target_w_2.end() <= target_w.end());
            if (verbose)
                std::cout << "\tSwitch end" << std::endl;
            call_seeds(query_w, query_rc_w, target_idx, target_w, k, push_mum, seed_type,
                       query_w.size() - query_rc_w_2.size(), query_w.size(),
                       query_rc_w.size() - query_w_2.size(), query_rc_w.size(),
                       target_w.size() - target_w_2.size(),
                       target_w.size());

            std::sort(mums.begin(), mums.end());
            mums.erase(std::unique(mums.begin(), mums.end()), mums.end());

            for (const auto &mum : mums) {
                num_fw_seeds += !mum.qorientation;
                num_rc_seeds += mum.qorientation;
            }

            if (verbose) {
                std::cout << "\treseeding found "
                        << num_fw_seeds << " fw seeds and "
                        << num_rc_seeds << " rc seeds in"
                        << std::endl;
            }

            if (mums.empty())
                continue;

            if (verbose)
                std::cout << "\tChaining" << std::endl;
            auto [local_chain, local_chain_score] = chain_ranges(
                target_idx, query_idx, query_rc_idx, target_w, query_w, query_rc_w, mums, local_chain_score_model,
                check_inversions,
                std::min<size_t>(nthreads, mums.size() * (mums.size() - 1)),
                show_progress_per_chaining
            );
            if (verbose)
                std::cout << "\tDone!" << std::endl;

            if (local_chain.empty()) {
                std::sort(mums.begin(), mums.end());
                if (verbose) {
                    std::cout << "Switch i: " << i << " no chain found.\n";
                    std::cout << "Has large gap: " << has_large_gap(query_w, target_w) << "\n";
                }
                continue;
            }

            assert(local_chain.size() > 2);

            auto it_b = best_chain.begin() + inv_starts[i] + prev_offset;
            auto it_e = best_chain.begin() + inv_ends[i] + 1 + next_offset;
            assert(it_b < it_e);
            assert(std::all_of(it_b, it_e, [](const auto &a) { return a.qorientation; }));

            size_t prev_anchor_count = std::distance(it_b, it_e);

            auto jt_b = local_chain.begin() + 1;
            auto jt_e = local_chain.end() - 1;
            assert(jt_b < jt_e);

            size_t new_anchor_count = std::distance(jt_b, jt_e);
            size_t new_fw_seeds = 0;
            size_t new_rc_seeds = 0;
            std::for_each(jt_b, jt_e, [&](Ranges& mum) {
                assert(mum.size());
                new_fw_seeds += !mum.qorientation;
                new_rc_seeds += mum.qorientation;

                mum.shift_start(
                    ti_1,
                    qi_1
                );
                assert(mum.check_equal(target, query, query_rc));
            });

            // prev_covered is from anchors that compute_invs() has already trimmed, so
            // trim the new ones before comparing. Its endpoints have to be in the same
            // coordinates as its anchors for that
            local_chain[0].shift_start(ti_1, qi_1);
            local_chain.back().shift_start(ti_1, qi_1);
            compute_invs(target, query, query_rc, local_chain);

            SOffset new_covered = local_chain[1].size();
            for (size_t j = 2; j < local_chain.size() - 1; ++j) {
                assert(local_chain[j].rend > local_chain[j - 1].rend);
                new_covered += local_chain[j].rend - std::max(local_chain[j].rbegin, local_chain[j - 1].rend);
            }

            if (verbose) {
                std::cout << "\tSwitch i: [" << it_b - best_chain.begin() << ":" << it_e - best_chain.begin() << ") "
                        << "(" << new_fw_seeds << " fwd and " << new_rc_seeds << " rc). "
                        << "rechaining locally: "
                        << prev_anchor_count << " -> " << new_anchor_count << " anchors. "
                        << "Coverage "
                        << prev_covered << " -> " << new_covered
                        << " / " << target_w.size() << ","
                        << query_w.size()
                        << "\n";
            }

            if (new_covered <= prev_covered) {
                if (verbose)
                    std::cout << "Switch i: " << i << " skipping.\n";
                continue;
            }

            if (std::distance(it_b, it_e) >= std::distance(jt_b, jt_e)) {
                std::copy(jt_b, jt_e, it_b);
                best_chain.erase(it_b + std::distance(jt_b, jt_e), it_e);
            } else {
                std::copy(jt_b, jt_b + std::distance(it_b, it_e), it_b);
                best_chain.insert(it_e, jt_b + std::distance(it_b, it_e), jt_e);
            }

            std::tie(inv_starts, inv_ends) = compute_invs(target, query, query_rc, best_chain);

            --i;
        }
    }

    if (verbose)
        std::cout << "Updated chain: " << old_chain_size << " -> " << best_chain.size() << "\n";
}