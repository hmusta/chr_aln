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
// can leave out the anchor of the best chain. It is kept as ForwardChaining::CHAINX, to
// compare against. With the penalties here, each base of the target has a penalty of
// more than one, so the bound that a chain is within is more than the length of the
// target, and both windows have all anchors.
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
// the bases of the target and of the query between the two have at least, where each
// base has the least of what it can have: unanchored, or in an inverted anchor if one
// has it. A base in an anchor has a penalty too, and the forward chain has that for
// most of its bases, so what an inversion has at least has to have it as well: the
// match penalty of a base of the target is shared with the base of the query across
// from it, see Bound, and the bases of both sequences are counted. The sum over the
// bases before a position is known for all positions that an anchor begins or ends
// at, so this is the difference of something for prev and something for next, and
// what can come before next is looked up by its part of it, the one with the least
// first. Once that is not less than what next can have, nothing else can be better.
//
// With the query as it is in the gaps, the gap before an inversion does not depend on
// next and the gap after it does not depend on prev, so the chains of inverted anchors
// from each first anchor are shared by all forward anchors, see Row. With the query
// inverted in the gaps, each gap depends on both, so each first anchor is tried with
// each forward anchor before, with the steps between the inverted anchors from the
// same rows, see try_starts(). In both cases, what the bases have at least is far
// below what the chains of inverted anchors have where these are dense, so a row also
// has the least over its chains of their penalty with what the gap after one has at
// least, and nothing more is looked at for a row if that is too much.
//
// With more than one thread, what does not depend on each other is done at the same
// time: before the forward anchors are gone through, the chain without inversions, the
// two lookups and the bounds of the two sequences, and for a forward anchor, the rows
// before it and the first anchors if there are many. The chain is the same for any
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

    // What the bases before each position that an anchor begins or ends at have at
    // least, as the sum of something for each base: what is between two positions of
    // the target and two of the query has at least what the sums rise by between the
    // two in both sequences together.
    //
    // A base that is gapped has gap_rate at least, and a base of the target and one of
    // the query in a stretch have stretch_rate between them at least. So an unanchored
    // base has t_rate in the target and q_rate in the query: neither is more than
    // gap_rate, and the two are not more than stretch_rate together. A base of the
    // target in an anchor has its match penalty, which is also for the base of the
    // query across from it. q_match of that is for the base of the query, the same for
    // all of them, and the rest is for the base of the target. q_match is not more than
    // the least match penalty of a base in an anchor, so the rest is never negative.
    //
    // The three sums are for what the bases can be: all if they are unanchored,
    // uncovered if they are unanchored or in an inverted anchor, as between two forward
    // anchors with an inversion between them, and free if they can be in any anchor. A
    // base that can be in an anchor has the lesser of the two
    struct Bound {
        ChainPenalty all = 0;
        ChainPenalty uncovered = 0;
        ChainPenalty free = 0;
    };

    struct AnchorBounds {
        Bound t_begin;
        Bound t_end;
        Bound q_begin;
        Bound q_end;
    };

    const ChainPenalty gap_rate = fwd_lookup.get_min_run_rate();
    const ChainPenalty stretch_rate = fwd_lookup.get_min_stretch_rate();
    const ChainPenalty t_rate = std::min(gap_rate, stretch_rate);
    const ChainPenalty q_rate = std::min(gap_rate, stretch_rate - t_rate);
    assert(inv_steps.get_min_run_rate() == gap_rate && inv_steps.get_min_stretch_rate() == stretch_rate);

    std::vector<AnchorBounds> fwd_bounds(num_fwd);
    std::vector<AnchorBounds> inv_bounds(num_inv);
    {
        // One pass over the positions of a sequence, with the anchors that are inverted
        // and all anchors, each in the order of where they begin. rate is what an
        // unanchored base has, and get_match gives what a base in an anchor has
        using Slots = std::vector<std::pair<SOffset, Bound*>>;
        using Spans = std::vector<std::pair<SOffset, SOffset>>;
        auto set_bounds = [&](SOffset len, Slots &slots, Spans &inv_spans, const Spans &spans, ChainPenalty rate,
                              const auto &get_match) {
            std::sort(slots.begin(), slots.end());
            std::sort(inv_spans.begin(), inv_spans.end());
            assert(std::is_sorted(spans.begin(), spans.end()));
            Bound bound;
            SOffset inv_end = 0;
            SOffset covered_end = 0;
            auto slot = slots.begin();
            auto inv_span = inv_spans.begin();
            auto span = spans.begin();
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

                const ChainPenalty matched = pos < covered_end ? std::min(rate, get_match(pos)) : rate;
                assert(matched >= 0);
                bound.all += rate;
                bound.uncovered += pos < inv_end ? matched : rate;
                bound.free += matched;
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

        // the least match penalty of a base of the target that is in an anchor
        std::sort(t_spans.begin(), t_spans.end());
        std::sort(q_spans.begin(), q_spans.end());
        ChainPenalty min_match = inf;
        SOffset matched_end = 0;
        for (const auto &[begin, end] : t_spans) {
            for (SOffset pos = std::max(begin, matched_end); pos < end; ++pos) {
                min_match = std::min(min_match, get_match_penalty(pos, pos + 1));
            }

            matched_end = std::max(matched_end, end);
        }

        const ChainPenalty q_match = std::min(q_rate, min_match);

        // the two sequences have nothing in common
        std::future<void> query_bounds_set = std::async(get_launch(2), [&] {
            set_bounds(query_len, q_slots, q_inv_spans, q_spans, q_rate, [&](SOffset) { return q_match; });
        });
        set_bounds(target_len, t_slots, t_inv_spans, t_spans, t_rate, [&](SOffset pos) {
            return get_match_penalty(pos, pos + 1) - q_match;
        });
        query_bounds_set.get();
    }

    // the least that the bases from one position to a later one have, which is nothing
    // if the second one is not later
    auto get_min_between = [](ChainPenalty from, ChainPenalty to) { return std::max<ChainPenalty>(to - from, 0); };

    // The sums give the bases of the target at least as much as those of the query, and
    // what they give stays a bound if the difference between the two rates is taken off
    // each base of the target and added to each base of the query: an anchor has as
    // many bases of the one as of the other, and an unanchored base of the target then
    // has q_rate and one of the query t_rate. So a part of a chain that has all of num_t
    // bases of the target and all of num_q bases of the query has this on top of what
    // the sums have for them
    const ChainPenalty rate_diff = t_rate - q_rate;
    assert(rate_diff >= 0);
    auto get_min_excess = [&](SOffset num_t, SOffset num_q) -> ChainPenalty {
        return num_q > num_t ? rate_diff * (num_q - num_t) : 0;
    };

    // a bound can be above what it is a bound of by rounding, but not by more than this
    const ChainPenalty slack = ChainLookup::slack;

    // no inversion has less than the penalty of opening one
    const ChainPenalty min_open_penalty = chain_score_model.get_inv_penalty(0, true);

    // A forward anchor after an inversion is not trimmed, so the inversion has its
    // match penalty after it
    auto get_fwd_penalty = [&](size_t f) { return get_match_penalty(fwd[f].rbegin, fwd[f].rend); };

    // In an inversion, the chain up to an inverted anchor has the target up to where
    // the anchor ends and the query back to where it begins. What the bases of the two
    // have at least if they are unanchored or in an inverted anchor is this, less what
    // is the same for all anchors. No step takes the penalty of a chain less this down
    auto get_inv_shift = [&](uint32_t x) -> ChainPenalty {
        return inv_bounds[x].t_end.uncovered - inv_bounds[x].q_begin.uncovered;
    };

    // The last anchor of an inversion can be trimmed at its end, which takes the match
    // penalty of what is trimmed off it from the penalty of a chain up to it. The bases
    // that are trimmed off are unanchored then, so they still have what the sums have
    // for them, and the chain is only short of its penalty with all of the anchor by
    // what the match penalty is more than that. This is the most that this can be,
    // which is nothing unless a base in an anchor has more than an unanchored one
    ChainPenalty max_end_short = 0;
    for (size_t x = 0; x < num_inv; ++x) {
        const AnchorBounds &bounds = inv_bounds[x];
        max_end_short = std::max(max_end_short,
                                 get_match_penalty(inv[x].rbegin, inv[x].rend)
                                    - (bounds.t_end.uncovered - bounds.t_begin.uncovered)
                                    - (bounds.q_end.uncovered - bounds.q_begin.uncovered));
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

    // The uncovered sums have less for each base of the target that an inverted anchor
    // has, wherever that anchor is in the query. An inversion between two forward
    // anchors only has inverted anchors with bases of the query between the two, and
    // most inverted anchors that are between them in the target are not there.
    //
    // So the query is cut into blocks, of twice a power of two bases each, that begin
    // every half of that. For each block, there are the runs of bases of the target
    // that the inverted anchors with a base in the block have, each with what the
    // bases of the runs before it are less by in the uncovered sum than in the one for
    // unanchored bases. That is what they are less by in the free sum too, since all
    // of them are in an anchor. first and last are the anchors that the run begins and
    // ends with.
    //
    // The bases of the query between two forward anchors are all in the block that
    // begins at or before the first of them, of the first level of which half a block
    // has as many bases or more. The inverted anchors of that block are the ones
    // between the two and some more, so what the target has between them with only
    // these is still not more than what an inversion between them has
    struct SavedRun {
        SOffset begin;
        uint32_t first;
        uint32_t last;
        ChainPenalty before;
    };

    struct SavedLevel {
        std::vector<size_t> begins;
        std::vector<SavedRun> runs;
    };

    const size_t min_saved_bits = 14;
    std::vector<SavedLevel> saved_levels;
    auto get_saved_at = [](const Bound &bound) { return bound.all - bound.free; };
    for (size_t bits = min_saved_bits; !saved_levels.size() || (static_cast<SOffset>(1) << (bits - 1)) < query_len;
            ++bits) {
        const size_t num_blocks = (static_cast<size_t>(query_len) >> bits) + 1;
        std::vector<std::pair<uint32_t, uint32_t>> block_anchors;
        for (uint32_t x = 0; x < num_inv; ++x) {
            const size_t last_block = static_cast<size_t>(inv[x].qend - 1) >> bits;
            for (size_t block = std::max<size_t>(static_cast<size_t>(inv[x].qbegin) >> bits, 1) - 1;
                    block <= last_block && block < num_blocks; ++block) {
                block_anchors.emplace_back(block, x);
            }
        }

        std::sort(block_anchors.begin(), block_anchors.end(), [&](const auto &a, const auto &b) {
            return std::make_tuple(a.first, inv[a.second].rbegin, a.second)
                    < std::make_tuple(b.first, inv[b.second].rbegin, b.second);
        });

        SavedLevel &level = saved_levels.emplace_back();
        level.begins.reserve(num_blocks + 1);
        auto it = block_anchors.begin();
        for (size_t block = 0; block < num_blocks; ++block) {
            level.begins.emplace_back(level.runs.size());
            ChainPenalty saved = 0;
            while (it != block_anchors.end() && it->first == block) {
                SavedRun run{ inv[it->second].rbegin, it->second, it->second, saved };
                for (; it != block_anchors.end() && it->first == block
                        && inv[it->second].rbegin <= inv[run.last].rend; ++it) {
                    if (inv[it->second].rend > inv[run.last].rend)
                        run.last = it->second;
                }

                saved += get_saved_at(inv_bounds[run.last].t_end) - get_saved_at(inv_bounds[run.first].t_begin);
                level.runs.emplace_back(run);
            }
        }

        level.begins.emplace_back(level.runs.size());
        assert(it == block_anchors.end());
    }

    // what the bases of the target before the position t are less by with the inverted
    // anchors of a block, where saved_at is get_saved_at() for t
    auto get_saved = [&](const SavedLevel &level, size_t block, SOffset t, ChainPenalty saved_at) -> ChainPenalty {
        const auto begin = level.runs.begin() + level.begins[block];
        const auto end = level.runs.begin() + level.begins[block + 1];
        auto run = std::partition_point(begin, end, [&](const SavedRun &run) { return run.begin < t; });
        if (run == begin)
            return 0;

        --run;
        return run->before - get_saved_at(inv_bounds[run->first].t_begin)
                + (t < inv[run->last].rend ? saved_at : get_saved_at(inv_bounds[run->last].t_end));
    };

    // What a step from the forward anchor a to the forward anchor b has at least, and
    // what an inversion between the two has at least on top of opening it: the bases
    // of the target and of the query between them, which are unanchored in a step, and
    // unanchored or in an inverted anchor in an inversion
    struct MinStep {
        ChainPenalty forward;
        ChainPenalty inverted;
    };

    auto get_min_step = [&](size_t a, size_t b) {
        const AnchorBounds &from = fwd_bounds[a];
        const AnchorBounds &to = fwd_bounds[b];
        const ChainPenalty min_excess = get_min_excess(std::max<SOffset>(fwd[b].rbegin - fwd[a].rend, 0),
                                                       std::max<SOffset>(fwd[b].qbegin - fwd[a].qend, 0));
        return MinStep{ get_min_between(from.t_end.all, to.t_begin.all)
                            + get_min_between(from.q_end.all, to.q_begin.all) + min_excess,
                        get_min_between(from.t_end.uncovered, to.t_begin.uncovered)
                            + get_min_between(from.q_end.uncovered, to.q_begin.uncovered) + min_excess };
    };

    // The same for an inversion between two forward anchors, with only the inverted
    // anchors of the block that has the bases of the query between the two, see
    // SavedLevel. It is not less than what get_min_step() gives, and takes two searches
    auto get_min_inversion = [&](size_t a, size_t b) -> ChainPenalty {
        const AnchorBounds &from = fwd_bounds[a];
        const AnchorBounds &to = fwd_bounds[b];
        const SOffset num_t = fwd[b].rbegin - fwd[a].rend;
        const SOffset num_q = fwd[b].qbegin - fwd[a].qend;
        ChainPenalty min_target = get_min_between(from.t_end.uncovered, to.t_begin.uncovered);
        if (num_t > 0 && num_q > 0) {
            const size_t bits = std::max<size_t>(std::bit_width(static_cast<size_t>(num_q - 1)), min_saved_bits);
            assert(bits - min_saved_bits < saved_levels.size());
            const SavedLevel &level = saved_levels[bits - min_saved_bits];
            const size_t block = static_cast<size_t>(fwd[a].qend) >> bits;
            const ChainPenalty saved = get_saved(level, block, fwd[b].rbegin, get_saved_at(to.t_begin))
                                        - get_saved(level, block, fwd[a].rend, get_saved_at(from.t_end));
            assert(to.t_begin.all - from.t_end.all - saved >= min_target - slack);
            min_target = std::max(min_target, to.t_begin.all - from.t_end.all - saved);
        }

        return min_target + get_min_between(from.q_end.uncovered, to.q_begin.uncovered)
                + get_min_excess(std::max<SOffset>(num_t, 0), std::max<SOffset>(num_q, 0));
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
    // ends, up to where the bases of the two sequences in between rule out all further
    // ones. One that a chain up to it has too much for already, by the bases before
    // where it ends, has none after it.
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
        // anchors from each one on, the least of that plus what the bases of the two
        // sequences before where the anchor begins have if they are unanchored or in
        // an inverted anchor. A later anchor can begin earlier in the query, and then
        // has less of that than there is, which is still not more than it has
        std::vector<ChainPenalty> min_to_end(num_fwd, inf);
        std::vector<ChainPenalty> min_from(num_fwd, inf);
        auto get_min_from = [&](size_t f) {
            return fwd_bounds[f].t_begin.uncovered + fwd_bounds[f].q_begin.uncovered + min_to_end[f];
        };

        min_to_end[num_fwd - 1] = 0;
        min_from[num_fwd - 1] = get_min_from(num_fwd - 1);
        for (size_t f = num_fwd - 1; f-- > 0; ) {
            const AnchorBounds &bounds = fwd_bounds[f];

            // a chain up to it has all bases before where it ends, which can be in
            // any anchor. This is the most that is of use, then the least so far
            ChainPenalty best = max_total - (bounds.t_end.free + bounds.q_end.free
                                                + get_min_excess(fwd[f].rend, fwd[f].qend));
            const ChainPenalty min_before = bounds.t_end.uncovered + bounds.q_end.uncovered;
            bool found = false;
            for (size_t b = f + 1; b < num_fwd; ++b) {
                if (min_from[b] - min_before - slack > best)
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

                const ChainPenalty min_after = min_to_end[b] + min_open_penalty + get_fwd_penalty(b);
                if (min_after + min_step.inverted <= best && fwd[f].rend < fwd[b].rbegin
                        && fwd[f].qend < fwd[b].qbegin) {
                    const ChainPenalty inverted = min_after + get_min_inversion(f, b);
                    if (inverted <= best && has_inv_between(f, b)) {
                        best = inverted;
                        found = true;
                    }
                }
            }

            if (found) {
                min_to_end[f] = best;
                max_useful[f] = max_total - best;
            }

            min_from[f] = std::min(min_from[f + 1], get_min_from(f));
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
    // negative as long as this has not been looked up. And for the inversions that end
    // with one of the anchors of the row up to this one, the least over these of the
    // penalty less what depends on that anchor in what the gaps around the inversion
    // have at least: get_end_shift() with the query inverted in the gaps, for each of
    // its two ways, and get_plain_end_shift() with the query as it is
    using EndShift = std::array<ChainPenalty, 2>;

    struct RowAnchor {
        uint32_t x;
        uint32_t last;
        ChainPenalty penalty;
        ChainPenalty before;
        size_t prev;
        EndShift min_ends;
        ChainPenalty min_plain_end;
    };

    // A row: its first anchor, what is trimmed off the start of that, and the forward
    // anchor before if it is for one only. The least penalty that a chain up to the
    // gap before can have with that gap, less what the query bases before where that
    // gap ends have at least if they are unanchored or in an inverted anchor: the gap
    // ends where the last anchor of the inversion begins, which is not the same for
    // all of them. What the penalty of a chain up to an anchor less get_row_shift()
    // was at most when the row was built, the inverted anchor up to before which it
    // was built, and its anchors, in their order
    struct Row {
        uint32_t first = 0;
        SOffset trim = 0;
        size_t prev = nidx;
        ChainPenalty min_before = 0;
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
    // in a tree each, with the least that a chain through the row can have less what
    // the forward anchor after it adds, negated, see get_min_row()
    std::vector<Row> rows(num_inv);
    size_t num_rows = 0;
    Row next_row;
    MaxTree<ChainPenalty> row_tree(num_inv);
    MaxTree<ChainPenalty> prev_row_tree(prev_rows.size());
    ChainLookup::TreeRanges row_ranges;
    ChainLookup::TreeRanges tree_ranges;

    // The forward anchors that are not left out, with what the bases before where one
    // ends have at least, less its penalty: the ones of the target if they are
    // unanchored, and the ones of the query if they are unanchored or in an inverted
    // anchor. The gap before an inversion has the target up to its first anchor, and
    // the query after the forward anchor before is in that gap or in the inversion. That
    // anchor ends before the first anchor in both sequences, so these are looked up
    // among the ones that end before a position in the target and before one in the
    // query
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
    ChainLookup::TreeRanges before_ranges;

    // how many of the first num forward anchors end before or at a target position
    auto get_num_before = [&](size_t num, SOffset pos) -> size_t {
        return std::partition_point(fwd.begin(), fwd.begin() + num, [&](const Ranges &anchor) {
            return anchor.rend <= pos;
        }) - fwd.begin();
    };

    // What Row has as min_before for an inversion of which the gap before ends at t
    // in the target, where t_all is what the bases before that have, and before q in
    // the query. The forward anchor before is among the first num_final, which are
    // final. It is inf if there is none
    auto get_min_before = [&](size_t num_final, SOffset t, ChainPenalty t_all, SOffset q) -> ChainPenalty {
        const size_t num_ranks = std::lower_bound(fwd_qends.begin(), fwd_qends.end(), q) - fwd_qends.begin();
        ChainPenalty min_before = inf;
        before_tree.for_each_best(num_ranks, get_num_before(num_final, t), before_ranges,
                                  [&](size_t, ChainPenalty value) {
            min_before = t_all - value;
            return false;
        });
        return min_before;
    };

    // the penalty of a chain of a row up to its first anchor: opening the inversion,
    // and what is left of that anchor
    auto get_first_penalty = [&](const Row &row) -> ChainPenalty {
        const Ranges &first = inv[row.first];
        return chain_score_model.get_inv_penalty(first.size(), true)
                + get_match_penalty(first.rbegin + row.trim, first.rend);
    };

    // What a chain through a row has at least, less what the forward anchor after it
    // adds, see get_min_after_row(), and less max_end_short. A chain up to the gap
    // before the inversion has min_before with what the query has up to where the last
    // anchor begins. Its penalty in the row less get_inv_shift() for that anchor is not
    // less than for the first one, and the gap after it has the query from where the
    // first anchor ends
    auto get_min_row = [&](const Row &row) -> ChainPenalty {
        return row.min_before + get_first_penalty(row) - get_inv_shift(row.first)
                - inv_bounds[row.first].q_end.all;
    };

    // What the forward anchor f adds to that: the target bases before where it begins,
    // which are unanchored or in an inverted anchor from where the last anchor ends,
    // the query bases before where it begins, which are unanchored from where the
    // first anchor ends, and its match penalty
    auto get_min_after_row = [&](size_t f) -> ChainPenalty {
        return fwd_bounds[f].t_begin.uncovered + fwd_bounds[f].q_begin.all + get_fwd_penalty(f);
    };

    // The row of the inverted anchor x can be looked at: all forward anchors that end
    // before it begins are among the first num_final, which are final
    auto add_row = [&](size_t x, size_t num_final) {
        Row &row = rows[x];
        row.first = x;
        row.min_before = get_min_before(num_final, inv[x].rbegin, inv_bounds[x].t_begin.all, inv[x].qend);
        if (row.min_before < inf)
            row_tree.set(x, -get_min_row(row));
    };

    // A chain from the first anchor of a row up to the inverted anchor x has at least
    // this on top of its penalty up to the first one: the bases of the target between
    // where the two end and the ones of the query between where they begin, which are
    // unanchored or in an inverted anchor.
    //
    // No step takes the penalty of a chain less this down, so if that is too much up
    // to an anchor, it is too much for all chains through that anchor, and a row is
    // only built for the anchors for which it is not, see extend_row()
    auto get_row_shift = [&](const Row &row, size_t x) -> ChainPenalty {
        return get_inv_shift(x) - get_inv_shift(row.first);
    };

    // A gap has at least t_rate per base of the target and q_rate per base of the
    // query, since all of its bases are unanchored. The same holds with the two rates
    // the other way around, and neither of the two ways is less for all gaps: if a gap
    // has more of the query, the first is less than it has. These are the rates of the
    // two ways
    const std::array<ChainPenalty, 2> t_rates{ t_rate, q_rate };
    const std::array<ChainPenalty, 2> q_rates{ q_rate, t_rate };

    // With the query inverted in the gaps, the gap after an inversion has the target
    // from where the last anchor ends, and the query from the forward anchor before up
    // to where the last anchor begins. For each way, it has at least this for the
    // target position t and the query position q of the forward anchors, less this for
    // the ones of the last anchor. If that anchor is trimmed, the gap has what is
    // trimmed off, which makes up for the match penalty that the chain has less then,
    // up to max_end_short
    auto get_end_shift = [&](SOffset t, SOffset q) {
        return EndShift{ t_rates[0] * t - q_rates[0] * q, t_rates[1] * t - q_rates[1] * q };
    };

    // With the query as it is in the gaps, the gap after an inversion has the target
    // from where the last anchor ends, which has t_rate per base, and the gap before it
    // has the query up to where that anchor begins, see Row. This is what the two have
    // for the last anchor, to take off what they have for the forward anchors. If the
    // anchor is trimmed, the same holds as for get_end_shift()
    auto get_plain_end_shift = [&](uint32_t x) -> ChainPenalty {
        return inv_bounds[x].t_end.all - inv_bounds[x].q_begin.uncovered;
    };

    // a new anchor of a row with the penalty of the chain up to it, after the ones
    // that the row has
    auto add_row_anchor = [&](Row &row, uint32_t x, uint32_t last, ChainPenalty penalty) {
        EndShift min_ends = get_end_shift(inv[x].rend, inv[x].qbegin);
        ChainPenalty min_plain_end = penalty - get_plain_end_shift(x);
        for (size_t way = 0; way < min_ends.size(); ++way) {
            min_ends[way] = penalty - min_ends[way];
            if (!row.anchors.empty())
                min_ends[way] = std::min(min_ends[way], row.anchors.back().min_ends[way]);
        }

        if (!row.anchors.empty())
            min_plain_end = std::min(min_plain_end, row.anchors.back().min_plain_end);

        row.anchors.emplace_back(x, last, penalty, -1, npos, min_ends, min_plain_end);
    };

    // A row with only its first anchor, for the anchors up to which the chain from it
    // has a penalty of max_shifted at most, less get_row_shift(). The others are in no
    // chain that is of use, so the ones of the row have the least penalty that there
    // is. The penalty of a chain up to an anchor is with all of that anchor. If it is
    // the last one and trimmed, see get_row_end(), the chain has less, so a row is
    // built for max_end_short more than what an inversion can have
    auto start_row = [&](Row &row, ChainPenalty max_shifted) {
        row.max_shifted = max_shifted;
        row.anchors.clear();
        add_row_anchor(row, row.first, none, get_first_penalty(row));
        row.end = row.first + 1;
    };

    // the inverted anchor x at the end of a row, if a chain from the first anchor up
    // to it has a penalty that the row is for. The anchors before it are in the row
    auto add_to_row = [&](Row &row, size_t x) {
        // after what is left of the first anchor in the target, and before it in the
        // query
        const Ranges &first = inv[row.first];
        const Ranges &r = inv[x];
        if (r.rbegin <= first.rbegin + row.trim || r.qend >= first.qend - row.trim)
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

        if (penalty - get_row_shift(row, x) - slack <= row.max_shifted)
            add_row_anchor(row, x, last, penalty);
    };

    // Builds a row up to before the inverted anchor end, for max_shifted at least. If
    // it was built for less, it is built again, for twice that or more
    auto extend_row = [&](Row &row, size_t end, ChainPenalty max_shifted) {
        if (row.anchors.empty()) {
            start_row(row, max_shifted);
        } else if (max_shifted > row.max_shifted) {
            start_row(row, std::max(max_shifted, 2 * row.max_shifted));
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

        // An inversion of the row that ends with an anchor has at least this on top of
        // the penalty of the chain up to that anchor less get_inv_shift() for it, see
        // get_min_row(), and that is not less than for the first anchor
        const ChainPenalty first_shift = get_inv_shift(row.first);
        const ChainPenalty min_rest = row.min_before + next_bounds.t_begin.uncovered + min_after_in_query
                                        + next_penalty - max_end_short;
        if (min_rest + get_first_penalty(row) - first_shift - slack >= get_limit())
            return;

        extend_row(row, inv_before[f], get_limit() - min_rest + first_shift + slack);

        // the anchors of the row that are before the forward anchor, of which no
        // chain with the gaps around it has less than this, see get_plain_end_shift()
        const size_t num_ends = std::partition_point(row.anchors.begin(), row.anchors.end(),
                                                     [&](const RowAnchor &anchor) {
                                                         return anchor.x < inv_before[f];
                                                     }) - row.anchors.begin();
        if (!num_ends || row.min_before + row.anchors[num_ends - 1].min_plain_end + next_bounds.t_begin.all
                            + min_after_in_query + next_penalty - max_end_short - slack >= get_limit())
            return;

        for (uint32_t k = 0; k < num_ends; ++k) {
            RowAnchor &anchor = row.anchors[k];
            const Ranges &last = inv[anchor.x];

            // the target has to advance from the last anchor to the forward anchor after
            if (next.size() && (last.rbegin >= next.rbegin || last.rend >= next.rend))
                continue;

            // The gap before ends where this anchor begins in the query or later. The
            // gap after has the target from where it ends, also if it is trimmed, which
            // is the more of what the two ways give for it
            const ChainPenalty min_before = row.min_before + inv_bounds[anchor.x].q_begin.uncovered;
            const SOffset t_after = std::max<SOffset>(next.rbegin - last.rend, 0);
            const ChainPenalty min_after = std::max(t_rates[0] * t_after + q_rates[0] * q_after,
                                                    t_rates[1] * t_after + q_rates[1] * q_after);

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
            if (min_before + anchor.penalty - max_trimmed + min_after + next_penalty - slack >= get_limit())
                continue;

            // The inversion that ends with this anchor with end_trim bases trimmed off
            // it, after the forward anchor prev, or after the best one if that is npos
            auto try_end = [&](SOffset end_trim, size_t prev) {
                auto [penalty, before] = get_row_end(row, k, end_trim);
                if (penalty == inf)
                    return;

                // the chain up to the gap before with that gap, if it was looked up,
                // and what it has at least if not
                const ChainPenalty known_before = prev == npos && !row.trim && !end_trim && anchor.before >= 0
                    ? anchor.before
                    : min_before;
                if (known_before + penalty + min_after + next_penalty - slack >= get_limit())
                    return;

                const SOffset q_in = last.qbegin + end_trim;
                penalty += get_gap_penalty(last.rend - end_trim, next.rbegin, q_out, next.qbegin) + next_penalty;
                if (known_before + penalty - slack >= get_limit())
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

    // What a thread has for what it tries before a forward anchor, rows or first
    // anchors: the best inversion of the ones so far and which of them it is of, and
    // the one of what it is at. For a row, the ranges of its lookups, and for a first
    // anchor that the forward anchors around it trim, its row and the inverted anchors
    // that can come after it
    struct Thread {
        Best best;
        size_t item = 0;
        Best tried;
        ChainLookup::TreeRanges lookup_ranges;
        Row trimmed_row;
        std::vector<uint32_t> after;
    };

    std::vector<Thread> threads(num_threads);

    // how many rows, and how many first anchors, there have to be for all threads
    const size_t min_parallel_rows = 64;
    const size_t min_parallel_starts = 16;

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

    // The least that an inversion between the forward anchors f_prev and f has at an
    // inverted anchor with the query inverted in the gaps: the gap before it as the
    // first anchor, the gap after it as the last one, and what is after it as the first
    // one, which has the target from where it ends to f, and the query from f_prev to
    // where it begins. The bases of the gaps are unanchored, and the ones after the
    // first anchor are unanchored or in an inverted anchor
    auto get_min_pair_start = [&](size_t f_prev, size_t f, uint32_t x) {
        return get_min_between(fwd_bounds[f_prev].t_end.all, inv_bounds[x].t_begin.all)
                + get_min_between(inv_bounds[x].q_end.all, fwd_bounds[f].q_begin.all);
    };

    auto get_min_pair_end = [&](size_t f_prev, size_t f, uint32_t x) {
        return get_min_between(inv_bounds[x].t_end.all, fwd_bounds[f].t_begin.all)
                + get_min_between(fwd_bounds[f_prev].q_end.all, inv_bounds[x].q_begin.all);
    };

    auto get_min_pair_rest = [&](size_t f_prev, size_t f, uint32_t x) {
        return get_min_between(inv_bounds[x].t_end.uncovered, fwd_bounds[f].t_begin.uncovered)
                + get_min_between(fwd_bounds[f_prev].q_end.uncovered, inv_bounds[x].q_begin.uncovered);
    };

    // the match penalty that is left of an inverted anchor as the first one of an
    // inversion at least, which is with what is trimmed off it if it is the last one too
    auto get_min_kept = [&](const Ranges &r, const Trims &trims) -> ChainPenalty {
        return trims.start + trims.end < static_cast<SOffset>(r.size())
            ? get_match_penalty(r.rbegin + trims.start, r.rend - trims.end)
            : 0;
    };

    // What an inversion between them from the inverted anchor x as its first anchor has
    // at least after a chain from it, on top of the penalty of that chain less
    // get_row_shift(): the target bases from where the last anchor ends to f, and the
    // query bases from f_prev to where it begins, less max_end_short
    auto get_min_pair_shift = [&](size_t f_prev, size_t f, uint32_t x) -> ChainPenalty {
        return fwd_bounds[f].t_begin.uncovered - fwd_bounds[f_prev].q_end.uncovered - get_inv_shift(x);
    };

    // The inversions before the forward anchor f from the inverted anchor x as their
    // first anchor, with the query inverted in the gaps, after each of the forward
    // anchors f_prevs. The row of x is built for all of them. best has the least
    // penalty of a chain up to f so far, and max_penalty is the most that is of use. If
    // one of the inversions gives less than both, best is that. Nothing that is shared
    // is changed
    auto try_start = [&](uint32_t x, const std::vector<size_t> &f_prevs, size_t f, Best &best,
                         ChainPenalty max_penalty, Thread &thread) {
        const Ranges &next = fwd[f];
        const Ranges &first = inv[x];
        const ChainPenalty next_penalty = get_fwd_penalty(f);
        const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(first.size(), true);
        for (size_t f_prev : f_prevs) {
            const Ranges &prev = fwd[f_prev];
            if (prev.rend >= next.rbegin || prev.qend >= next.qbegin)
                continue;

            const Trims trims = get_trims(prev, next, first);
            if (!trims.can_start)
                continue;

            // what the inversion alone has to have less than, without the forward
            // anchors around it
            auto get_limit = [&] {
                return std::min(best.penalty, max_penalty) - bests[f_prev].penalty - next_penalty;
            };

            const ChainPenalty min_rest = open_penalty + get_min_kept(first, trims) + get_min_pair_rest(f_prev, f, x);
            if (get_min_pair_start(f_prev, f, x) + min_rest - slack >= get_limit())
                continue;

            const ChainPenalty start_penalty = get_inv_start_penalty(prev, next, first, trims.start);
            if (start_penalty + min_rest - slack >= get_limit())
                continue;

            // The row of the first anchor. If it is trimmed, that is one for this
            // forward anchor before, of the inverted anchors that can be between the two
            const Row *row = &rows[x];
            if (trims.start) {
                thread.after.clear();
                for_each_inv_within(x + 1, inv_before[f], prev.qend - max_inv_len + 1, next.qbegin, [&](uint32_t y) {
                    if (inv[y].qend > prev.qend)
                        thread.after.emplace_back(y);
                });
                std::sort(thread.after.begin(), thread.after.end());
                thread.trimmed_row.first = x;
                thread.trimmed_row.trim = trims.start;
                start_row(thread.trimmed_row,
                          get_limit() - start_penalty - get_min_pair_shift(f_prev, f, x) + max_end_short + slack);
                for (uint32_t y : thread.after) {
                    add_to_row(thread.trimmed_row, y);
                }

                row = &thread.trimmed_row;
            }

            // the anchors of the row that are before the forward anchor, of which no
            // chain with the gap after it has less than this, see get_end_shift()
            const size_t num_ends = std::partition_point(row->anchors.begin(), row->anchors.end(),
                                                         [&](const RowAnchor &anchor) {
                                                             return anchor.x < inv_before[f];
                                                         }) - row->anchors.begin();
            if (!num_ends)
                continue;

            const EndShift end_shift = get_end_shift(next.rbegin, prev.qend);
            const EndShift &min_ends = row->anchors[num_ends - 1].min_ends;
            if (start_penalty + std::max(min_ends[0] + end_shift[0], min_ends[1] + end_shift[1]) - max_end_short
                    - slack >= get_limit())
                continue;

            for (uint32_t k = 0; k < num_ends; ++k) {
                // the last anchor, which the two forward anchors can trim
                const uint32_t y = row->anchors[k].x;
                const Ranges &last = inv[y];
                const Trims end_trims = k ? get_trims(prev, next, last) : trims;
                if (!end_trims.can_end)
                    continue;

                // the penalty of the row is with all of it
                const ChainPenalty trimmed = end_trims.end ? get_match_penalty(last.rend - end_trims.end, last.rend)
                                                           : 0;
                if (start_penalty + row->anchors[k].penalty - trimmed + get_min_pair_end(f_prev, f, y) - slack
                        >= get_limit())
                    continue;

                const auto [penalty, before] = get_row_end(*row, k, end_trims.end);
                if (start_penalty + penalty >= get_limit())
                    continue;

                const ChainPenalty end_penalty = get_inv_end_penalty(prev, next, last, end_trims.end);
                if (start_penalty + penalty + end_penalty >= get_limit())
                    continue;

                best.penalty = bests[f_prev].penalty + start_penalty + penalty + end_penalty + next_penalty;
                best.last = f_prev;
                get_row_anchors(*row, k, before, best.inv);
            }
        }
    };

    // The inversions before the forward anchor f with the query inverted in the gaps,
    // after each of the forward anchors f_prevs. Then the gap before one is between the
    // target up to its first anchor and the query after that anchor, and the gap after
    // it between the target from its last anchor and the query before that anchor.
    // Both depend on both forward anchors, so each first anchor is tried with each of
    // the forward anchors before, but the steps between the anchors depend on neither,
    // and are the ones of the rows.
    //
    // Most first anchors can give less with none of the forward anchors before, which
    // is found for all of these at once. For each way, the gap before an inversion has
    // at least something for the forward anchor before plus something for the first
    // anchor and the forward anchor after, and so has the gap after it, see
    // get_end_shift(). So an inversion has at least the least over the forward anchors
    // before of their penalty with their part of the two gaps, plus the rest, which
    // does not depend on them.
    //
    // So that this can be on all threads, it is in three steps. The first anchors, with
    // what the bases after one have at least if they are unanchored or in an inverted
    // anchor, which gives what its row has to be built for. Then their rows, each built
    // once, of which the ones are kept that can give less with the chains that the row
    // has. And then the inversions from each of these, see try_start()
    struct Start {
        uint32_t x;
        ChainPenalty max_shifted;
    };

    std::vector<Start> starts;
    std::vector<uint32_t> start_anchors;
    auto try_starts = [&](const std::vector<size_t> &f_prevs, size_t f, Best &best, ChainPenalty max_penalty) {
        if (f_prevs.empty())
            return;

        const Ranges &next = fwd[f];
        const ChainPenalty limit = std::min(best.penalty, max_penalty) - get_fwd_penalty(f);

        // The least over the forward anchors before of their penalty less their part
        // of the gaps, for each way of the gap before and of the gap after. And the same
        // with what the query bases before where one ends have at least in place of the
        // gap after, which has the query from there
        std::array<std::array<ChainPenalty, 2>, 2> min_prev{{ { inf, inf }, { inf, inf } }};
        std::array<ChainPenalty, 2> min_prev_uncovered{ inf, inf };
        size_t inv_begin = num_inv;
        SOffset min_qend = query_len;
        for (size_t f_prev : f_prevs) {
            const Ranges &prev = fwd[f_prev];
            for (size_t before = 0; before < 2; ++before) {
                const ChainPenalty penalty = bests[f_prev].penalty - t_rates[before] * prev.rend;
                min_prev_uncovered[before] = std::min(min_prev_uncovered[before],
                                                      penalty - fwd_bounds[f_prev].q_end.uncovered);
                for (size_t after = 0; after < 2; ++after) {
                    min_prev[before][after] = std::min(min_prev[before][after], penalty - q_rates[after] * prev.qend);
                }
            }

            inv_begin = std::min(inv_begin, inv_before[f_prev]);
            min_qend = std::min<SOffset>(min_qend, prev.qend);
        }

        // the part of the gap before of a first anchor and the forward anchor after
        auto get_start_shift = [&](const Ranges &first, size_t way) -> ChainPenalty {
            return t_rates[way] * first.rbegin + q_rates[way] * (next.qbegin - first.qend);
        };

        // The first anchors: the query has to advance from one to the forward anchor
        // after. What the forward anchors trim off one is in the gaps, which makes up
        // for the match penalty that the chain has less then, up to max_end_short at
        // each end
        const ChainPenalty max_short = 2 * max_end_short + slack;
        start_anchors.clear();
        for_each_inv_within(inv_begin, inv_before[f], min_qend - max_inv_len + 1, next.qbegin, [&](uint32_t x) {
            if (!next.size() || (inv[x].qend < next.qend && inv[x].qbegin < next.qbegin))
                start_anchors.emplace_back(x);
        });
        std::sort(start_anchors.begin(), start_anchors.end());
        starts.clear();
        for (uint32_t x : start_anchors) {
            const Ranges &first = inv[x];
            const ChainPenalty min_before = std::max(min_prev_uncovered[0] + get_start_shift(first, 0),
                                                     min_prev_uncovered[1] + get_start_shift(first, 1));
            const ChainPenalty min_after = fwd_bounds[f].t_begin.uncovered - get_inv_shift(x);
            const ChainPenalty first_penalty = chain_score_model.get_inv_penalty(first.size(), true)
                                                + get_match_penalty(first.rbegin, first.rend);
            if (min_before + first_penalty + min_after - max_short < limit)
                starts.emplace_back(x, limit - min_before - min_after + max_short);
        }

        run_all(starts.size(), min_parallel_rows, [&](size_t i, Thread&) {
            extend_row(rows[starts[i].x], inv_before[f], starts[i].max_shifted);
        });

        std::erase_if(starts, [&](const Start &start) {
            const Row &row = rows[start.x];
            const size_t num_ends = std::partition_point(row.anchors.begin(), row.anchors.end(),
                                                         [&](const RowAnchor &anchor) {
                                                             return anchor.x < inv_before[f];
                                                         }) - row.anchors.begin();
            assert(num_ends);
            const EndShift &min_ends = row.anchors[num_ends - 1].min_ends;
            ChainPenalty min_penalty = -inf;
            for (size_t before = 0; before < 2; ++before) {
                for (size_t after = 0; after < 2; ++after) {
                    min_penalty = std::max(min_penalty,
                                           min_prev[before][after] + get_start_shift(inv[start.x], before)
                                            + min_ends[after] + t_rates[after] * next.rbegin);
                }
            }

            return min_penalty - max_short >= limit;
        });

        try_all(starts.size(), min_parallel_starts, best, [&](size_t i, Thread &thread) {
            try_start(starts[i].x, f_prevs, f, thread.tried, max_penalty, thread);
        });
    };

    // The forward anchors of which the penalty is final, with that penalty less the
    // least that the bases of the two sequences before where they end have if they are
    // unanchored or in an inverted anchor. The tree gives the highest value first, so
    // it has this negated
    MaxTree<ChainPenalty> prev_tree(num_fwd);
    auto add_final = [&](size_t f) {
        const ChainPenalty penalty = bests[f].penalty;
        const AnchorBounds &bounds = fwd_bounds[f];
        assert(penalty < inf);
        if (fwd_lookup.has_lookups())
            fwd_lookup.add(f, penalty);

        prev_tree.set(f, bounds.t_end.uncovered + bounds.q_end.uncovered - penalty);
        before_tree.set(qend_ranks[f], f, bounds.t_end.all + bounds.q_end.uncovered - penalty);

        // its rows: the gap before them has no target bases
        for (uint32_t r : rows_of_prev[f]) {
            Row &row = prev_rows[r];
            row.min_before = penalty - bounds.q_end.uncovered;
            prev_row_tree.set(r, -get_min_row(row));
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
        if (max_useful[f] < 0)
            continue;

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
            // the rows that an inversion of can give less, the ones for which it has
            // the least first
            const ChainPenalty min_after_row = get_min_after_row(f) - max_end_short;
            tried_rows.clear();
            row_tree.for_each_best(0, num_inv_before, row_ranges, [&](size_t x, ChainPenalty value) {
                if (min_after_row - value - slack >= get_limit())
                    return false;

                tried_rows.emplace_back(&rows[x]);
                return true;
            });
            prev_row_tree.for_each_best(0, prev_rows.size(), row_ranges, [&](size_t r, ChainPenalty value) {
                if (min_after_row - value - slack >= get_limit())
                    return false;

                if (prev_rows[r].first < num_inv_before)
                    tried_rows.emplace_back(&prev_rows[r]);

                return true;
            });
            try_all(tried_rows.size(), min_parallel_rows, best, [&](size_t i, Thread &thread) {
                try_row(*tried_rows[i], f, thread.tried, max_penalty, thread.lookup_ranges);
            });

            // the rows of the first anchors that this forward anchor trims, which are
            // tried if they can give less
            for (uint32_t x : firsts_at_next[f]) {
                if (x >= num_inv_before)
                    continue;

                next_row.first = x;
                next_row.trim = inv[x].qend - next.qbegin;
                next_row.min_before = get_min_before(f, inv[x].rbegin + next_row.trim, inv_bounds[x].t_begin.all,
                                                     next.qbegin);
                next_row.anchors.clear();
                if (next_row.min_before < inf)
                    try_row(next_row, f, best, max_penalty, tree_ranges);
            }
        }

        // the forward anchors that an inversion between them and this one with the
        // query inverted in the gaps can give less, the ones for which it has the least
        // first
        const ChainPenalty min_after = min_open_penalty + next_bounds.t_begin.uncovered
                                        + next_bounds.q_begin.uncovered + next_penalty;
        prevs.clear();
        if (num_inv_before) {
            prev_tree.for_each_best(0, f, tree_ranges, [&](size_t before, ChainPenalty value) {
                if (min_after - value - slack >= get_limit())
                    return false;

                if (inv_before[before] < num_inv_before) {
                    const ChainPenalty min_around = bests[before].penalty + min_open_penalty + next_penalty - slack;
                    if (min_around + get_min_step(before, f).inverted < get_limit()
                            && min_around + get_min_inversion(before, f) < get_limit())
                        prevs.emplace_back(before);
                }

                return true;
            });
        }

        try_starts(prevs, f, best, max_penalty);

        // no chain through it is the best one
        if (best.penalty > max_penalty) {
            best = Best{ inf, npos, {} };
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