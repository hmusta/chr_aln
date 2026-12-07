#include "chaining.hpp"

#include "chain_lookup.hpp"
#include "max_tree.hpp"
#include "repeat_aligner.hpp"

#include <bit>

#include <omp.h>
#include <progress_bar.hpp>


void print_chain(std::ostream &out,
                 std::string_view theader,
                 std::string_view target,
                 std::string_view qheader,
                 std::string_view query,
                 const std::vector<Ranges> &chain,
                 long double chain_score) {
    out << "Chain score:\t" << chain_score << " with ";
    if (chain.empty()) {
        out << "0 anchors" << std::endl;
        return;
    }

    Diag target_diag = static_cast<ssize_t>(target.size()) - static_cast<ssize_t>(query.size());
    size_t begin_i = 0;
    auto front_it = chain.begin();
    if (front_it->size() == 0) {
        ++front_it;
        ++begin_i;
        assert(front_it != chain.end());
    }
    size_t end_i = chain.size();
    auto back_it = chain.rbegin();
    if (back_it->size() == 0) {
        ++back_it;
        --end_i;
        assert(back_it != chain.rend());
    }

    out << (back_it.base() - front_it) << " anchors" << "\n"
        << "t: " << front_it->rbegin + 1 << "-" << back_it->rend
        << " / " << target.size() << "\t"
        << "q: " << front_it->qbegin + 1 << "-" << back_it->qend
        << " / " << query.size() << std::endl;


    for (size_t i = begin_i; i < end_i; ++i) {
        out << "i: " << i << "\t"
            << orientation_to_char(chain[i].rorientation) << "\t" << theader << ":"
            << chain[i].rbegin + 1 << "-" << chain[i].rend << "\t"
            << orientation_to_char(chain[i].qorientation) << "\t" << qheader << ":"
            << chain[i].qbegin + 1 << "-" << chain[i].qend << "\t"
            << chain[i].size() << "\t"
            << chain[i].diag() << " / " << target_diag << "\t"
            << "(" << chain[i].left_trim << "," << chain[i].right_trim << ")" << "\t"
            << chain[i].entropy << "\t"
            << chain[i].entropy / chain[i].size()
            << std::endl;
    }
}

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

    // Neither of the two gets less with more bases if the gap penalty does not get less
    // per base, and if no more bases are estimated to mismatch in a shorter stretch
    // than in a longer one. Otherwise there is no window, and all anchors are tried
    bool has_window = chain_score_model.m + 2 * chain_score_model.c1 >= 0 && chain_score_model.h >= 0
                        && chain_score_model.open >= 0 && chain_score_model.c2 >= 0
                        && chain_score_model.m >= chain_score_model.x;
    for (size_t len = 1; has_window && len < chain_score_model.est_mismatches.size() + 2; ++len) {
        has_window = chain_score_model.get_match_mismatch_estimate(len).second
                        >= chain_score_model.get_match_mismatch_estimate(len - 1).second;
    }

    // No step from an anchor that ends dist bases before another one begins in the
    // target has a penalty of less than this. If the two overlap in the query, the gap
    // is longer than dist. If not, then at least half of the dist bases are in the
    // unanchored stretch, or at least half of them are in the gap
    auto get_min_penalty = [&](SOffset dist) -> ChainPenalty {
        const SOffset half = (dist + 1) / 2;
        return std::min(lookup.get_min_gap_penalty(half), lookup.get_stretch_penalty(half));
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

    // The first bound: one and a half times what the target bases that no anchor has
    // would have as a penalty if all of them were in unanchored stretches, as the paper
    // has it for a penalty of one per base. Then four times as much each time
    const ChainPenalty ramp_up = 4;
    ChainPenalty bound = 100;
    {
        SOffset covered_end = 0;
        SOffset num_uncovered = 0;
        std::vector<std::pair<SOffset, SOffset>> spans;
        spans.reserve(size);
        for (const Ranges &anchor : anchors) {
            spans.emplace_back(anchor.rbegin, anchor.rend);
        }

        std::sort(spans.begin(), spans.end());
        for (const auto &[rbegin, rend] : spans) {
            num_uncovered += std::max<SOffset>(rbegin - covered_end, 0);
            covered_end = std::max(covered_end, rend);
        }

        bound = std::max<ChainPenalty>(bound, 1.5L * 2 * (chain_score_model.m - chain_score_model.x)
                                                    * chain_score_model.c2 * num_uncovered);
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

        ProgressBar progress_bar(size - 1, "Chaining", std::cerr, !show_progress);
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

        ProgressBar progress_bar(size - 1, "Chaining", std::cerr, !show_progress);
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
// An anchor has no penalty. The forward anchors are not trimmed for an inversion, the
// inversion is trimmed for them: its first anchor at its start, by the bases that prev
// has of it in the target or next has of it in the query, and its last anchor at its
// end, by the bases that prev has of it in the query or next has of it in the target.
// What is trimmed off is in the gaps. What is left of the two has to be in order with
// the anchors next to them, so only the first anchor can be trimmed at its start and
// only the last one at its end.
//
// The forward anchors are gone through in the order of their target ends. All anchors
// that one can come after are before it, so their penalties are final: the best
// forward anchor before it is looked up, and then the forward anchors that an inversion
// between them and it can be better than that. An inversion between prev and next has
// at least the penalty of opening it plus, for each base of the target between the two
// that no inverted anchor has, the least that an unanchored base has, see
// get_min_unanchored_penalty(). The same holds for the query. The sum over the bases
// before a position is known for all positions that an anchor begins or ends at, so
// this is the difference of something for prev and something for next, and the
// forward anchors are looked up by their part of it, the one with the least first.
// Once that is not less than what next has, no other one can be better.
//
// For such a pair, the inversions between them are chained from each anchor that can
// be first, for the gaps that the query is not inverted in, since each of these depends
// on the first and on the last anchor. With the query inverted in them, the gap before
// only depends on the first anchor and the gap after only on the last one, so one pass
// over the anchors is enough. What cannot get below the best one so far is left out,
// by the same sums over the bases of the gaps.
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
    const size_t num_threads = std::max<size_t>(nthreads, 1);
    const ChainPenalty inf = std::numeric_limits<ChainPenalty>::infinity();
    const SOffset target_len = target.size();
    const SOffset query_len = query.size();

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
    // their penalty is final. For the anchors of an inversion, each thread has a copy of
    // inv_steps to add the anchors of the chain that it is building to
    ChainLookup fwd_lookup(target_idx, query_idx, target, query, chain_score_model, fwd);
    const ChainLookup inv_steps(target_idx, query_rc_idx, target, query_rc, chain_score_model, inv_rc);
    std::vector<ChainLookup> inv_lookups;
    if (inv_steps.has_lookups()) {
        inv_lookups.reserve(num_threads);
        for (size_t thread = 0; thread < num_threads; ++thread) {
            inv_lookups.emplace_back(inv_steps);
        }
    }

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

    // The penalty of the step from the inverted anchor a to the inverted anchor b in an
    // inversion, if start_trim bases are trimmed off the start of a and end_trim bases
    // off the end of b, or inf if b cannot come after a then. What is left of the two
    // has to be in order. The gaps between them are the same as without the trims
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

    // the penalty of the gaps around an inversion between prev and next of which the
    // first anchor is first, trimmed by start_trim bases, and the last one last, trimmed
    // by end_trim bases: with the query as it is, and with the query inverted
    auto get_gaps_penalty = [&](const Ranges &prev, const Ranges &next, const Ranges &first, SOffset start_trim,
                                const Ranges &last, SOffset end_trim) -> ChainPenalty {
        return get_gap_penalty(prev.rend, first.rbegin + start_trim, prev.qend, last.qbegin + end_trim)
                + get_gap_penalty(last.rend - end_trim, next.rbegin, first.qend - start_trim, next.qbegin);
    };

    auto get_inv_start_penalty = [&](const Ranges &prev, const Ranges &next, const Ranges &first,
                                     SOffset start_trim) -> ChainPenalty {
        return get_inv_gap_penalty(prev.rend, first.rbegin + start_trim, first.qend - start_trim, next.qbegin);
    };

    auto get_inv_end_penalty = [&](const Ranges &prev, const Ranges &next, const Ranges &last,
                                   SOffset end_trim) -> ChainPenalty {
        return get_inv_gap_penalty(last.rend - end_trim, next.rbegin, prev.qend, last.qbegin + end_trim);
    };

    // The least that the bases before each position that an anchor begins or ends at
    // have if they are unanchored: all of them, and the ones that no inverted anchor
    // has. For the query, a base has the least of what it has in the query and in its
    // reverse complement, so this holds for both
    struct Bound {
        ChainPenalty all = 0;
        ChainPenalty uncovered = 0;
    };

    struct AnchorBounds {
        Bound t_begin;
        Bound t_end;
        Bound q_begin;
        Bound q_end;
    };

    std::vector<AnchorBounds> fwd_bounds(num_fwd);
    std::vector<AnchorBounds> inv_bounds(num_inv);
    {
        // one pass over the positions of a sequence, with the anchors that are inverted
        // in the order of where they begin
        using Slots = std::vector<std::pair<SOffset, Bound*>>;
        using Spans = std::vector<std::pair<SOffset, SOffset>>;
        auto set_bounds = [](SOffset len, Slots &slots, Spans &spans, const auto &get_min_penalty) {
            std::sort(slots.begin(), slots.end());
            std::sort(spans.begin(), spans.end());
            Bound bound;
            SOffset covered_end = 0;
            auto slot = slots.begin();
            auto span = spans.begin();
            for (SOffset pos = 0; slot != slots.end(); ++pos) {
                for (; slot != slots.end() && slot->first == pos; ++slot) {
                    *slot->second = bound;
                }

                if (pos >= len)
                    break;

                for (; span != spans.end() && span->first <= pos; ++span) {
                    covered_end = std::max(covered_end, span->second);
                }

                const ChainPenalty min_penalty = get_min_penalty(pos);
                assert(min_penalty >= 0);
                bound.all += min_penalty;
                if (pos >= covered_end)
                    bound.uncovered += min_penalty;
            }

            assert(slot == slots.end());
        };

        Slots t_slots;
        Slots q_slots;
        Spans t_spans;
        Spans q_spans;
        for (size_t f = 0; f < num_fwd; ++f) {
            t_slots.emplace_back(fwd[f].rbegin, &fwd_bounds[f].t_begin);
            t_slots.emplace_back(fwd[f].rend, &fwd_bounds[f].t_end);
            q_slots.emplace_back(fwd[f].qbegin, &fwd_bounds[f].q_begin);
            q_slots.emplace_back(fwd[f].qend, &fwd_bounds[f].q_end);
        }

        for (size_t x = 0; x < num_inv; ++x) {
            t_slots.emplace_back(inv[x].rbegin, &inv_bounds[x].t_begin);
            t_slots.emplace_back(inv[x].rend, &inv_bounds[x].t_end);
            q_slots.emplace_back(inv[x].qbegin, &inv_bounds[x].q_begin);
            q_slots.emplace_back(inv[x].qend, &inv_bounds[x].q_end);
            t_spans.emplace_back(inv[x].rbegin, inv[x].rend);
            q_spans.emplace_back(inv[x].qbegin, inv[x].qend);
        }

        set_bounds(target_len, t_slots, t_spans, [&](SOffset pos) {
            return fwd_lookup.get_min_unanchored_penalty(false, pos);
        });
        set_bounds(query_len, q_slots, q_spans, [&](SOffset pos) {
            return std::min(fwd_lookup.get_min_unanchored_penalty(true, pos),
                            inv_steps.get_min_unanchored_penalty(true, query_len - 1 - pos));
        });
    }

    // the least that the bases from one position to a later one have, which is nothing
    // if the second one is not later
    auto get_min_between = [](ChainPenalty from, ChainPenalty to) { return std::max<ChainPenalty>(to - from, 0); };

    // a bound can be above what it is a bound of by rounding, but not by more than this
    const ChainPenalty slack = ChainLookup::slack;

    // no inversion has less than the penalty of opening one
    const ChainPenalty min_open_penalty = chain_score_model.get_inv_penalty(0, true);

    // An inverted anchor between two forward anchors that can be in an inversion between
    // them: which one it is, what is trimmed off it as the first and as the last anchor
    // and whether it can be these. Then, for the chains with the query inverted in the
    // gaps: the least penalty up to it as the first anchor, with the gap before it, the
    // least up to it as a later one, the anchor before it for that and whether that one
    // is the first. And for the chains from one first anchor: the least penalty up to
    // it, and the anchor before it for that. The anchors are numbered by where they are
    // among these
    struct PairAnchor {
        uint32_t x;
        Trims trims;
        ChainPenalty start;
        ChainPenalty ext;
        uint32_t last;
        bool from_start;
        ChainPenalty row;
        uint32_t row_last;
    };

    // what each thread has for the pair that it is at
    struct PairTable {
        std::vector<PairAnchor> anchors;
        std::vector<uint32_t> slots;
        std::vector<uint32_t> trimmed_starts;
        std::vector<std::pair<ChainPenalty, uint32_t>> starts;
        std::vector<uint32_t> in_row;
        ChainLookup::TreeRanges tree_ranges;
    };

    std::vector<PairTable> tables(num_threads);
    for (PairTable &table : tables) {
        table.slots.resize(num_inv);
    }

    // The inversion between the forward anchors prev and next with the least penalty, if
    // that is less than max_penalty: the penalty, and the anchors, from its last one to
    // its first one. Of the ones with the least, the first one that is found is kept
    struct Inversion {
        ChainPenalty penalty;
        std::vector<uint32_t> anchors;
    };

    auto chain_between = [&](size_t f_prev, size_t f_next, ChainPenalty max_penalty, Inversion &best) {
        const Ranges &prev = fwd[f_prev];
        const Ranges &next = fwd[f_next];
        const AnchorBounds &prev_bounds = fwd_bounds[f_prev];
        const AnchorBounds &next_bounds = fwd_bounds[f_next];
        best.penalty = max_penalty;
        best.anchors.clear();
        if (prev.rend >= next.rbegin || prev.qend >= next.qbegin)
            return;

        PairTable &table = tables[omp_get_thread_num()];
        ChainLookup *lookup = inv_lookups.empty() ? nullptr : &inv_lookups[omp_get_thread_num()];
        auto &anchors = table.anchors;
        anchors.clear();
        for (size_t x = inv_before[f_prev]; x < inv_before[f_next]; ++x) {
            const Trims trims = get_trims(prev, next, inv[x]);

            // Only the first anchor is trimmed at its start and only the last one at
            // its end, so one that is trimmed at both is the only one
            if ((trims.start && !trims.can_start) || (trims.end && !trims.can_end)
                    || (trims.start && trims.end && trims.start + trims.end >= static_cast<SOffset>(inv[x].size())))
                continue;

            table.slots[x] = anchors.size();
            anchors.emplace_back(x, trims, inf, inf, none, false, inf, none);
        }

        // the least that the gaps have at the first anchor, in the target before it
        // and in the query after it, and at the last one
        auto get_min_before = [&](const PairAnchor &a) {
            return get_min_between(prev_bounds.t_end.all, inv_bounds[a.x].t_begin.all);
        };

        auto get_min_after_in_query = [&](const PairAnchor &a) {
            return get_min_between(inv_bounds[a.x].q_end.all, next_bounds.q_begin.all);
        };

        auto get_min_after = [&](const PairAnchor &a) {
            return get_min_between(inv_bounds[a.x].t_end.all, next_bounds.t_begin.all);
        };

        auto get_min_before_in_query = [&](const PairAnchor &a) {
            return get_min_between(prev_bounds.q_end.all, inv_bounds[a.x].q_begin.all);
        };

        // Calls try_anchor for the anchors before the anchor at slot that a chain can
        // go on from, with the least penalty that a chain up to it through each can
        // have. With a lookup, these are the ones that were added to it, see
        // for_each_before(). Without one, they are all anchors from first on, and that
        // penalty is not known
        auto for_each_before = [&](uint32_t first, uint32_t slot, const auto &try_anchor) {
            if (lookup) {
                lookup->for_each_before(anchors[slot].x, table.tree_ranges, [&](size_t x, ChainPenalty min_penalty) {
                    return try_anchor(table.slots[x], min_penalty);
                });
                return;
            }

            for (uint32_t before = first; before < slot; ++before) {
                try_anchor(before, 0);
            }
        };

        // The chains with the query inverted in the gaps. The gap before the inversion
        // only depends on its first anchor, so this is one pass with the best chain up
        // to each anchor, whichever anchor that chain starts with. An anchor that is
        // trimmed as the first one is not looked up as that, since what is left of it
        // has to be in order with the anchor after it. These are few, and are tried
        // one by one
        auto &trimmed_starts = table.trimmed_starts;
        trimmed_starts.clear();
        for (uint32_t slot = 0; slot < anchors.size(); ++slot) {
            PairAnchor &anchor = anchors[slot];
            const Ranges &r = inv[anchor.x];
            const Trims &trims = anchor.trims;
            const SOffset len = r.size();

            // the gap after it if it is the last anchor
            ChainPenalty end_penalty = -1;
            auto try_end = [&](ChainPenalty penalty) {
                if (penalty + std::max(get_min_after(anchor), get_min_before_in_query(anchor)) - slack >= best.penalty)
                    return false;

                if (end_penalty < 0)
                    end_penalty = get_inv_end_penalty(prev, next, r, trims.end);

                if (penalty + end_penalty >= best.penalty)
                    return false;

                best.penalty = penalty + end_penalty;
                return true;
            };

            if (trims.can_start) {
                const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(len, true);
                if (open_penalty + std::max(get_min_before(anchor), get_min_after_in_query(anchor)) - slack
                        < best.penalty) {
                    const ChainPenalty penalty = open_penalty + get_inv_start_penalty(prev, next, r, trims.start);
                    if (penalty < best.penalty) {
                        anchor.start = penalty;

                        // the inversion of this anchor alone
                        if (trims.can_end && trims.start + trims.end < len && try_end(penalty))
                            best.anchors.assign(1, anchor.x);
                    }
                }
            }

            if (!trims.start) {
                // The anchor before it is the one for which the chain up to it has the
                // least penalty. Of the ones with the least, the first one is kept, as
                // the first anchor of the inversion if it has the same penalty as that
                ChainPenalty ext = inf;
                uint32_t last = none;
                bool from_start = false;
                auto try_step = [&](uint32_t before, ChainPenalty min_penalty) {
                    if (min_penalty - slack > ext || min_penalty - slack >= best.penalty)
                        return false;

                    // an anchor that is trimmed at its end has to be the last one
                    const PairAnchor &a = anchors[before];
                    const ChainPenalty penalty_before = std::min(a.start, a.ext);
                    if (a.trims.end || penalty_before == inf)
                        return true;

                    // if it is trimmed at its start, then it is the first one
                    const ChainPenalty step_penalty = get_inv_step_penalty(a.x, a.trims.start, anchor.x, trims.end);
                    if (step_penalty == inf)
                        return true;

                    const ChainPenalty penalty = penalty_before + step_penalty;
                    assert(a.trims.start || penalty >= min_penalty - slack);
                    if (penalty < ext || (penalty == ext && before < last)) {
                        ext = penalty;
                        last = before;
                        from_start = a.start <= a.ext;
                    }

                    return true;
                };

                for (uint32_t before : trimmed_starts) {
                    try_step(before, 0);
                }

                for_each_before(0, slot, try_step);

                #ifndef NDEBUG
                if (lookup && slot <= 256) {
                    // what was looked up, against all anchors
                    const ChainPenalty looked_up = ext;
                    const ChainPenalty bound = std::min(looked_up, best.penalty);
                    ext = inf;
                    for (uint32_t before = 0; before < slot; ++before) {
                        try_step(before, 0);
                    }

                    assert(ext == looked_up || (looked_up == inf && ext >= bound));
                    std::ignore = bound;
                }
                #endif

                if (ext < best.penalty) {
                    if (trims.can_end && try_end(ext)) {
                        // from the last anchor to the first one
                        best.anchors.assign(1, anchor.x);
                        bool is_start = from_start;
                        for (uint32_t before = last; true; before = anchors[before].last) {
                            best.anchors.emplace_back(anchors[before].x);
                            if (is_start)
                                break;

                            is_start = anchors[before].from_start;
                        }
                    }

                    if (!trims.end) {
                        anchor.ext = ext;
                        anchor.last = last;
                        anchor.from_start = from_start;
                    }
                }
            }

            // further anchors can come after it
            if (!trims.end) {
                if (trims.start && anchor.start < inf)
                    trimmed_starts.emplace_back(slot);

                const ChainPenalty penalty = std::min(anchor.ext, trims.start ? inf : anchor.start);
                if (lookup && penalty < inf)
                    lookup->add(anchor.x, penalty);
            }
        }

        if (lookup)
            lookup->clear();

        // The chains with the query as it is in the gaps. Each gap depends on the first
        // and on the last anchor, so the anchors are chained from each one that can be
        // first: the ones for which the gaps have the least at that anchor first, since
        // once that is not less than the best inversion, the rest are left out
        auto &starts = table.starts;
        starts.clear();
        for (uint32_t slot = 0; slot < anchors.size(); ++slot) {
            const PairAnchor &anchor = anchors[slot];
            if (anchor.trims.can_start) {
                starts.emplace_back(chain_score_model.get_inv_penalty(inv[anchor.x].size(), true)
                                        + get_min_before(anchor) + get_min_after_in_query(anchor),
                                    slot);
            }
        }

        std::sort(starts.begin(), starts.end());
        auto &in_row = table.in_row;
        for (const auto &[min_penalty, first] : starts) {
            if (min_penalty - slack >= best.penalty)
                break;

            PairAnchor &start = anchors[first];
            const Ranges &r_start = inv[start.x];
            const SOffset start_trim = start.trims.start;
            const ChainPenalty open_penalty = chain_score_model.get_inv_penalty(r_start.size(), true);
            const ChainPenalty min_start = get_min_before(start);
            const ChainPenalty min_start_in_query = get_min_after_in_query(start);

            // the inversion that ends with the anchor at slot, to which the chain from
            // this first anchor has penalty
            auto try_end = [&](uint32_t slot, ChainPenalty penalty) {
                const PairAnchor &end = anchors[slot];
                if (penalty + std::max(min_start, get_min_before_in_query(end))
                        + std::max(get_min_after(end), min_start_in_query) - slack >= best.penalty)
                    return false;

                penalty += get_gaps_penalty(prev, next, r_start, start_trim, inv[end.x], end.trims.end);
                if (penalty >= best.penalty)
                    return false;

                best.penalty = penalty;
                return true;
            };

            // of this anchor alone
            if (start.trims.can_end && start_trim + start.trims.end < static_cast<SOffset>(r_start.size())
                    && try_end(first, open_penalty))
                best.anchors.assign(1, start.x);

            if (start.trims.end)
                continue;

            start.row = open_penalty;
            in_row.assign(1, first);
            if (lookup)
                lookup->add(start.x, open_penalty);

            for (uint32_t slot = first + 1; slot < anchors.size(); ++slot) {
                PairAnchor &anchor = anchors[slot];
                if (anchor.trims.start)
                    continue;

                // no chain through an anchor can get below the best inversion if the
                // chain up to it with the least that the gaps have here does not
                const ChainPenalty min_gaps = min_start + min_start_in_query;
                ChainPenalty row = inf;
                uint32_t row_last = none;
                auto try_step = [&](uint32_t before, ChainPenalty min_penalty) {
                    if (min_penalty - slack > row || min_penalty + min_gaps - slack >= best.penalty)
                        return false;

                    const PairAnchor &a = anchors[before];
                    if (a.row == inf)
                        return true;

                    const ChainPenalty step_penalty
                        = get_inv_step_penalty(a.x, before == first ? start_trim : 0, anchor.x, anchor.trims.end);
                    if (step_penalty == inf)
                        return true;

                    const ChainPenalty penalty = a.row + step_penalty;
                    assert(penalty >= min_penalty - slack);
                    if (penalty < row || (penalty == row && before < row_last)) {
                        row = penalty;
                        row_last = before;
                    }

                    return true;
                };

                for_each_before(first, slot, try_step);

                #ifndef NDEBUG
                if (lookup && slot <= 256) {
                    const ChainPenalty looked_up = row;
                    const ChainPenalty bound = std::min(looked_up, best.penalty - min_gaps);
                    row = inf;
                    for (uint32_t before = first; before < slot; ++before) {
                        try_step(before, 0);
                    }

                    assert(row == looked_up || (looked_up == inf && row >= bound));
                    std::ignore = bound;
                }
                #endif

                if (row + min_gaps - slack >= best.penalty)
                    continue;

                if (anchor.trims.can_end && try_end(slot, row)) {
                    best.anchors.assign(1, anchor.x);
                    for (uint32_t before = row_last; true; before = anchors[before].row_last) {
                        best.anchors.emplace_back(anchors[before].x);
                        if (before == first)
                            break;
                    }
                }

                if (!anchor.trims.end) {
                    anchor.row = row;
                    anchor.row_last = row_last;
                    in_row.emplace_back(slot);
                    if (lookup)
                        lookup->add(anchor.x, row);
                }
            }

            for (uint32_t slot : in_row) {
                anchors[slot].row = inf;
                anchors[slot].row_last = none;
            }

            if (lookup)
                lookup->clear();
        }
    };

    // The least penalty of a chain up to each forward anchor, the forward anchor before
    // it in that chain, and the anchors of the inversion between the two, from its last
    // one to its first one, if there is one. Of the forward anchors that give the same
    // penalty without an inversion, the nearest one is kept, and an inversion is only
    // kept if it gives less than that
    struct Best {
        ChainPenalty penalty;
        size_t last;
        std::vector<uint32_t> inv;
    };

    std::vector<Best> bests(num_fwd, Best{ inf, npos, {} });
    bests[0].penalty = 0;

    // The forward anchors of which the penalty is final, with that penalty less the
    // least that the target bases before where they end have if no inverted anchor has
    // them. The tree gives the highest value first, so it has this negated
    MaxTree<ChainPenalty> prev_tree(num_fwd);
    auto add_final = [&](size_t f) {
        assert(bests[f].penalty < inf);
        if (fwd_lookup.has_lookups())
            fwd_lookup.add(f, bests[f].penalty);

        prev_tree.set(f, fwd_bounds[f].t_end.uncovered - bests[f].penalty);
    };

    add_final(0);

    ChainLookup::TreeRanges tree_ranges;
    std::vector<size_t> prevs;
    std::vector<size_t> tried;
    std::vector<Inversion> inversions(num_threads);
    ProgressBar progress_bar(num_fwd, "Chaining", std::cerr, !show_progress);
    for (size_t f = 1; f < num_fwd; ++f) {
        ++progress_bar;
        Best &best = bests[f];

        // after another forward anchor
        auto try_step = [&](size_t before, ChainPenalty min_penalty) {
            if (min_penalty - slack > best.penalty)
                return false;

            const ChainStep step = fwd_lookup.get_step(fwd[before], fwd[f]);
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
                try_step(before, 0);
            }
        }

        assert(best.penalty < inf);

        // The forward anchors that an inversion between them and this one can give less
        // than that, the ones for which it has the least at least first. By the query
        // it can have more, which is checked for each of them
        const ChainPenalty min_after = min_open_penalty + fwd_bounds[f].t_begin.uncovered;
        prevs.clear();
        if (inv_before[f]) {
            prev_tree.for_each_best(0, f, tree_ranges, [&](size_t before, ChainPenalty value) {
                if (min_after - value - slack >= best.penalty)
                    return false;

                prevs.emplace_back(before);
                return true;
            });
        }

        // A few of them at a time, one for each thread: once an inversion is found, most
        // of the rest cannot give less anymore. They are in the order of what they have
        // at least by the target
        for (size_t begin = 0; begin < prevs.size(); ) {
            if (bests[prevs[begin]].penalty + min_after - fwd_bounds[prevs[begin]].t_end.uncovered - slack
                    >= best.penalty)
                break;

            tried.clear();
            for (; begin < prevs.size() && tried.size() < num_threads; ++begin) {
                const size_t before = prevs[begin];
                if (inv_before[before] < inv_before[f]
                        && bests[before].penalty + min_open_penalty
                            + get_min_between(fwd_bounds[before].q_end.uncovered, fwd_bounds[f].q_begin.uncovered)
                            - slack < best.penalty)
                    tried.emplace_back(before);
            }

            #pragma omp parallel for num_threads(num_threads) schedule(dynamic, 1) if(tried.size() > 1)
            for (size_t k = 0; k < tried.size(); ++k) {
                chain_between(tried[k], f, best.penalty - bests[tried[k]].penalty, inversions[k]);
            }

            for (size_t k = 0; k < tried.size(); ++k) {
                if (inversions[k].anchors.empty())
                    continue;

                const ChainPenalty penalty = bests[tried[k]].penalty + inversions[k].penalty;
                if (penalty < best.penalty) {
                    best.penalty = penalty;
                    best.last = tried[k];
                    best.inv = inversions[k].anchors;
                }
            }
        }

        add_final(f);
    }

    #ifndef NDEBUG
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

        ChainPenalty penalty = chain_score_model.get_inv_penalty(first.size(), true);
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
                row[0] = chain_score_model.get_inv_penalty(inv[s].size(), true);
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
                            && first_trims.start + last_trims.end < static_cast<SOffset>(inv[s].size()))
                        to_last = row[0];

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

            assert(is_same(min_penalties[f], bests[f].penalty));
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

std::tuple<bool, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_continue(std::string_view target,
                          std::string_view query,
                          std::string_view query_rc,
                          const std::vector<Ranges>& best_chain,
                          size_t i) {
    assert(!best_chain.empty());
    assert(!best_chain[0].qorientation);
    assert(i);
    SOffset qi = 0;
    SOffset qi_b = 0;
    SOffset ti = 0;
    SOffset mum_length = 0;
    bool qorientation_last = false;
    {
        const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation, left_trim,
                     right_trim, entropy] = best_chain[i - 1];
        qi_b = qbegin;
        qi = qend;
        ti = rend;
        qorientation_last = qorientation;
    }
    SOffset exact_match_length = max_offset;

    const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation, left_trim,
                 right_trim, entropy] = best_chain[i];
    assert(rend - rbegin == qend - qbegin);
    mum_length = rend - rbegin;

    assert(rbegin <= rend);
    assert(qbegin <= qend);
    assert(!rorientation);

    assert(ti <= rend);
    assert((qorientation && qorientation_last) || qi <= qend);

    SOffset tlen = rend - ti;
    std::string_view target_w(target.data() + ti, tlen);
    SOffset qlen = 0;

    assert(qorientation == qorientation_last);

    // TODO: add a case for switching orientation from inv to forward back to inv
    assert((qend >= qi) == !qorientation);

    // keep the same orientation
    assert(!qorientation || qi_b >= qbegin);
    qlen = !qorientation ? qend - qi : qi_b - qbegin;

    exact_match_length = std::min({ qlen, tlen, mum_length });
    qlen -= exact_match_length;
    tlen -= exact_match_length;

    // if qorientation, we want to go from qbegin to qi_b in query, so size - qi_b to size - qbegin in query_rc
    std::string_view query_w = !qorientation
            ? std::string_view(query.data() + qi, qlen)
            : std::string_view(query_rc.data() + query_rc.size() - qi_b, qlen);
    target_w.remove_suffix(exact_match_length);
    assert(static_cast<SOffset>(target_w.size()) == tlen);
    assert(static_cast<SOffset>(query_w.size()) == qlen);

    return std::make_tuple(qorientation_last, std::move(query_w), std::move(target_w),
                           mum_length, !qorientation ? qi : qi_b, ti, exact_match_length);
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

std::pair<Diag, Diag> compute_diag(const std::string& target,
                                   const std::string& query,
                                   const std::string& query_rc,
                                   const std::vector<Ranges>& best_chain,
                                   const std::vector<size_t>& inv_starts,
                                   const std::vector<size_t>& inv_ends) {
    // checking diag
    SOffset len_sum_r = 0;
    SOffset len_sum_q = 0;
    Diag max_diag = 0;

    auto update_diag = [&](SOffset exact_match_length, SOffset rlen, SOffset qlen) {
        assert(exact_match_length != max_offset);

        len_sum_r += rlen + exact_match_length;
        assert(len_sum_r <= static_cast<SOffset>(target.size()));

        len_sum_q += qlen + exact_match_length;
        assert(len_sum_q <= static_cast<SOffset>(query.size()));

        Diag diag = len_sum_r - len_sum_q;
        if (abs(diag) > abs(max_diag))
            max_diag = diag;
    };

    for (size_t i = 1; i < best_chain.size(); ++i) {
        bool qorientation_last = best_chain[i - 1].qorientation;
        bool qorientation = best_chain[i].qorientation;

        if (qorientation == qorientation_last) {
            auto [qol, query_w, target_w, mum_length, qi, ti, exact_match_length]
                    = extract_gap_seqs_continue(target, query, query_rc, best_chain, i);
            assert(qol == qorientation_last);
            assert(ti == len_sum_r);
            assert(target.c_str() + len_sum_r == target_w.data());

            assert(qorientation || qi == len_sum_q);
            assert(qorientation || query.c_str() + len_sum_q == query_w.data());

            update_diag(exact_match_length, target_w.size(), query_w.size());
        } else {
            auto [qol, query_w, query_rc_w, target_w, mum_length,
                  qi, ti, exact_match_length]
                    = !qorientation_last
                        ? extract_gap_seqs_switch<false>(
                                target, query, query_rc, best_chain,
                                inv_starts[i] - 1,
                                inv_starts[i],
                                inv_ends[i],
                                inv_ends[i] + 1
                            )
                        : extract_gap_seqs_switch<true>(
                                target, query, query_rc, best_chain,
                                inv_starts[i - 1] - 1,
                                inv_starts[i - 1],
                                inv_ends[i - 1],
                                inv_ends[i - 1] + 1
                            );
            assert(qol == qorientation_last);
            std::string_view query_count = !qorientation_last ? query_w : query_rc_w;

            assert(ti == len_sum_r);
            assert(target.c_str() + len_sum_r == target_w.data());

            assert(qorientation_last || qi == len_sum_q);
            assert(qorientation_last || query.c_str() + len_sum_q == query_w.data());

            update_diag(
                exact_match_length,
                target_w.size(),
                query_count.size()
            );
        }
    }

    Diag target_abs_diag
            = static_cast<ssize_t>(target.size()) - static_cast<ssize_t>(query.size());
    if (target_abs_diag < 0) {
        target_abs_diag *= -1;
        max_diag *= -1;
    }

    return std::make_pair(max_diag, target_abs_diag);
}

std::pair<std::vector<size_t>, std::vector<size_t>>
compute_invs(std::string_view target,
             std::string_view query,
             std::string_view query_rc,
             std::vector<Ranges>& best_chain) {
    std::vector<size_t> inv_ends(best_chain.size(), best_chain.size());
    for (size_t j = best_chain.size(); j > 0; --j) {
        size_t i = j - 1;
        const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation,
                        left_trim, right_trim, entropy] = best_chain[i];

        if (qorientation) {
            if (j < best_chain.size()) {
                const auto& [rbegin_next, rend_next, rorientation_next, qbegin_next,
                                qend_next, qorientation_next, left_trim_next,
                                right_trim_next, entropy_next] = best_chain[j];
                inv_ends[i] = !qorientation_next ? i : inv_ends[j];
            } else {
                inv_ends[i] = i;
            }
            assert(inv_ends[i] >= i);
            assert(inv_ends[i] + 1 < best_chain.size());
        }
    }

    std::vector<size_t> inv_starts(best_chain.size(), best_chain.size());
    for (size_t i = 0; i < best_chain.size(); ++i) {
        const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation,
                        left_trim, right_trim, entropy] = best_chain[i];
        if (qorientation) {
            if (i) {
                const auto& [rbegin_last, rend_last, rorientation_last, qbegin_last,
                                qend_last, qorientation_last, left_trim_last,
                                right_trim_last, entropy_last] = best_chain[i - 1];
                inv_starts[i] = !qorientation_last ? i : inv_starts[i - 1];
            } else {
                inv_starts[i] = i;
            }
            assert(inv_starts[i] <= i);
            assert(i <= inv_ends[i]);
            assert(inv_starts[i] > 0);
            assert(inv_starts[i] < best_chain.size());
        }
    }

    // trim ends
    for (size_t i = 1; i < best_chain.size(); ++i) {
        if (!best_chain[i - 1].qorientation && best_chain[i].qorientation) {
            assert(i == inv_starts[i]);

            size_t j = inv_ends[i] + 1;
            assert(j < best_chain.size());
            assert(best_chain[j - 1].qorientation);
            assert(!best_chain[j].qorientation);

            auto [ql_1, query_w_1, query_rc_w_1, target_w_1, mum_length_1, qi_1, ti_1, eml_1]
                = extract_gap_seqs_switch<false>(target, query, query_rc,
                                                 best_chain,
                                                 i - 1, i, j - 1, j);
            assert(!ql_1);

            assert(ti_1 == best_chain[i - 1].rend);
            assert(qi_1 == best_chain[i - 1].qend);

            auto [ql_2, query_w_2, query_rc_w_2, target_w_2, mum_length_2, qi_2, ti_2, eml_2]
                = extract_gap_seqs_switch<true>(target, query, query_rc,
                                                best_chain,
                                                i - 1, i, j - 1, j);
            assert(ql_2);
            assert(ti_2 + static_cast<SOffset>(target_w_2.size()) == best_chain[j].rbegin);
            assert(qi_2 + static_cast<SOffset>(query_rc_w_2.size()) == best_chain[j].qbegin);

            // add this to rbegin, subtract this from qend
            Offset start_target_trim = std::max<SOffset>(ti_1 + target_w_1.size() - best_chain[i].rbegin, 0);

            // subtract this from qend, add this to rbegin
            Offset start_query_trim = std::max<SOffset>(best_chain[i].qend - qi_2, 0);

            Offset start_prefix_trim = std::max(start_target_trim, start_query_trim);

            // add this to qbegin, subtract this from rend
            Offset end_query_trim = std::max<SOffset>(qi_1 + query_w_1.size() - best_chain[j - 1].qbegin, 0);

            // subtract this from rend, add this to qbegin
            Offset end_target_trim = std::max<SOffset>(best_chain[j - 1].rend - ti_2, 0);

            Offset end_suffix_trim = std::max(end_query_trim, end_target_trim);

            assert(best_chain[i].check_equal(target, query, query_rc));
            assert(best_chain[j - 1].check_equal(target, query, query_rc));

            best_chain[i].trim_prefix(start_prefix_trim);
            assert(best_chain[i].check_equal(target, query, query_rc));

            best_chain[j - 1].trim_suffix(end_suffix_trim);
            assert(best_chain[j - 1].check_equal(target, query, query_rc));
        }
    }

    return std::make_pair(std::move(inv_starts), std::move(inv_ends));
}
