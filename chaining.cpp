#include "chaining.hpp"

#include "max_tree.hpp"
#include "repeat_aligner.hpp"

#include <bit>

#include <omp.h>
#include <progress_bar.hpp>

struct Mass {
    long double pmf;
    long double cmf;
    long double sf;
};

ScoreModel ChainScoreModel::get_connection_score_model(long double e_s,
                                                       long double e_i,
                                                       long double e,
                                                       size_t long_indel_cutoff,
                                                       bool verbose) const {
    long double s_odds = e_s / (1.0L - e_s);

    long double e_s_p = get_sub_rate_est();
    long double sp_odds = e_s_p / (1.0L - e_s_p);

    long double rho = sp_odds / s_odds;

    long double e_i_p = rho * e_i / (1.0L + (rho - 1.0L) * e_i);
    long double e_p = rho * e / (1.0L + (rho - 1.0L) * e);

    if (verbose) {
        std::cerr << "e_s: " << e_s << "\te_i: " << e_i << "\te: " << e << "\tL: " << long_indel_cutoff << "\t->\t"
                << "e_s': " << e_s_p << "\te_i': " << e_i_p << "\te': " << e_p
                << std::endl;
    }

    return ScoreModel(e_s_p, e_i_p, e_p, long_indel_cutoff, verbose);
}

std::pair<std::vector<double>, double> generate_mismatch_scores(const ScoreModel &score_model,
                                                                size_t min_len,
                                                                bool print = false) {
    std::vector<double> est_mismatches(min_len, 0);
    OffsetVector<Mass> masses(min_len, Mass{.pmf=0.0L, .cmf=0.0L, .sf=1.0L});

    constexpr long double etol = std::numeric_limits<long double>::epsilon();

    long double m = score_model.M;
    long double x = score_model.X;

    // M = log2(1-s) + log2(1-P(I))
    // X = log2(s) - log2(alph_size - 1) + log2(1-P(I))
    // => s/(1-s) = exp2(X-M + log2(alph_size - 1)) =: x
    // x = s/(1-s) => s = x/(1+x), 1-s = 1/(1+x)

    long double l2alph_size_m1 = std::log2(static_cast<long double>(alph_size - 1));

    long double l2s_odds = x - m + l2alph_size_m1;
    long double ls_odds = l2s_odds * M_LN2;

    long double lsub_rate_c = -logsumexp(ls_odds, 0.0L);
    long double sub_rate_c = std::exp(lsub_rate_c);

    long double lsub_rate = ls_odds + lsub_rate_c;
    long double sub_rate = std::exp(lsub_rate);

    if (print) {
        std::cerr << "log(o(s)): " << ls_odds
                << "\tlsub_rate: " << lsub_rate << " lsub_rate_c: " << lsub_rate_c
                << "\tsub_rate: " << std::exp(lsub_rate)
                << std::endl;
    }

    auto lb_i = [](long double lp, long double lq, long double lx, size_t i, size_t k) {
        assert(k > i);

        std::vector<long double> elems;
        elems.reserve(k - i);

        long double base = lp - lq;
        for (size_t j = i + 1; j <= k; ++j) {
            elems.emplace_back(base + (lq - lx) * j);
        }

        return logsumexp(elems.begin(), elems.end());
    };

    auto lvarphi = [&lb_i](long double lp, long double lq, long double x, size_t k) {
        return lb_i(lp, lq, std::log(x), 0, k);
    };

    long double xstar = bisect([
        &](long double x) { return lvarphi(lsub_rate, lsub_rate_c, x, min_len); },
        0.0L, 1.0L
    );
    // bisect() returns a point within etol of the root, and the slope of lvarphi is at
    // most min_len / x, so this is how far from zero it can be there
    assert(std::abs(lvarphi(lsub_rate, lsub_rate_c, xstar, min_len)) <= etol * min_len / xstar);

    long double lxstar = std::log(xstar);
    if (print)
        std::cerr << "x_star: " << xstar << " log(x_star): " << lxstar << std::endl;

    long double lc = [&]() {
        long double lc = lxstar * (1 - static_cast<ssize_t>(min_len));
        std::vector<long double> lbis;
        std::vector<long double> lbis_n;
        lbis.reserve(min_len);
        lbis_n.reserve(min_len);
        for (size_t i = 0; i < min_len; ++i) {
            lbis.emplace_back(lb_i(lsub_rate, lsub_rate_c, lxstar, i, min_len));
            lbis_n.emplace_back(lbis.back() + lxstar * i);
        }
        return lc + logsumexp(lbis_n.begin(), lbis_n.end()) - logsumexp(lbis.begin(), lbis.end());
    }();

    if (print)
        std::cerr << "c: " << std::exp(lc) << " log(c): " << lc << std::endl;

    double c2 = (sub_rate_c - xstar) / ((1.0L - xstar) * min_len - xstar);
    assert(c2 >= 0.0L);

    if (print)
        std::cerr << "c2: " << c2 << std::endl;

    auto update = [&,k=static_cast<ssize_t>(min_len)](Mass&& mass, long double nmismatches, bool print = false) {
        assert(masses.size());
        assert(est_mismatches.size());

        assert(mass.pmf >= 0.0L);
        assert(mass.pmf <= 1.0L);
        assert(mass.cmf >= 0.0L);
        assert(mass.cmf <= 1.0L);
        assert(mass.sf >= 0.0L);
        assert(mass.sf <= 1.0L);

        assert(mass.cmf >= masses.back().cmf);
        assert(mass.sf <= masses.back().sf);

        masses.emplace_back(std::move(mass));

        est_mismatches.emplace_back(nmismatches);

        assert(masses.size() == est_mismatches.size());

        if (masses.alloc_size() > min_len + 1)
            masses.dealloc_front();

        const auto &[pmf, cmf, sf] = masses.back();

        ssize_t n = est_mismatches.size() - 1;

        // long double l2pmf_est = (lc + lxstar * (n - 1) + lxstar_c) / M_LN2;
        // long double pmf_est = std::exp2(l2pmf_est);
        // long double diff_p = std::abs(pmf - pmf_est);

        long double l2sf_est = (lc + lxstar * n) / M_LN2;
        long double sf_est = std::exp2(l2sf_est);
        long double diff_sf = std::abs(sf - sf_est);

        if (print) {
            long double nmm_diff = nmismatches - est_mismatches[n - 1];
            long double diff_nmm = std::abs(nmm_diff - c2);
            // long double total_diff = diff_sf + diff_nmm;

            long double gap_len = n - k;
            std::cerr << "n: " << n << "\t n-k: " << gap_len
                        << "\test. #mm: " << est_mismatches[n]
                        << "\test. sub rate: " << est_mismatches[n] / n
                        // << "\terr rate: " << std::exp(lsub_rate)
                        // << "\tpmf: " << pmf << "," << pmf_est
                        // << "\tcmf: " << cmf
                        // << "\tsf: " << sf << "," << sf_est
                        << "\t|delta(sf)|: " << diff_sf
                        << "\t|delta(nmm)|: " << diff_nmm
                        // << "\ttot_diff: " << total_diff
                        // << "\t|tot p - 1|: " << p_diff
                        // << "\tetol: " << 2 * etol
                        // << "\tXapprox: " << x_approx * gap_len
                        // << "\tneg P(I): " << l2_1mpi * gap_len
                        // << "\trest: " << std::log2(pmf) - lsub_rate_c * min_len / M_LN2
                        << std::endl;
        }

        assert(est_mismatches[n] >= 0);

        // assert(std::abs(cmf + sf - 1.0L) <= etol);

        // return total_diff;
        // return diff_nmm;
        return diff_sf;
    };


    {
        long double lpmf = lsub_rate_c * min_len;
        long double pmf = std::exp(lpmf);
        long double sf = -std::expm1(lpmf);
        update(Mass{.pmf=pmf, .cmf=pmf, .sf=sf}, 0.0L, print);
    }

    assert(est_mismatches.size() == min_len + 1);
    assert(est_mismatches[min_len] == 0.0L);

    for (size_t nn = est_mismatches.size(); ; ++nn) {
        assert(nn > min_len);

        size_t base_nn = nn - min_len - 1;
        const auto &[base_pmf, base_cmf, base_sf] =  masses[base_nn];
        assert(base_pmf <= base_cmf);
        assert(nn > min_len * 2 || base_sf == 1.0L);

        long double lpmf = std::log(base_sf) + lsub_rate_c * min_len + lsub_rate;
        long double pmf = std::exp(lpmf);
        long double cmf = masses.back().cmf + pmf;
        long double sf = masses.back().sf - pmf;

        // long double nmismatches = nn > min_len + 1
        //     ? est_mismatches[nn - 1] + sub_rate + (est_mismatches[nn - 1] - est_mismatches[base_nn] - sub_rate_c) * base_pmf / base_sf
        //     : 1.0L;
        std::ignore = sub_rate;
        long double nmismatches = 1.0L;
        for (size_t i = 1; i <= min_len; ++i) {
            nmismatches += std::exp(lsub_rate + lsub_rate_c * (i - 1) - lpmf + std::log(masses[nn - i].pmf) + std::log(est_mismatches[nn - i]));
        }

        long double diff = update(Mass{.pmf=pmf, .cmf=cmf, .sf=sf}, nmismatches, print);

        assert(est_mismatches.size() == nn + 1);

        if (nn > min_len * 2 && diff <= etol)
            return std::make_pair(std::move(est_mismatches), c2);
    }
}

ChainScoreModel::ChainScoreModel(const ScoreModel &score_model,
                        size_t min_seed_len,
                    size_t mx_gap,
                    bool verbose)
      : match_s(1),
        mismatch_s(0),
        m(score_model.M),
        x(score_model.X),
        max_gap(mx_gap),
        inv_ext_s(0),
        min_len(min_seed_len) {
    assert(score_model.model_type == ScoreModel::ModelType::GAP_LOG);

    std::tie(est_mismatches, c2) = generate_mismatch_scores(score_model, min_seed_len, verbose);
    assert(c2 >= 0.0L);

    h = -score_model.a;
    c1 = -score_model.b;
    open = -score_model.O;

    inv_open_s = compute_inv_open_s(score_model.gap_switch);

    f = c2 / c1;

    long double l2alph_size_m1 = std::log2(static_cast<long double>(alph_size - 1));
    long double l2s_odds = x - m + l2alph_size_m1;
    long double ls_odds = l2s_odds * M_LN2;
    long double lsub_rate_c = -logsumexp(ls_odds, 0.0L);
    long double lsub_rate = ls_odds + lsub_rate_c;
    xx = lsub_rate - l2alph_size_m1;
}

std::pair<long double, long double>
ChainScoreModel::get_match_mismatch_estimate(size_t len) const {
    if (!len)
        return std::make_pair(0.0L, 0.0L);

    size_t n = len + min_len;
    size_t nest_idx = std::min(n, est_mismatches.size() - 1);

    long double est_nmm = est_mismatches[nest_idx] + c2 * (n - nest_idx);
    assert(est_nmm <= len);

    long double est_nm = static_cast<long double>(len) - est_nmm;

    return std::make_pair(est_nm, est_nmm);
}

ChainScore ChainScoreModel::get_mismatch_score_logodds(const SeqIndex &idx, std::string_view seq) const {
    if (seq.empty())
        return 0;

    auto [est_nm, est_nmm] = get_match_mismatch_estimate(seq.size() - 1);
    est_nmm += 1.0L;

    return est_nmm * x + est_nm * m + idx.get_entropy(seq);
}

ChainScore ChainScoreModel::get_match_score_logodds(const SeqIndex &idx, std::string_view seq) const {
    return m * seq.size() + idx.get_entropy(seq);
}

ChainScore ChainScoreModel::get_gap_score(Offset gap_edits) const {
    ChainScore gap_score = gap_edits > 0
        ? -open - c1 * gap_edits - h * std::log2(static_cast<long double>(gap_edits))
        : 0;
    assert(gap_score <= 0);
    assert(gap_edits == 0 || gap_score < 0);
    return gap_score;
}

ChainPenalty ChainScoreModel::get_mismatch_penalty(const SeqIndex &idx, std::string_view seq) const {
    std::ignore = idx;

    if (seq.empty())
        return 0;

    auto [est_nm, est_nmm] = get_match_mismatch_estimate(seq.size() - 1);
    est_nmm += 1.0L;

    long double p = (m - x) * est_nmm * 2;
    assert(p >= 0);
    return p;
}

ChainPenalty ChainScoreModel::get_gap_penalty(const SeqIndex &target_idx,
                                              std::string_view target_w,
                                              const SeqIndex &query_idx,
                                              std::string_view query_w) const {
    SOffset dist = target_w.size();
    SOffset qdist = query_w.size();
    Offset gap_edits = std::abs(dist - qdist);

    ChainPenalty gp = m * gap_edits - get_gap_score(gap_edits) * 2;

    if (gap_edits > 0) {
        assert(gp > 0);

        // TODO: for now, we assume that the beginning is a single indel
        if (dist > qdist) {
            std::string_view target_indel(target_w.data(), dist - qdist);
            gp += target_idx.get_entropy(target_indel);
        } else {
            std::string_view query_indel(query_w.data(), qdist - dist);
            gp += query_idx.get_entropy(query_indel);
        }

        assert(gp > 0);
    }

    return gp;
}

struct ChainTableElem {
    using It = typename std::vector<Ranges>::const_iterator;

    ChainTableElem(ChainScore cs, It i) : chain_score(cs), it(i) {}

    // the best score of a chain that ends at this anchor. Only forward anchors have one
    ChainScore chain_score;

    It it;

    // the forward anchor before this one in that chain
    size_t last = nidx;

    // the anchors of the inversion right before this one in that chain, from its last one
    // to its first one, if there is an inversion there. last is then the forward anchor
    // before the inversion
    std::vector<size_t> inv;
};

inline bool operator<(const ChainTableElem &a, const ChainTableElem &b) {
    return *a.it < *b.it;
}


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
// Adding an anchor after another one has a penalty that is never negative: the gap
// penalty for the difference in length between the target and the query between them,
// and the mismatch penalty for the unanchored stretch, which is as long as the shorter
// one of the two. An anchor itself has none. If the anchor overlaps the one before it,
// it is trimmed, and then the penalty is that of a gap as long as their diagonals are
// apart. The best chain is the one with the least penalty in total.
//
// The best chain up to each anchor is found from the ones up to the anchors before it.
// Not all of them are tried.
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
// best one so far, the rest are left out. A step has at least a penalty per base of
// the unanchored stretch, plus one per base that the diagonals of the two anchors are
// apart, plus the entropy of the bases in the gap. The stretch is as long as the gap
// in the query if the anchor before is on a lower diagonal, and as long as the one in
// the target if it is on a higher one. So in both cases, the first two are something
// for the anchor before plus something for the anchor after, and the anchors are kept
// in trees with their part of it, in the order of their diagonals.
//
// The gap begins where the anchor before ends, in the target if that anchor is on a
// lower diagonal, and it is as long as the diagonals are apart. So it ends at where
// that anchor ends in the query plus the diagonal of the anchor after. Its entropy is
// at least the sum of what each base adds given the bases before it, from its begin to
// its end, and that sum up to a position never gets less with the position. So the
// anchors on lower diagonals are looked up in the order of their query ends too: a
// block of them has at least the entropy up to where the gap of its first one would
// end. See MaxTree2D. For the anchors on higher diagonals, it is the same with the
// query and their target ends.
//
// In the paper, the anchors that overlap an anchor are looked up by their diagonals,
// with one anchor at most per diagonal after anchors on one diagonal have been merged.
// Here they are the anchors right before it in the order of their target ends and the
// ones that end inside it in the query. All of them are tried, so nothing is merged.
static std::pair<std::vector<Ranges>, ChainScore>
chain_forward_ranges(const SeqIndex &target_idx,
                     const SeqIndex &query_idx,
                     std::string_view target,
                     std::string_view query,
                     const std::vector<Ranges> &ranges,
                     const ChainScoreModel &chain_score_model,
                     size_t nthreads,
                     bool show_progress) {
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

    // The gaps between the anchor a and the anchor b after it: the target and the query
    // from the end of a to the part of b that is left after what overlaps a is trimmed
    // off it, and how many bases of b are left. left is negative if b cannot follow a
    struct Step {
        std::string_view target_gap;
        std::string_view query_gap;
        SOffset left = -1;
    };

    auto get_step = [&](const Ranges &a, const Ranges &b) {
        Step step;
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
        step.target_gap = target.substr(a.rend, b.rend - left - a.rend);
        step.query_gap = query.substr(a.qend, b.qend - left - a.qend);
        return step;
    };

    // the unanchored stretch is in the sequence with the shorter gap
    auto get_stretch = [&](const Step &step) -> std::pair<const SeqIndex&, std::string_view> {
        if (step.target_gap.size() <= step.query_gap.size())
            return { target_idx, step.target_gap };

        return { query_idx, step.query_gap };
    };

    // the penalty of adding an anchor after another one
    auto get_penalty = [&](const Step &step) -> ChainPenalty {
        auto [stretch_idx, stretch] = get_stretch(step);
        const ChainPenalty gap_penalty
            = chain_score_model.get_gap_penalty(target_idx, step.target_gap, query_idx, step.query_gap);
        const ChainPenalty mismatch_penalty = chain_score_model.get_mismatch_penalty(stretch_idx, stretch);
        assert(gap_penalty >= 0);
        assert(mismatch_penalty >= 0);

        const ChainPenalty penalty = gap_penalty + mismatch_penalty;
        assert(penalty >= 0);
        return penalty;
    };

    // the mismatch penalty of a stretch of len bases, which only depends on len
    auto get_stretch_penalty = [&](SOffset len) -> ChainPenalty {
        if (!len)
            return 0;

        return 2 * (chain_score_model.m - chain_score_model.x)
                * (chain_score_model.get_match_mismatch_estimate(len - 1).second + 1);
    };
    assert(target.empty() || get_stretch_penalty(1) == chain_score_model.get_mismatch_penalty(target_idx, target.substr(0, 1)));

    // the gap penalty without the entropy of the bases in the gap, which is never negative
    auto get_min_gap_penalty = [&](SOffset gap_edits) -> ChainPenalty {
        return gap_edits ? chain_score_model.m * gap_edits - chain_score_model.get_gap_score(gap_edits) * 2 : 0;
    };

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
        return std::min(get_min_gap_penalty(half), get_stretch_penalty(half));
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

        const Step step = get_step(anchors[j], anchors[i]);
        if (step.left < 0)
            return inf;

        const ChainPenalty penalty = get_penalty(step);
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
    auto chain_within = [&](ChainPenalty max_penalty, bool with_window) {
        const SOffset max_dist = with_window ? get_max_dist(max_penalty) : target.size();
        std::fill(bests.begin(), bests.end(), Best{ inf, npos });
        bests[0].penalty = 0;

        ProgressBar progress_bar(size - 1, "Chaining", std::cerr, !show_progress);
        for (size_t i = 1; i < size; ++i) {
            ++progress_bar;
            Best best{ inf, npos };

            // right after the start
            try_step(0, i, max_penalty, best);

            // the anchors that end at most max_dist bases before this one begins in the
            // target, and the ones that end after that, which overlap it
            const size_t first = std::partition_point(anchors.begin() + 1, anchors.begin() + i,
                                                      [&](const Ranges &anchor) {
                                                          return anchor.rend < anchors[i].rbegin - max_dist;
                                                      }) - anchors.begin();
            if (i - first < min_parallel_steps || num_threads == 1) {
                for (size_t j = first; j < i; ++j) {
                    try_step(j, i, max_penalty, best);
                }
            } else {
                std::fill(thread_bests.begin(), thread_bests.end(), Best{ inf, npos });
                #pragma omp parallel for num_threads(num_threads) schedule(static)
                for (size_t j = first; j < i; ++j) {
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

    // For the lookups: a stretch of len bases has a mismatch penalty of at least
    // stretch_base + stretch_slope * len, and a gap of gap_edits bases a penalty of
    // at least gap_base + gap_slope * gap_edits, which leaves out the entropy of its
    // bases and the logarithm of its length. Past the end of the table of estimates,
    // the mismatch penalty only grows by the slope
    const ChainPenalty stretch_slope = 2 * (chain_score_model.m - chain_score_model.x) * chain_score_model.c2;
    ChainPenalty stretch_base = inf;
    for (size_t len = 1; len < chain_score_model.est_mismatches.size() + 2; ++len) {
        stretch_base = std::min(stretch_base, get_stretch_penalty(len) - stretch_slope * len);
    }

    const ChainPenalty gap_slope = chain_score_model.m + 2 * chain_score_model.c1;
    const ChainPenalty gap_base = 2 * chain_score_model.open;
    const ChainPenalty lookup_slack = 1e-6L;
    const bool use_lookups = chain_score_model.h >= 0 && size < MaxTree2D<ChainPenalty>::none;

    // The entropy of the bases of a sequence from begin to before end is that of its
    // first entropy_k + 1 bases, plus what each further base adds given the entropy_k
    // bases before it, none of which is negative. This is the sum of what the bases add
    // over the first pos of these, so the entropy is at least this for end - entropy_k
    // minus this for begin + 1. offset is where the sequence begins in the indexed one
    auto get_added_entropy = [](const SeqIndex &idx, SOffset offset, SOffset pos) -> ChainPenalty {
        const SOffset last = idx.prefix_l2probs_kp1.size() - 1;
        const size_t at = std::clamp<SOffset>(pos + offset, 0, last);
        return idx.prefix_l2probs_k[at] - idx.prefix_l2probs_kp1[at];
    };

    const SOffset target_offset = target.data() - target_idx.seq.data();
    const SOffset query_offset = query.data() - query_idx.seq.data();

    // Where each anchor is for the lookups: its diagonal, where it is among the anchors
    // in the order of their diagonals, from where to before where the ones on its
    // diagonal are, and where it is in the order of their query ends
    struct Place {
        SOffset diag = 0;
        size_t leaf = 0;
        size_t diag_begin = 0;
        size_t diag_end = 0;
        size_t qend_rank = 0;
    };

    std::vector<Place> places(use_lookups ? size : 0);
    std::vector<size_t> by_diag(places.size());
    std::vector<std::pair<SOffset, size_t>> by_qend(places.size());
    std::vector<uint32_t> low_leaf_of_qend_rank(places.size());
    std::vector<uint32_t> high_leaf_of_rend_rank(places.size());
    if (use_lookups) {
        for (size_t i = 0; i < size; ++i) {
            places[i].diag = anchors[i].rend - anchors[i].qend;
            by_diag[i] = i;
            by_qend[i] = { anchors[i].qend, i };
        }

        std::sort(by_diag.begin(), by_diag.end(), [&](size_t a, size_t b) {
            return std::make_pair(places[a].diag, a) < std::make_pair(places[b].diag, b);
        });
        for (size_t begin = 0; begin < size; ) {
            size_t end = begin;
            while (end < size && places[by_diag[end]].diag == places[by_diag[begin]].diag) {
                ++end;
            }

            for (size_t leaf = begin; leaf < end; ++leaf) {
                Place &place = places[by_diag[leaf]];
                place.leaf = leaf;
                place.diag_begin = begin;
                place.diag_end = end;
            }

            begin = end;
        }

        // the anchors are in the order of their target ends already. For the ones on
        // higher diagonals, the leaves are in the order of the diagonals from the
        // highest one down, since a lookup is among the first leaves
        std::sort(by_qend.begin(), by_qend.end());
        for (size_t rank = 0; rank < size; ++rank) {
            places[by_qend[rank].second].qend_rank = rank;
            low_leaf_of_qend_rank[rank] = places[by_qend[rank].second].leaf;
            high_leaf_of_rend_rank[rank] = size - 1 - places[rank].leaf;
        }
    }

    // The anchors of which the chain is final: for the anchors on their diagonal, for
    // the ones on a higher one, which they are on a lower one for, and for the ones on
    // a lower one. The trees give the highest value first, so they have what is taken
    // off the penalty
    MaxTree<ChainPenalty> tree_same(places.size());
    MaxTree2D<ChainPenalty> tree_low(low_leaf_of_qend_rank);
    MaxTree2D<ChainPenalty> tree_high(high_leaf_of_rend_rank);
    std::vector<MaxTreeBase<ChainPenalty>::TreeRange> tree_ranges;
    auto add_to_trees = [&](size_t i) {
        const Place &place = places[i];
        const Ranges &anchor = anchors[i];
        const ChainPenalty penalty = bests[i].penalty;
        tree_same.set(place.leaf, -(penalty - stretch_slope * anchor.rend));
        tree_low.set(place.qend_rank, place.leaf,
                     -(penalty - stretch_slope * anchor.qend - gap_slope * place.diag
                        - get_added_entropy(target_idx, target_offset, anchor.rend + 1)));
        tree_high.set(i, size - 1 - place.leaf,
                      -(penalty - stretch_slope * anchor.rend + gap_slope * place.diag
                        - get_added_entropy(query_idx, query_offset, anchor.qend + 1)));
    };

    auto chain_with_lookups = [&]() {
        std::fill(bests.begin(), bests.end(), Best{ inf, npos });
        bests[0].penalty = 0;
        add_to_trees(0);

        ProgressBar progress_bar(size - 1, "Chaining", std::cerr, !show_progress);
        for (size_t i = 1; i < size; ++i) {
            ++progress_bar;
            Best best{ inf, npos };
            const Ranges &to = anchors[i];
            const Place &place = places[i];

            // The anchors that this one does not begin after in the target, and the
            // ones that it does not begin after in the query. It is trimmed for these,
            // or there is no unanchored stretch, so they are all tried
            const size_t first_overlap = std::partition_point(anchors.begin(), anchors.begin() + i,
                                                              [&](const Ranges &anchor) {
                                                                  return anchor.rend < to.rbegin;
                                                              }) - anchors.begin();
            for (size_t j = first_overlap; j < i; ++j) {
                try_step(j, i, inf, best);
            }

            const auto qend_overlap = std::lower_bound(by_qend.begin(), by_qend.end(),
                                                       std::make_pair(to.qbegin, static_cast<size_t>(0)));
            for (auto it = qend_overlap;
                    it != by_qend.end() && (it->first < to.qend || it->first == to.qbegin); ++it) {
                if (it->second < first_overlap)
                    try_step(it->second, i, inf, best);
            }

            // The others, which end before this one begins in both, the ones through
            // which a chain can have the least penalty first
            auto try_anchor = [&](size_t j, ChainPenalty min_penalty) {
                if (min_penalty - lookup_slack > best.penalty)
                    return false;

                if (j < first_overlap) {
                    assert(anchors[j].qend < to.qbegin);
                    const ChainPenalty penalty = try_step(j, i, inf, best);
                    assert(penalty >= min_penalty - lookup_slack);
                    std::ignore = penalty;
                }

                return true;
            };

            // on its diagonal: a stretch and no gap
            const ChainPenalty min_same = stretch_slope * to.rbegin + stretch_base;
            tree_same.for_each_best(place.diag_begin, place.diag_end, tree_ranges, [&](size_t leaf, ChainPenalty value) {
                return try_anchor(by_diag[leaf], min_same - value);
            });

            // on a lower diagonal: the gap is in the target, and ends at the query end
            // of the anchor before plus this diagonal
            const ChainPenalty min_low = stretch_slope * to.qbegin + stretch_base + gap_slope * place.diag + gap_base;
            tree_low.for_each_best(qend_overlap - by_qend.begin(), place.diag_begin, tree_ranges,
                                   [&](size_t rank) {
                return -get_added_entropy(target_idx, target_offset, by_qend[rank].first + place.diag - entropy_k);
            }, [&](size_t leaf, ChainPenalty value) {
                return try_anchor(by_diag[leaf], min_low - value);
            });

            // on a higher diagonal: the gap is in the query, and ends at the target end
            // of the anchor before minus this diagonal
            const ChainPenalty min_high = stretch_slope * to.rbegin + stretch_base - gap_slope * place.diag + gap_base;
            tree_high.for_each_best(first_overlap, size - place.diag_end, tree_ranges,
                                    [&](size_t rank) {
                return -get_added_entropy(query_idx, query_offset, anchors[rank].rend - place.diag - entropy_k);
            }, [&](size_t leaf, ChainPenalty value) {
                return try_anchor(by_diag[size - 1 - leaf], min_high - value);
            });

            bests[i] = best;
            add_to_trees(i);
        }
    };

    // the passes of the paper, with a bound that is raised until the chain is within it
    auto chain_with_bounds = [&]() {
        for (ChainPenalty max_penalty = bound; true; max_penalty *= ramp_up) {
            chain_within(max_penalty, true);
            if (bests.back().penalty <= max_penalty)
                return;
        }
    };

    if (use_lookups) {
        chain_with_lookups();
    } else {
        chain_with_bounds();
    }

    #ifndef NDEBUG
    // for few anchors, the passes with a bound and trying all anchors have to give the
    // same penalty as the lookups
    if (size <= 2048) {
        const std::vector<Best> found = bests;
        auto is_same = [&]() {
            return std::abs(bests.back().penalty - found.back().penalty)
                    <= 1e-9L * std::max<ChainPenalty>(1, found.back().penalty);
        };

        chain_with_bounds();
        assert(is_same());
        chain_within(inf, false);
        assert(is_same());
        bests = found;
    }
    #endif

    // The chain, from its end. What is returned with it is its score, which is found
    // from the same steps
    std::vector<Ranges> chain;
    for (size_t i = size - 1; i != npos; i = bests[i].last) {
        chain.emplace_back(anchors[i]);
    }

    std::reverse(chain.begin(), chain.end());
    assert(chain.size() >= 2 && chain.front() == anchors.front());
    if (std::all_of(chain.begin(), chain.end(), [](const Ranges &anchor) { return !anchor.size(); }))
        return {};

    ChainScore chain_score = 0;
    for (size_t k = 1; k < chain.size(); ++k) {
        const Step step = get_step(chain[k - 1], chain[k]);
        assert(step.left >= 0);
        auto [stretch_idx, stretch] = get_stretch(step);
        const SOffset gap_edits = std::abs(static_cast<SOffset>(step.target_gap.size())
                                            - static_cast<SOffset>(step.query_gap.size()));
        chain_score += chain_score_model.get_gap_score(gap_edits)
                        + chain_score_model.get_mismatch_score_logodds(stretch_idx, stretch)
                        + chain_score_model.get_match_score_logodds(
                              target_idx, target.substr(chain[k].rend - step.left, step.left));
    }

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
    std::ignore = query_rc_idx;
    if (ranges.empty())
        return std::make_pair(ranges, 0);

    #ifndef NDEBUG
    for (const auto &range : ranges) {
        range.assert_valid(false);
    }
    #endif

    // without inversions, the chain is the one with the least penalty
    if (!chain_inversions) {
        return chain_forward_ranges(target_idx, query_idx, target, query, ranges, chain_score_model,
                                    nthreads, show_progress);
    }

    // add endpoints
    ranges.emplace_back(0, 0, false, 0, 0, false);
    ranges.emplace_back(target.size(), target.size(), false, query.size(), query.size(), false);

    auto get_overlap_score = [&target,&chain_score_model,&target_idx](const Ranges &seed, SOffset overlap, SOffset rend) -> ChainScore {
        std::ignore = seed;
        assert(overlap >= 0);
        assert(rend <= seed.rend);
        assert(rend - overlap >= seed.rbegin);

        std::string_view target_w(target.data() + rend - overlap, target.data() + rend);
        return chain_score_model.get_match_score_logodds(target_idx, target_w);
    };

    auto get_gap_score = [&chain_score_model,&target,&query](SOffset rend_a, SOffset rend_b, SOffset qend_a,
                                              SOffset qend_b,
                                              SOffset overlap) -> ChainScore {
        rend_b -= overlap;
        qend_b -= overlap;
        assert(rend_a <= rend_b);
        assert(qend_a <= qend_b);
        assert(rend_a <= static_cast<SOffset>(target.size()));
        assert(qend_a <= static_cast<SOffset>(query.size()));
        assert(rend_b <= static_cast<SOffset>(target.size()));
        assert(qend_b <= static_cast<SOffset>(query.size()));

        SOffset dist = rend_b - rend_a;
        SOffset qdist = qend_b - qend_a;

        Offset gap_edits = std::abs(dist - qdist);
        return chain_score_model.get_gap_score(gap_edits);
    };

    auto get_mismatch_score
            = [&chain_score_model,&target_idx,&query_idx,&target,&query](SOffset rend_a, SOffset rbegin_b, SOffset rend_b, SOffset qend_a,
                                   SOffset qend_b, SOffset overlap) -> ChainScore {
        SOffset seed_size = rend_b - rbegin_b;
        assert(seed_size >= overlap);

        rend_b -= overlap;
        qend_b -= overlap;
        assert(rbegin_b <= rend_b);
        assert(rend_a <= rend_b);
        assert(qend_a <= qend_b);
        assert(rend_a <= static_cast<SOffset>(target.size()));
        assert(qend_a <= static_cast<SOffset>(query.size()));
        assert(rend_b <= static_cast<SOffset>(target.size()));
        assert(qend_b <= static_cast<SOffset>(query.size()));

        SOffset dist = rend_b - rend_a;
        SOffset qdist = qend_b - qend_a;

        SOffset min_dist = std::min(dist, qdist);

        if (seed_size > overlap)
            return 0;

        if (min_dist == dist) {
            assert(rend_a + min_dist == rbegin_b);
            assert(target.data() + rend_a + min_dist <= target.data() + target.size());
            std::string_view target_w(target.data() + rend_a, min_dist);
            return chain_score_model.get_mismatch_score_logodds(target_idx, target_w);
        } else {
            assert(query.data() + qend_a + min_dist <= query.data() + query.size());
            std::string_view query_w(query.data() + qend_a, min_dist);
            return chain_score_model.get_mismatch_score_logodds(query_idx, query_w);
        }
    };

    auto get_inv_score = [&chain_score_model]<bool open>(SOffset qend_a, SOffset qend_b) -> ChainScore {
        assert(qend_a <= qend_b);
        SOffset inv_len = qend_b - qend_a;
        ChainScore inv_score = inv_len * chain_score_model.inv_ext_s;

        if constexpr (open) {
            inv_score += chain_score_model.inv_open_s;
        }

        assert(inv_score <= 0);
        return inv_score;
    };

    std::vector<ChainTableElem> dp_table;
    dp_table.reserve(ranges.size());

    for (auto it = ranges.begin(); it != ranges.end(); ++it) {
        ChainScore chain_score = (it->rend == 0) ? 0 : ScoreModel::ninf_s;
        dp_table.emplace_back(chain_score, it);
    }
    assert(dp_table.size() == ranges.size());

    std::sort(dp_table.begin(), dp_table.end());

    // The bases that the inverted anchor b adds to an inversion after the inverted
    // anchor a in it
    auto get_inv_overlap = [](const Ranges &a, const Ranges &b) -> SOffset {
        return std::min(b.rend - std::max(b.rbegin, a.rend),
                        std::min(a.qbegin, b.qend) - b.qbegin);
    };

    // What the inverted anchor b adds to the score of an inversion when it comes after
    // the inverted anchor a in it, or ninf_s if it cannot. This only depends on a and b
    auto get_inv_hop_score = [&](const Ranges &a, const Ranges &b) -> ChainScore {
        assert(a.qorientation && b.qorientation);
        if (a.rbegin >= b.rbegin || a.rend >= b.rend)
            return ScoreModel::ninf_s;

        // must advance query, so we need qbegin_b < qbegin_a and qend_b < qend_a
        if (b.qbegin >= a.qbegin || b.qend >= a.qend)
            return ScoreModel::ninf_s;

        SOffset overlap = get_inv_overlap(a, b);
        assert(overlap > 0);

        // the query between b and a starts after the part of b that is left
        return get_gap_score(a.rend, b.rend, b.qbegin, a.qbegin, overlap)
                + get_mismatch_score(a.rend, b.rbegin, b.rend, b.qbegin + overlap, a.qbegin + overlap, overlap)
                + get_inv_score.operator()<false>(b.qbegin, a.qbegin)
                + get_overlap_score(b, overlap, b.rend);
    };

    // A hop from the anchor i to the anchor j, scored by update(). If i is the last
    // anchor of an inversion that j closes, then start is the first anchor of that
    // inversion, prev is the forward anchor before it and unclosed is the score of the
    // chain up to i before the inversion is closed. If the inversion has more than one
    // anchor, then start_succ is the anchor after start in it and end_pred the one
    // before i
    struct Hop {
        size_t start = nidx;
        size_t prev = nidx;
        ChainScore unclosed = 0;
        size_t start_succ = nidx;
        size_t end_pred = nidx;

        // whether j can follow i, and the score of the chain up to j then. If j is an
        // inverted anchor after a forward one, this is the score of an inversion that
        // only has j in it, before the forward anchor after it is known
        bool valid = false;
        ChainScore score = 0;
    };

    // Scores the hop from i to j, which is from a forward anchor, or from the last
    // anchor of an inversion to the forward anchor that closes it. Nothing in the table
    // is changed
    auto update = [&](size_t i, size_t j, Hop *hop) -> uint8_t {
        assert(hop);
        const ChainScore chain_score_a = dp_table[i].chain_score;
        const auto it_a = dp_table[i].it;

        it_a->assert_valid();
        const auto& [rbegin_a, rend_a, rorientation_a, qbegin_a, qend_a, qorientation_a,
                     left_trim_a, right_trim_a, entropy_a] = *it_a;

        SOffset mum_length_a = it_a->size();

        const auto it_b = dp_table[j].it;

        it_b->assert_valid();
        const auto& [rbegin_b, rend_b, rorientation_b, qbegin_b, qend_b, qorientation_b,
                     left_trim_b, right_trim_b, entropy_b] = *it_b;

        if (!chain_inversions && (qorientation_a || qorientation_b))
            return 0;

        SOffset mum_length_b = it_b->size();

        assert(rend_a <= rend_b);
        if (rend_a == rend_b && rbegin_a == rbegin_b && qbegin_a == qbegin_b && qend_a == qend_b)
            return 0;

        if (mum_length_a > 0 && mum_length_b > 0 && (rbegin_a >= rbegin_b || rend_a >= rend_b))
            return 0;

        if (!qorientation_a) { // forward to forward or inversion
            // make sure query is advanced
            if (mum_length_a > 0 && mum_length_b > 0 && (qend_a >= qend_b || qbegin_a >= qbegin_b))
                return 0;

            SOffset o1 = rend_b - std::max(rbegin_b, rend_a);
            SOffset o2 = qend_b - std::max(qbegin_b, qend_a);

            // the part of b that is left after removing what overlaps with a
            SOffset overlap = std::min(o1, o2);
            SOffset rbegin_trim = rbegin_b;
            SOffset rend_trim = rend_b;
            SOffset qend_trim = qend_b;

            if (qorientation_b) {
                // the target of a overlaps the start of an inverted b, but the query of
                // a overlaps the end of it, so compute_invs() trims b on both sides
                SOffset start_trim = mum_length_b - o1;
                SOffset end_trim = mum_length_b - o2;
                overlap = mum_length_b - start_trim - end_trim;

                // nothing is left of b, and since its query reaches a, no further
                // anchor can extend the inversion either
                if (overlap <= 0)
                    return 0;

                rbegin_trim = rbegin_b + start_trim;
                rend_trim = rend_b - end_trim;

                // the query after a and before the inversion ends where the query of
                // what is left of b begins
                qend_trim = qbegin_b + end_trim + overlap;
            }

            assert(overlap >= 0);
            assert(mum_length_b == 0 || overlap > 0);

            ChainScore gap_score = get_gap_score(rend_a, rend_trim, qend_a, qend_trim, overlap)
                                    + get_mismatch_score(rend_a, rbegin_trim, rend_trim, qend_a, qend_trim, overlap);

            ChainScore overlap_score_adj = get_overlap_score(*it_b, overlap, rend_trim);

            ChainScore base_chain_score = chain_score_a;
            if (qorientation_b) {
                assert(chain_inversions);
                base_chain_score += get_inv_score.operator()<true>(qbegin_b, qend_b);
            }

            ChainScore chain_score = base_chain_score + overlap_score_adj + gap_score;
            hop->valid = true;
            hop->score = chain_score;
            return 0;
        }

        assert(chain_inversions);
        assert(mum_length_a > 0);

        // a is in an inversion that start_a opened after the forward anchor prev_a, and
        // unclosed_a is the score of the chain up to a before that inversion is closed
        auto update_inv = [&](size_t start_a, size_t prev_a, ChainScore unclosed_a) -> uint8_t {
            assert(start_a < dp_table.size());
            assert(prev_a < dp_table.size());

            // an inverted anchor after an inverted one is scored by get_inv_hop_score()
            if (qorientation_b)
                return 0;

            { // inversion to forward

                auto prev_it = dp_table[prev_a].it;
                assert(!prev_it->qorientation);

                // SOffset prev_rend = prev_it->rend;
                SOffset prev_qend = prev_it->qend;
                if (prev_qend >= qbegin_b)
                    return 0;

                auto start_it = dp_table[start_a].it;
                const auto& [rbegin_start, rend_start, rrc_start, qbegin_start, qend_start, qrc_start, left_trim_start,
                             right_trim_start, entropy_start] = *start_it;
                assert(qbegin_a <= qbegin_start);
                assert(start_a == i || qbegin_a < qbegin_start);
                assert(qend_a <= qend_start);
                assert(start_a == i || qend_a < qend_start);
                assert(start_it->size() > 0);

                // make sure query is advanced
                if (mum_length_b > 0 && (qend_start >= qend_b || qbegin_start >= qbegin_b))
                    return 0;

                size_t i_prev = prev_it - ranges.begin();
                size_t i_start = start_it - ranges.begin();
                size_t i_end = dp_table[i].it - ranges.begin();
                size_t i_next = dp_table[j].it - ranges.begin();
                assert(!ranges[i_prev].qorientation);
                assert(ranges[i_start].qorientation);
                assert(ranges[i_end].qorientation);
                assert(!ranges[i_next].qorientation);

                auto [ql_1, query_w_1, query_rc_w_1, target_w_1, mum_length_1, q_begin_open, t_begin_open, overlap]
                    = extract_gap_seqs_switch<false>(target, query, query_rc,
                                                     ranges,
                                                     i_prev,
                                                     i_start,
                                                     i_end,
                                                     i_next);
                assert(q_begin_open == query_w_1.data() - query.data());
                assert(t_begin_open == target_w_1.data() - target.data());

                auto [ql_2, query_w_2, query_rc_w_2, target_w_2, mum_length_2, q_begin_close, t_begin_close, close_overlap]
                    = extract_gap_seqs_switch<true>(target, query, query_rc,
                                                    ranges,
                                                    i_prev,
                                                    i_start,
                                                    i_end,
                                                    i_next);
                assert(q_begin_close == query_rc_w_2.data() - query.data());
                assert(t_begin_close == target_w_2.data() - target.data());

                // for reference
                // // add this to rbegin, subtract this from qend
                // Offset start_target_trim = std::max<SOffset>(ti_1 + target_w_1.size() - best_chain[i].rbegin, 0);

                // // subtract this from qend, add this to rbegin
                // Offset start_query_trim = std::max<SOffset>(best_chain[i].qend - qi_2, 0);

                // Offset start_prefix_trim = std::max(start_target_trim, start_query_trim);

                // // add this to qbegin, subtract this from rend
                // Offset end_query_trim = std::max<SOffset>(qi_1 + query_w_1.size() - best_chain[j - 1].qbegin, 0);

                // // subtract this from rend, add this to qbegin
                // Offset end_target_trim = std::max<SOffset>(best_chain[j - 1].rend - ti_2, 0);

                // Offset end_suffix_trim = std::max(end_query_trim, end_target_trim);

                Offset start_target_trim = std::max<SOffset>(t_begin_open + target_w_1.size() - ranges[i_start].rbegin, 0);
                Offset start_query_trim = std::max<SOffset>(ranges[i_start].qend - q_begin_close, 0);
                Offset start_prefix_trim = std::max(start_target_trim, start_query_trim);

                Offset end_query_trim = std::max<SOffset>(q_begin_open + query_w_1.size() - ranges[i_end].qbegin, 0);
                Offset end_target_trim = std::max<SOffset>(ranges[i_end].rend - t_begin_close, 0);
                Offset end_suffix_trim = std::max(end_query_trim, end_target_trim);

                // the seed before i_end in the inversion
                size_t i_end_pred = i_start;

                if (i_start != i_end) {
                    if (start_prefix_trim >= ranges[i_start].size())
                        return 0;

                    if (end_suffix_trim >= ranges[i_end].size())
                        return 0;

                    // these next checks ensure that begin and end coordinates advance after trimming
                    assert(hop->start_succ != nidx);
                    assert(hop->end_pred != nidx);
                    size_t i_start_succ = dp_table[hop->start_succ].it - ranges.begin();
                    i_end_pred = dp_table[hop->end_pred].it - ranges.begin();
                    if (ranges[i_start].rbegin + static_cast<SOffset>(start_prefix_trim) >= ranges[i_start_succ].rbegin)
                        return 0;

                    if (ranges[i_end].rend - static_cast<SOffset>(end_suffix_trim) <= ranges[i_end_pred].rend)
                        return 0;

                    assert(ranges[i_end].qbegin < ranges[i_end_pred].qbegin);
                    if (ranges[i_end].qbegin + static_cast<SOffset>(end_suffix_trim) >= ranges[i_end_pred].qbegin)
                        return 0;

                    assert(ranges[i_start].qend > ranges[i_start_succ].qend);
                    if (ranges[i_start].qend - static_cast<SOffset>(start_prefix_trim) <= ranges[i_start_succ].qend)
                        return 0;
                } else {
                    if (start_prefix_trim + end_suffix_trim >= ranges[i_start].size())
                        return 0;
                }

                assert(overlap >= 0);
                assert(mum_length_b == 0 || overlap > 0);
                assert(close_overlap >= 0);
                assert(mum_length_b == 0 || close_overlap > 0);

                // compute_invs() trims start_prefix_trim bases off the start of the opening
                // seed and end_suffix_trim bases off the end of the closing seed, so score
                // the inversion with the coordinates it has after that
                SOffset t_inv_begin = ranges[i_start].rbegin + static_cast<SOffset>(start_prefix_trim);
                SOffset q_inv_end = ranges[i_start].qend - static_cast<SOffset>(start_prefix_trim);
                SOffset t_inv_end = ranges[i_end].rend - static_cast<SOffset>(end_suffix_trim);
                SOffset q_inv_begin = ranges[i_end].qbegin + static_cast<SOffset>(end_suffix_trim);
                assert(t_begin_open <= t_inv_begin);
                assert(t_inv_end <= ranges[i_next].rbegin);
                assert(q_begin_open <= q_inv_begin);
                assert(q_inv_end <= ranges[i_next].qbegin);

                // the bases left in the opening seed
                SOffset overlap_trim = (i_start != i_end ? ranges[i_start].rend : t_inv_end) - t_inv_begin;
                assert(overlap_trim > 0);
                assert(overlap_trim <= overlap);

                ChainScore overlap_score_adj = get_overlap_score(ranges[i_start], overlap_trim, t_inv_begin + overlap_trim);

                // the bases that the closing seed still adds to the inversion
                SOffset close_overlap_trim = overlap_trim;
                if (i_start != i_end && end_suffix_trim > 0) {
                    // the closing seed was scored untrimmed when it was added to the
                    // inversion, so replace that score
                    const Ranges &end_pred = ranges[i_end_pred];
                    SOffset close_overlap_inv = get_inv_overlap(end_pred, *it_a);
                    close_overlap_trim = close_overlap_inv - static_cast<SOffset>(end_suffix_trim);
                    assert(close_overlap_trim > 0);

                    overlap_score_adj += get_overlap_score(*it_a, close_overlap_trim, t_inv_end)
                                            - get_overlap_score(*it_a, close_overlap_inv, rend_a);
                }

                // forward seeds are never trimmed, so the next one is scored in full
                ChainScore close_overlap_score_adj = get_overlap_score(ranges[i_next], close_overlap, ranges[i_next].rend);

                SOffset t_end_open = t_inv_begin + overlap_trim;
                SOffset q_end_open_1 = q_inv_begin + overlap_trim;

                SOffset t_end_close = t_begin_close + target_w_2.size() + close_overlap;
                SOffset q_end_close_2 = q_begin_close + query_rc_w_2.size() + close_overlap;

                // the query between the forward seeds and the inversion is not inverted
                ChainScore open_gap_score_fw = get_gap_score(t_begin_open, t_end_open, q_begin_open, q_end_open_1, overlap_trim)
                        + get_mismatch_score(t_begin_open, t_end_open - overlap_trim, t_end_open, q_begin_open, q_end_open_1, overlap_trim);
                ChainScore close_gap_score_fw = get_gap_score(t_inv_end, t_end_close, q_inv_end, q_end_close_2, close_overlap)
                        + get_mismatch_score(t_inv_end, t_end_close - close_overlap, t_end_close, q_inv_end, q_end_close_2, close_overlap);

                // the query between the forward seeds and the inversion is inverted too
                SOffset q_begin_open_2 = q_inv_end;
                SOffset q_end_open_2 = ranges[i_next].qbegin + overlap_trim;
                ChainScore open_gap_score_bw = get_gap_score(t_begin_open, t_end_open, q_begin_open_2, q_end_open_2, overlap_trim)
                        + get_mismatch_score(t_begin_open, t_end_open - overlap_trim, t_end_open, q_begin_open_2, q_end_open_2, overlap_trim);

                SOffset q_begin_close_1 = q_begin_open;
                SOffset q_end_close_1 = q_inv_begin + close_overlap;
                ChainScore close_gap_score_bw = get_gap_score(t_inv_end, t_end_close, q_begin_close_1, q_end_close_1, close_overlap)
                        + get_mismatch_score(t_inv_end, t_end_close - close_overlap, t_end_close, q_begin_close_1, q_end_close_1, close_overlap);

                ChainScore close_gap_score = std::max(open_gap_score_fw + close_gap_score_fw,
                                                 open_gap_score_bw + close_gap_score_bw);

                ChainScore chain_score = unclosed_a
                                        + close_gap_score
                                        + overlap_score_adj + close_overlap_score_adj;

                hop->valid = true;
                hop->score = chain_score;
                return 0;
            }

            return 0;
        };

        return update_inv(hop->start, hop->prev, hop->unclosed);
    };

    const size_t npos = nidx;
    const size_t size = dp_table.size();
    auto is_inv = [&](size_t i) { return dp_table[i].it->qorientation; };

    // how many inverted anchors there are before each position of the table, so the
    // number of them between any two positions is known right away
    std::vector<size_t> num_inv(size + 1, 0);
    for (size_t i = 0; i < size; ++i) {
        num_inv[i + 1] = num_inv[i] + is_inv(i);
    }

    const size_t num_threads = std::max<size_t>(nthreads, 1);

    // What is kept for each inverted anchor, in the order of the table. The inverted
    // anchors between the positions i and j of the table are the ones from
    // num_inv[i + 1] to num_inv[j] of inv_anchors
    struct InvHop {
        uint32_t from;
        ChainScore score;
    };

    struct InvAnchor {
        // its position in the table
        size_t pos;

        // no chain of inverted anchors that ends with this anchor scores more than
        // this, whichever forward anchors are around the inversion and however they
        // trim it. This has all of every anchor, and the gaps between them
        ChainScore content = 0;

        // the inverted anchors before this one that it can come after, in order, each
        // with what this one adds after it, if these are kept
        std::vector<InvHop> hops;

        // For the gaps around an inversion, see get_best_prev(): the unanchored baseline
        // of the query where the anchor begins and of the target where it ends, and the
        // most that an unanchored stretch right after it in the target scores above the
        // baseline
        ChainScore base_q_begin = 0;
        ChainScore base_t_end = 0;
        ChainScore window_t = 0;

        // For the hops between inverted anchors, see for_each_best_inv_hop(): what all
        // of the anchor scores, its anti-diagonal, the baseline of the target where it
        // begins and of the query where it ends, the most that an unanchored stretch
        // right after its end in the query scores above the baseline, where it is among
        // the inverted anchors in the order of their anti-diagonals and from where to
        // before where the ones on its anti-diagonal are, where it is among them in
        // the order of where they begin in the query, the last ones first, and the
        // last target end of the anchors up to it
        ChainScore score = 0;
        SOffset alpha = 0;
        ChainScore base_t_begin = 0;
        ChainScore base_q_end = 0;
        ChainScore window_q = 0;
        size_t alpha_leaf = 0;
        size_t alpha_begin = 0;
        size_t alpha_end = 0;
        size_t qbegin_rank = 0;
        SOffset max_rend = 0;
    };

    // What is kept for each forward anchor, in the order of the table
    struct FwdAnchor {
        // its position in the table
        size_t pos;

        // no part of the anchor scores more than this
        ChainScore bound = 0;

        // the best final score of the forward anchors up to this one
        ChainScore max_score = ScoreModel::ninf_s;

        // The score of the best chain up to this anchor without inversions, and the
        // forward anchor before it in that chain. These are found first. With
        // inversions, no anchor scores less than this in the end, so whatever cannot get
        // an anchor above it can be skipped, also before the anchors nearer to it have
        // been tried. min_next_floor is the least of min_score minus bound over this
        // anchor and all forward anchors after it
        ChainScore min_score = ScoreModel::ninf_s;
        ChainScore min_next_floor = ScoreModel::ninf_s;
        size_t pred = nidx;

        // There is a better minimum once the scores of the forward anchors before an
        // anchor are final. The hops of the chain without inversions score the same
        // after any chain, so an anchor scores at least as much above its min_score
        // as each anchor before it in that chain does. gain is how much this anchor
        // scores above its min_score once its score is final, max_gain the most of
        // that over the forward anchors up to this one, and best_gain the most of it
        // over this anchor and all anchors before it in its chain without inversions
        ChainScore gain = 0;
        ChainScore max_gain = 0;
        ChainScore best_gain = 0;

        // while the inversions that an inverted anchor opens are chained: the last
        // anchor of this one's chain without inversions that is before that anchor
        size_t ancestor = nidx;

        // For the hops between forward anchors, see try_forward_hops(): what all of the
        // anchor scores, its diagonal, and the unanchored baseline of the target and of
        // the query where it begins and where it ends
        ChainScore score = 0;
        SOffset diag = 0;
        ChainScore base_t_begin = 0;
        ChainScore base_t_end = 0;
        ChainScore base_q_begin = 0;
        ChainScore base_q_end = 0;

        // the most that an unanchored stretch right after the anchor scores above the
        // baseline, in the target and in the query
        ChainScore window_t = 0;
        ChainScore window_q = 0;

        // where the anchor is among the forward anchors in the order of their
        // diagonals, and from where to before where the ones on its diagonal are
        size_t diag_leaf = 0;
        size_t diag_begin = 0;
        size_t diag_end = 0;

        // its place among the forward anchors in the order of their query ends
        size_t qend_rank = 0;
    };

    std::vector<InvAnchor> inv_anchors;
    std::vector<FwdAnchor> fwd_anchors;
    for (size_t i = 0; i < size; ++i) {
        if (is_inv(i)) {
            inv_anchors.emplace_back().pos = i;
        } else {
            fwd_anchors.emplace_back().pos = i;
        }
    }

    auto inv_range = [&](size_t x) -> const Ranges& { return *dp_table[inv_anchors[x].pos].it; };

    // What an inverted anchor adds after another one does not depend on the forward
    // anchors around the inversion, so it is found once for all of them. There can be
    // one of these hops for every two inverted anchors, so they are only kept if there
    // are not too many inverted anchors, and found again every time otherwise
    const size_t max_kept_inv_hops = size_t(1) << 27;
    const bool keep_inv_hops = chain_inversions && inv_anchors.size() <= std::numeric_limits<uint32_t>::max()
                                && inv_anchors.size() * (inv_anchors.size() - 1) / 2 <= max_kept_inv_hops;
    if (keep_inv_hops) {
        #pragma omp parallel for num_threads(num_threads) schedule(dynamic, 16)
        for (size_t b = 0; b < inv_anchors.size(); ++b) {
            const Ranges &range_b = inv_range(b);
            for (size_t a = 0; a < b; ++a) {
                ChainScore score = get_inv_hop_score(inv_range(a), range_b);
                if (score > ScoreModel::ninf_s)
                    inv_anchors[b].hops.emplace_back(a, score);
            }
        }
    }

    // Calls callback for each anchor from lo of inv_anchors on that passes filter and that
    // the anchor b can come after, in order, with what b adds after it
    auto for_each_inv_hop = [&](size_t b, size_t lo, const auto &filter, const auto &callback) {
        if (keep_inv_hops) {
            const auto &hops = inv_anchors[b].hops;
            auto it = std::lower_bound(hops.begin(), hops.end(), lo,
                                       [](const InvHop &hop, size_t a) { return hop.from < a; });
            for (; it != hops.end(); ++it) {
                if (filter(it->from))
                    callback(it->from, it->score);
            }

            return;
        }

        const Ranges &range_b = inv_range(b);
        for (size_t a = lo; a < b; ++a) {
            if (!filter(a))
                continue;

            ChainScore score = get_inv_hop_score(inv_range(a), range_b);
            if (score > ScoreModel::ninf_s)
                callback(a, score);
        }
    };

    // the gaps and what is estimated to mismatch between the point (t_a, q_a) and the
    // point (t_b, q_b)
    auto get_gap_mm_score = [&](SOffset t_a, SOffset t_b, SOffset q_a, SOffset q_b) -> ChainScore {
        return get_gap_score(t_a, t_b, q_a, q_b, 0) + get_mismatch_score(t_a, t_b, t_b, q_a, q_b, 0);
    };

    // whether an inversion that starts with the inverted anchor start can come after
    // the forward anchor prev at all
    auto can_open = [](const Ranges &prev, const Ranges &start) {
        return !prev.size() || (prev.rbegin < start.rbegin && prev.rend < start.rend
                                    && prev.qbegin < start.qbegin && prev.qend < start.qend);
    };

    // A forward anchor j does not have to be tried after every forward anchor before it.
    // The pair is skipped if even an upper bound on what a chain can score between the
    // two does not get j above the score that it already has. The bounds are:
    //
    // No part of an anchor scores more than all of it does, plus bound_slack for rounding.
    const ChainScore bound_slack = 1e-6L;
    auto get_max_anchor_score = [&](const Ranges &r) -> ChainScore {
        if (!r.size())
            return 0;

        return std::max<ChainScore>(chain_score_model.m, 0) * r.size()
                + target_idx.get_entropy(r.get_seq_from_target(target)) + bound_slack;
    };

    // No gap between two anchors scores more than max_gap_score. The gap score itself
    // is never positive, so this is the most that a stretch of the target or of the
    // query can score if it is estimated to mismatch, over all stretches. Without its
    // entropy, a stretch of some length scores at most a constant plus a slope times
    // its length, and the entropy of a stretch is a difference of two terms, one for
    // where it begins and one for where it ends. So the best stretch is found with one
    // pass over the sequence
    auto get_max_mismatch_score = [&](const SeqIndex &idx, std::string_view seq) -> ChainScore {
        const size_t n = seq.size();
        auto get_entropy = [&](size_t begin, size_t end) -> ChainScore {
            return idx.get_entropy(seq.substr(begin, end - begin));
        };

        // what the first len bases score without their entropy. This only depends on len
        auto get_base_score = [&](size_t len) -> ChainScore {
            return chain_score_model.get_mismatch_score_logodds(idx, seq.substr(0, len)) - get_entropy(0, len);
        };

        ChainScore best = 0;
        for (size_t len = 1; len <= std::min<size_t>(entropy_k, n); ++len) {
            ChainScore base_score = get_base_score(len);
            for (size_t begin = 0; begin + len <= n; ++begin) {
                best = std::max(best, base_score + get_entropy(begin, begin + len));
            }
        }

        if (n <= entropy_k)
            return best;

        // past the end of the table of estimates, the base score grows by slope per base
        const ChainScore slope = chain_score_model.c2 * (chain_score_model.x - chain_score_model.m)
                                    + chain_score_model.m;
        const size_t table_len = chain_score_model.est_mismatches.size() > chain_score_model.min_len
            ? chain_score_model.est_mismatches.size() - chain_score_model.min_len : 0;
        ChainScore max_base = ScoreModel::ninf_s;
        for (size_t len = entropy_k + 1; len <= std::min(n, std::max<size_t>(table_len, entropy_k) + 1); ++len) {
            max_base = std::max(max_base, get_base_score(len) - slope * len);
        }

        // the stretch from begin to end, with end - begin > entropy_k, scores at most
        // max_base + (entropy(0, end) + slope * end)
        //          + (entropy(begin, begin + entropy_k + 1) - entropy(0, begin + entropy_k + 1) - slope * begin)
        ChainScore best_begin = ScoreModel::ninf_s;
        for (size_t end = entropy_k + 1; end <= n; ++end) {
            const size_t begin = end - (entropy_k + 1);
            const ChainScore prefix_entropy = get_entropy(0, end);
            best_begin = std::max(best_begin, get_entropy(begin, end) - prefix_entropy - slope * begin);
            best = std::max(best, max_base + prefix_entropy + slope * end + best_begin);
        }

        return best;
    };

    // Chaining without inversions does not try a forward anchor after every forward
    // anchor before it. Most of what a hop from an anchor i to an anchor j scores is
    // something that only depends on i plus something that only depends on j:
    //
    // If i is on the diagonal of j or on one above it, the gap between them is shorter
    // in the target, so the unanchored stretch that is scored is in the target. Its
    // entropy is that of the target up to j minus that up to i, other than for the
    // first few bases, and what it scores without its entropy is a slope times its
    // length plus something that is never more than max_window_base. The gap cost is
    // the gap open cost plus a slope times how far apart the two diagonals are, plus
    // a logarithm of that, which is never negative. If i is on a diagonal below that
    // of j, it is the same with the query.
    //
    // So for each of the two, the anchors are kept in a tree in the order of their
    // diagonals, with their part of the score once it is final. The best ones for j are
    // then looked up, highest first. Each is scored in full, and once the next one
    // cannot score more than the best one so far, no other one can. This does not hold
    // for the anchors that overlap j, in the target or in the query, since j is trimmed
    // for these. They are few, and all of them are tried.
    //
    // An anchor on the diagonal of j or above it that ends before j in the target also
    // ends before it in the query, and all anchors that end before j in the target have
    // their final score when it is the turn of j. So for these, one tree is enough. An
    // anchor on a diagonal below that of j that has its final score may be after j in
    // the query, and there can be many of these. So for the diagonals below, the lookup
    // is among the anchors that end before j in the query, see MaxTree2D. All of these
    // end before j in the target.

    // the heaps that the lookups in the trees work with, one for each thread
    using TreeRanges = std::vector<MaxTreeBase<ChainScore>::TreeRange>;
    std::vector<TreeRanges> thread_ranges(num_threads);

    // the slopes and the gap open cost. The trees are only used if dropping the
    // logarithm from the gap cost does not make it higher, and if the leaves can be
    // numbered with what MaxTree2D numbers them with
    const ChainScore gap_open = chain_score_model.open;
    const ChainScore gap_slope = chain_score_model.c1;
    const ChainScore window_slope = chain_score_model.c2 * (chain_score_model.x - chain_score_model.m)
                                        + chain_score_model.m;
    const bool use_trees = gap_open >= 0 && gap_slope >= 0 && chain_score_model.h >= 0
                                && fwd_anchors.size() < MaxTree2D<ChainScore>::none;

    // what an unanchored stretch of len bases scores without its entropy, as in
    // get_mismatch_score_logodds(), and the most that this is above the slope
    auto get_window_base = [&](size_t len) -> ChainScore {
        const auto &est = chain_score_model.est_mismatches;
        size_t n = len + chain_score_model.min_len - 1;
        size_t nest_idx = std::min(n, est.size() - 1);
        long double est_nmm = est[nest_idx] + chain_score_model.c2 * (n - nest_idx) + 1.0L;
        long double est_nm = static_cast<long double>(len) - est_nmm;
        return est_nmm * chain_score_model.x + est_nm * chain_score_model.m;
    };

    ChainScore max_window_base = std::numeric_limits<ChainScore>::lowest();
    {
        // past the end of the table of estimates, it only grows by the slope
        const size_t table_len = std::max<size_t>(chain_score_model.est_mismatches.size(), chain_score_model.min_len)
                                    - chain_score_model.min_len + 2;
        for (size_t len = 1; len <= table_len; ++len) {
            max_window_base = std::max(max_window_base, get_window_base(len) - window_slope * len);
        }
    }

    // the entropy of the first x bases of seq with the slope times x, and how much more
    // than this gains over a stretch that begins at x a stretch can score at most
    auto get_base = [&](const SeqIndex &idx, std::string_view seq, size_t x) -> ChainScore {
        return idx.get_entropy(seq.substr(0, x)) + window_slope * x;
    };

    auto get_max_window = [&](const SeqIndex &idx, std::string_view seq, size_t x) -> ChainScore {
        // the entropy of a stretch is that of the sequence up to its end minus that up
        // to its beginning plus something that only depends on its first bases
        ChainScore max_first = std::numeric_limits<ChainScore>::lowest();
        ChainScore before = idx.get_entropy(seq.substr(0, x));
        for (size_t len = 1; len <= entropy_k + 1 && x + len <= seq.size(); ++len) {
            max_first = std::max(max_first, idx.get_entropy(seq.substr(x, len))
                                                - (idx.get_entropy(seq.substr(0, x + len)) - before));
        }

        // an empty stretch scores nothing
        return std::max<ChainScore>(max_window_base + max_first, 0) + bound_slack;
    };

    // the forward anchors in the order of their diagonals, and in that of their query ends
    std::vector<size_t> fwd_by_diag(fwd_anchors.size());
    std::vector<std::pair<SOffset, size_t>> fwd_by_qend(fwd_anchors.size());
    if (use_trees) {
        #pragma omp parallel for num_threads(num_threads)
        for (size_t f = 0; f < fwd_anchors.size(); ++f) {
            FwdAnchor &anchor = fwd_anchors[f];
            const Ranges &r = *dp_table[anchor.pos].it;
            anchor.score = get_overlap_score(r, r.size(), r.rend);
            anchor.diag = r.rend - r.qend;
            anchor.base_t_begin = get_base(target_idx, target, r.rbegin);
            anchor.base_t_end = get_base(target_idx, target, r.rend);
            anchor.base_q_begin = get_base(query_idx, query, r.qbegin);
            anchor.base_q_end = get_base(query_idx, query, r.qend);
            anchor.window_t = get_max_window(target_idx, target, r.rend);
            anchor.window_q = get_max_window(query_idx, query, r.qend);
            fwd_by_diag[f] = f;
            fwd_by_qend[f] = { r.qend, f };
        }

        std::sort(fwd_by_diag.begin(), fwd_by_diag.end(), [&](size_t a, size_t b) {
            return std::make_pair(fwd_anchors[a].diag, a) < std::make_pair(fwd_anchors[b].diag, b);
        });
        std::sort(fwd_by_qend.begin(), fwd_by_qend.end());
        for (size_t rank = 0; rank < fwd_by_qend.size(); ++rank) {
            fwd_anchors[fwd_by_qend[rank].second].qend_rank = rank;
        }

        for (size_t begin = 0; begin < fwd_by_diag.size(); ) {
            size_t end = begin;
            while (end < fwd_by_diag.size()
                    && fwd_anchors[fwd_by_diag[end]].diag == fwd_anchors[fwd_by_diag[begin]].diag) {
                ++end;
            }

            for (size_t leaf = begin; leaf < end; ++leaf) {
                FwdAnchor &anchor = fwd_anchors[fwd_by_diag[leaf]];
                anchor.diag_leaf = leaf;
                anchor.diag_begin = begin;
                anchor.diag_end = end;
            }

            begin = end;
        }
    }

    // the forward anchors of which the score is final, for the anchors on their
    // diagonal or below it, and for the ones above it
    std::vector<uint32_t> leaf_of_qend_rank(use_trees ? fwd_anchors.size() : 0);
    for (size_t rank = 0; rank < leaf_of_qend_rank.size(); ++rank) {
        leaf_of_qend_rank[rank] = fwd_anchors[fwd_by_qend[rank].second].diag_leaf;
    }

    MaxTree<ChainScore> tree_t(use_trees ? fwd_anchors.size() : 0);
    MaxTree2D<ChainScore> tree_q(leaf_of_qend_rank);

    if (use_trees && chain_inversions) {
        #pragma omp parallel for num_threads(num_threads)
        for (size_t x = 0; x < inv_anchors.size(); ++x) {
            const Ranges &r = inv_range(x);
            inv_anchors[x].base_q_begin = get_base(query_idx, query, r.qbegin);
            inv_anchors[x].base_t_end = get_base(target_idx, target, r.rend);
            inv_anchors[x].window_t = get_max_window(target_idx, target, r.rend);
        }
    }

    // The gap before an inversion, if the query in it is not inverted, is the one
    // between a forward anchor and the point where the first anchor of the inversion
    // begins in the target and its last one begins in the query. This is scored like a
    // hop to a forward anchor that begins at that point, so the best forward anchor is
    // looked up in the same trees.
    //
    // This is the best score of a chain up to the point (t, q) that comes from one of
    // the forward anchors before the position f_end among them that end at max_qend or
    // before it in the query, with the position of that anchor in the table. All of
    // these end before t in the target, and their scores are final. base_t and base_q
    // are get_base() at t and at q. Of the anchors with the best score, the first one
    // is kept. Without the trees, the anchors from f_begin on are gone through
    auto get_best_prev = [&](SOffset t, SOffset q, ChainScore base_t, ChainScore base_q,
                             size_t f_begin, size_t f_end, SOffset max_qend) {
        std::pair<ChainScore, size_t> best(ScoreModel::ninf_s, npos);
        auto try_prev = [&](size_t f, ChainScore bound) {
            const size_t p_pos = fwd_anchors[f].pos;
            const Ranges &prev = *dp_table[p_pos].it;
            const ChainScore prev_score = dp_table[p_pos].chain_score;
            if (prev_score <= ScoreModel::ninf_s || prev.qend > max_qend)
                return;

            const ChainScore score = prev_score + get_gap_mm_score(prev.rend, t, prev.qend, q);
            assert(score <= bound);
            std::ignore = bound;

            if (score > best.first || (score == best.first && p_pos < best.second))
                best = { score, p_pos };
        };

        if (!use_trees) {
            for (size_t f = f_begin; f < f_end; ++f) {
                try_prev(f, std::numeric_limits<ChainScore>::max());
            }

            return best;
        }

        // the leaves of the anchors on the diagonal of the point, and how many anchors
        // end in the query where they can
        const SOffset diag = t - q;
        const size_t diag_begin = std::partition_point(fwd_by_diag.begin(), fwd_by_diag.end(), [&](size_t f) {
            return fwd_anchors[f].diag < diag;
        }) - fwd_by_diag.begin();
        const size_t diag_end = std::partition_point(fwd_by_diag.begin() + diag_begin, fwd_by_diag.end(), [&](size_t f) {
            return fwd_anchors[f].diag <= diag;
        }) - fwd_by_diag.begin();
        const size_t num_ranks = std::upper_bound(fwd_by_qend.begin(), fwd_by_qend.end(),
                                                  std::make_pair(max_qend, std::numeric_limits<size_t>::max()))
                                    - fwd_by_qend.begin();

        const ChainScore bound_t = base_t + gap_slope * diag + bound_slack;
        const ChainScore bound_q = base_q - gap_slope * diag - gap_open + bound_slack;
        auto try_leaf = [&](size_t leaf, ChainScore max_score) {
            if (max_score <= best.first)
                return false;

            if (fwd_by_diag[leaf] < f_end)
                try_prev(fwd_by_diag[leaf], max_score);

            return true;
        };

        TreeRanges &tree_ranges = thread_ranges[omp_get_thread_num()];
        tree_t.for_each_best(diag_begin, diag_end, tree_ranges, [&](size_t leaf, ChainScore value) {
            return try_leaf(leaf, value + bound_t);
        });
        tree_t.for_each_best(diag_end, fwd_anchors.size(), tree_ranges, [&](size_t leaf, ChainScore value) {
            return try_leaf(leaf, value + bound_t - gap_open);
        });
        tree_q.for_each_best(num_ranks, diag_begin, tree_ranges, [&](size_t leaf, ChainScore value) {
            return try_leaf(leaf, value + bound_q);
        });

        return best;
    };

    // A hop from an inverted anchor to the one after it in an inversion is scored like
    // one between forward anchors, with the query going the other way: the gap is as
    // long as their anti-diagonals are apart, which are where they begin in the target
    // plus where they end in the query, and it is shorter in the target if the first
    // one is on the higher one. So if the scores of these hops are not kept, the best
    // inverted anchor before one is looked up in the same way, in trees that have the
    // anchors of the chain that is being built: in the order of their anti-diagonals,
    // and for the ones on a lower one than the anchor, among the ones that begin after
    // it ends in the query
    const bool lookup_inv_hops = use_trees && chain_inversions && !keep_inv_hops
                                    && inv_anchors.size() < MaxTree2D<ChainScore>::none;
    std::vector<size_t> inv_by_alpha(lookup_inv_hops ? inv_anchors.size() : 0);
    std::vector<std::pair<SOffset, size_t>> inv_by_qbegin(inv_by_alpha.size());
    if (lookup_inv_hops) {
        #pragma omp parallel for num_threads(num_threads)
        for (size_t x = 0; x < inv_anchors.size(); ++x) {
            InvAnchor &anchor = inv_anchors[x];
            const Ranges &r = inv_range(x);
            anchor.score = get_overlap_score(r, r.size(), r.rend);
            anchor.alpha = r.rbegin + r.qend;
            anchor.base_t_begin = get_base(target_idx, target, r.rbegin);
            anchor.base_q_end = get_base(query_idx, query, r.qend);
            anchor.window_q = get_max_window(query_idx, query, r.qend);
            inv_by_alpha[x] = x;
            inv_by_qbegin[x] = { r.qbegin, x };
        }

        std::sort(inv_by_alpha.begin(), inv_by_alpha.end(), [&](size_t a, size_t b) {
            return std::make_pair(inv_anchors[a].alpha, a) < std::make_pair(inv_anchors[b].alpha, b);
        });
        for (size_t begin = 0; begin < inv_by_alpha.size(); ) {
            size_t end = begin;
            while (end < inv_by_alpha.size()
                    && inv_anchors[inv_by_alpha[end]].alpha == inv_anchors[inv_by_alpha[begin]].alpha) {
                ++end;
            }

            for (size_t leaf = begin; leaf < end; ++leaf) {
                InvAnchor &anchor = inv_anchors[inv_by_alpha[leaf]];
                anchor.alpha_leaf = leaf;
                anchor.alpha_begin = begin;
                anchor.alpha_end = end;
            }

            begin = end;
        }

        // the ones that begin last in the query first
        std::sort(inv_by_qbegin.begin(), inv_by_qbegin.end(), std::greater<>());
        SOffset max_rend = 0;
        for (size_t x = 0; x < inv_anchors.size(); ++x) {
            inv_anchors[inv_by_qbegin[x].second].qbegin_rank = x;
            max_rend = std::max(max_rend, inv_range(x).rend);
            inv_anchors[x].max_rend = max_rend;
        }
    }

    // the trees, and the anchors that are in them. Each thread has its own
    struct InvTrees {
        MaxTree<ChainScore> by_target;
        MaxTree2D<ChainScore> by_query;
        std::vector<size_t> added;
    };

    std::vector<InvTrees> inv_trees;
    if (lookup_inv_hops) {
        std::vector<uint32_t> leaf_of_qbegin_rank(inv_anchors.size());
        for (size_t rank = 0; rank < leaf_of_qbegin_rank.size(); ++rank) {
            leaf_of_qbegin_rank[rank] = inv_anchors[inv_by_qbegin[rank].second].alpha_leaf;
        }

        const InvTrees empty{ MaxTree<ChainScore>(inv_anchors.size()), MaxTree2D<ChainScore>(leaf_of_qbegin_rank), {} };
        inv_trees.assign(num_threads, empty);
    }

    // the chain up to the inverted anchor x scores this, so the anchors after it can
    // look it up
    auto add_inv = [&](InvTrees &trees, size_t x, ChainScore score) {
        const InvAnchor &anchor = inv_anchors[x];
        score += chain_score_model.inv_ext_s * inv_range(x).qbegin;
        trees.by_target.set(anchor.alpha_leaf,
                            score - anchor.base_t_end + anchor.window_t - gap_slope * anchor.alpha);
        trees.by_query.set(anchor.qbegin_rank, anchor.alpha_leaf,
                           score + anchor.base_q_begin + gap_slope * anchor.alpha);
        trees.added.emplace_back(x);
    };

    auto clear_inv = [&](InvTrees &trees) {
        for (size_t x : trees.added) {
            trees.by_target.unset(inv_anchors[x].alpha_leaf);
            trees.by_query.unset(inv_anchors[x].qbegin_rank, inv_anchors[x].alpha_leaf);
        }

        trees.added.clear();
    };

    // Calls callback for the anchors in the trees that the inverted anchor b can come
    // after, with what b adds after each, the ones with which a chain up to b can
    // score the most first. callback returns what the chain scores, less the score of
    // all of b if tail is 0, and best is the best one of these so far. Once the next
    // anchor cannot beat it, it stops. An anchor that overlaps b trims it, so what b
    // adds after it is not what the trees have. These are the anchors from lo on that
    // end after b begins in the target and the ones that begin inside b in the query.
    // They are few, and callback is called for all of them, whether they are in the
    // trees or not
    auto for_each_best_inv_hop = [&](const InvTrees &trees, size_t b, size_t lo, ChainScore tail,
                                     const ChainScore &best, const auto &callback) {
        const InvAnchor &to = inv_anchors[b];
        const Ranges &range_b = inv_range(b);
        auto try_overlapping = [&](size_t a) {
            const ChainScore hop_score = get_inv_hop_score(inv_range(a), range_b);
            if (hop_score > ScoreModel::ninf_s)
                callback(a, hop_score);
        };

        const size_t first = std::partition_point(inv_anchors.begin() + lo, inv_anchors.begin() + b,
                                                  [&](const InvAnchor &anchor) {
                                                      return anchor.max_rend <= range_b.rbegin;
                                                  }) - inv_anchors.begin();
        for (size_t a = first; a < b; ++a) {
            if (inv_range(a).rend > range_b.rbegin)
                try_overlapping(a);
        }

        const auto qbegin_overlap = std::partition_point(inv_by_qbegin.begin(), inv_by_qbegin.end(),
                                                         [&](const auto &anchor) {
                                                             return anchor.first >= range_b.qend;
                                                         });
        for (auto it = qbegin_overlap; it != inv_by_qbegin.end() && it->first > range_b.qbegin; ++it) {
            if (it->second >= lo && it->second < b && inv_range(it->second).rend <= range_b.rbegin)
                try_overlapping(it->second);
        }

        const ChainScore rest = tail - chain_score_model.inv_ext_s * range_b.qbegin + bound_slack;
        const ChainScore bound_t = to.base_t_begin + gap_slope * to.alpha + rest;
        const ChainScore bound_q = to.window_q - to.base_q_end - gap_slope * to.alpha - gap_open + rest;
        auto try_leaf = [&](size_t leaf, ChainScore max_score) {
            if (max_score <= best)
                return false;

            // the ones that overlap b in the target were tried already
            const size_t a = inv_by_alpha[leaf];
            if (inv_range(a).rend <= range_b.rbegin) {
                const ChainScore hop_score = get_inv_hop_score(inv_range(a), range_b);
                assert(hop_score > ScoreModel::ninf_s);
                const ChainScore score = callback(a, hop_score);
                assert(score <= max_score);
                std::ignore = score;
            }

            return true;
        };

        TreeRanges &tree_ranges = thread_ranges[omp_get_thread_num()];
        trees.by_target.for_each_best(to.alpha_begin, to.alpha_end, tree_ranges, [&](size_t leaf, ChainScore value) {
            return try_leaf(leaf, value + bound_t);
        });
        trees.by_target.for_each_best(to.alpha_end, inv_anchors.size(), tree_ranges,
                                      [&](size_t leaf, ChainScore value) {
            return try_leaf(leaf, value + bound_t - gap_open);
        });
        trees.by_query.for_each_best(qbegin_overlap - inv_by_qbegin.begin(), to.alpha_begin, tree_ranges,
                                     [&](size_t leaf, ChainScore value) {
            return try_leaf(leaf, value + bound_q);
        });
    };

    // An inversion between two forward anchors is scored with the better of two readings
    // of the gaps around it, so the best one is the better of the best one for each of
    // the readings. These are found separately:
    //
    // If the query in the gaps is inverted too, then the gap before the inversion only
    // depends on its first anchor and the gap after it only on its last one, once both
    // forward anchors are known. So the inverted anchors between them are chained like
    // forward anchors are, with one table that has an entry per anchor. This is
    // chain_between().
    //
    // If the query in the gaps is not inverted, then both gaps depend on the first and on
    // the last anchor of the inversion, but the gap before it does not depend on the
    // forward anchor after it, and the gap after it not on the forward anchor before
    // it. So for each first and last anchor, the best forward anchor before them is
    // found on its own, and then the inversion is closed with each forward anchor after
    // them. This is chain_from_start().
    using BestInv = std::pair<ChainScore, std::vector<size_t>>;

    // The tables of chain_between(), with an entry per inverted anchor between the two
    // forward anchors: the bases that are trimmed off its start if it is the first one of
    // the inversion, the score up to it if it is the first one, the best score up to it
    // if it is not, and for that score the anchor before it and whether that anchor is
    // the first one
    struct PairTable {
        std::vector<SOffset> start_trim;
        std::vector<ChainScore> start_score;
        std::vector<ChainScore> ext_score;
        std::vector<size_t> ext_last;
        std::vector<char> ext_from_start;

        // if the anchor before an anchor is looked up: the anchors that are trimmed if
        // they are the first one
        std::vector<size_t> trimmed_starts;
    };

    // The inversions between the forward anchors i and j if the query in the gaps is
    // inverted too. best has the best score of a chain up to j so far. If one of these
    // scores higher, it is replaced by that score and the anchors of the inversion, from
    // its last one to its first one
    auto chain_between = [&](size_t i, size_t j, PairTable &table, BestInv &best) {
        const Ranges &prev = *dp_table[i].it;
        const Ranges &next = *dp_table[j].it;
        if (prev.qend >= next.qbegin)
            return;

        const size_t lo = num_inv[i + 1];
        const size_t m = num_inv[j] - lo;
        const bool next_empty = !next.size();
        const ChainScore prev_score = dp_table[i].chain_score;
        const ChainScore next_score = get_overlap_score(next, next.size(), next.rend);

        auto &[start_trims, start_scores, ext_scores, ext_lasts, ext_from_starts, trimmed_starts] = table;
        trimmed_starts.clear();
        start_trims.resize(m);
        start_scores.resize(m);
        ext_scores.resize(m);
        ext_lasts.resize(m);
        ext_from_starts.resize(m);

        // If the anchor before an anchor is looked up, the trees have the anchors that
        // further ones can come after, with the best score up to each. This is its score
        // as the first one only if it is not trimmed then, since what is left of it
        // would have to be in order with the anchor after it. The ones that are trimmed
        // are few, and are tried one by one
        InvTrees *trees = lookup_inv_hops ? &inv_trees[omp_get_thread_num()] : nullptr;
        auto get_tree_score = [&](size_t a) {
            return std::max(ext_scores[a], start_trims[a] ? ScoreModel::ninf_s : start_scores[a]);
        };

        // the last anchor of the best inversion of more than one anchor, the one before
        // it and whether that one is the first
        size_t best_end = npos;
        size_t best_pred = npos;
        bool best_pred_start = false;
        auto check = [&](ChainScore score, size_t end, size_t pred, bool pred_start) {
            if (score > best.first) {
                best.first = score;
                best_end = end;
                best_pred = pred;
                best_pred_start = pred_start;
            }
        };

        for (size_t x = 0; x < m; ++x) {
            const Ranges &r = inv_range(lo + x);
            const SOffset len = r.size();

            // what compute_invs() trims off its start if it is the first anchor of the
            // inversion, and off its end if it is the last one
            const SOffset start_trim = std::max<SOffset>({ prev.rend - r.rbegin, r.qend - next.qbegin, 0 });
            const SOffset end_trim = std::max<SOffset>({ prev.qend - r.qbegin, r.rend - next.rbegin, 0 });

            // the query has to advance from the first anchor to the forward anchor after
            // the inversion, and the target from the last one
            const bool can_start = can_open(prev, r)
                                    && (next_empty || (r.qend < next.qend && r.qbegin < next.qbegin));
            const bool can_end = (next_empty || (r.rbegin < next.rbegin && r.rend < next.rend))
                                    && end_trim < len;

            start_trims[x] = start_trim;
            start_scores[x] = ScoreModel::ninf_s;
            ext_scores[x] = ScoreModel::ninf_s;
            ext_lasts[x] = npos;
            ext_from_starts[x] = false;

            // the gap after it if it is the last anchor, of which the query is the one
            // between the forward anchor before the inversion and it
            const ChainScore close_score = !can_end ? ScoreModel::ninf_s
                : get_gap_mm_score(r.rend - end_trim, next.rbegin, prev.qend, r.qbegin + end_trim) + next_score;

            if (can_start && start_trim < len) {
                // the gap before it if it is the first anchor, of which the query is the
                // one between it and the forward anchor after the inversion
                const ChainScore open_score = prev_score + get_inv_score.operator()<true>(r.qbegin, r.qend)
                    + get_gap_mm_score(prev.rend, r.rbegin + start_trim, r.qend - start_trim, next.qbegin);

                // an inversion of this anchor alone, which is trimmed on both sides
                if (can_end && start_trim + end_trim < len) {
                    ChainScore score = open_score + close_score
                        + get_overlap_score(r, len - start_trim - end_trim, r.rend - end_trim);
                    if (score > best.first) {
                        best.first = score;
                        best.second.assign(1, inv_anchors[lo + x].pos);
                        best_end = npos;
                    }
                }

                // the first anchor of an inversion of more anchors, with what is left of it
                start_scores[x] = open_score + get_overlap_score(r, len - start_trim, r.rend);
            }

            // if the query of prev reaches an anchor, then it is trimmed there, so the
            // inversion has to end at it
            auto can_extend = [&](size_t a_inv) {
                size_t a = a_inv - lo;
                return (start_scores[a] > ScoreModel::ninf_s || ext_scores[a] > ScoreModel::ninf_s)
                        && prev.qend < inv_range(a_inv).qbegin;
            };

            // Of the anchors with the best score, the first one is kept, as the first
            // anchor of the inversion if it scores the same as that
            auto try_hop = [&](size_t a_inv, ChainScore hop_score) {
                const size_t a = a_inv - lo;
                const Ranges &range_a = inv_range(a_inv);
                auto is_better = [&](ChainScore score, bool from_start) {
                    return score > ext_scores[x]
                            || (score == ext_scores[x]
                                    && (a < ext_lasts[x] || (a == ext_lasts[x] && from_start && !ext_from_starts[x])));
                };

                // what is left of the first anchor has to be in order with the one after it
                const bool from_start = start_scores[a] > ScoreModel::ninf_s
                                            && range_a.rbegin + start_trims[a] < r.rbegin
                                            && range_a.qend - start_trims[a] > r.qend;
                const bool from_ext = ext_scores[a] > ScoreModel::ninf_s;

                // If this anchor is trimmed when it ends the inversion, then what is left
                // of it depends on the anchor before it, so the inversion is closed after
                // each of them
                if (end_trim > 0 && can_end && r.rend - end_trim > range_a.rend && r.qbegin + end_trim < range_a.qbegin) {
                    const SOffset inv_overlap = get_inv_overlap(range_a, r);
                    assert(inv_overlap > end_trim);
                    const ChainScore end_score = hop_score + close_score
                                                    + get_overlap_score(r, inv_overlap - end_trim, r.rend - end_trim)
                                                    - get_overlap_score(r, inv_overlap, r.rend);
                    if (from_start)
                        check(start_scores[a] + end_score, x, a, true);

                    if (from_ext)
                        check(ext_scores[a] + end_score, x, a, false);
                }

                if (from_start && is_better(start_scores[a] + hop_score, true)) {
                    ext_scores[x] = start_scores[a] + hop_score;
                    ext_lasts[x] = a;
                    ext_from_starts[x] = true;
                }

                if (from_ext && is_better(ext_scores[a] + hop_score, false)) {
                    ext_scores[x] = ext_scores[a] + hop_score;
                    ext_lasts[x] = a;
                    ext_from_starts[x] = false;
                }

                return get_tree_score(a) + hop_score;
            };

            // an inversion that ends with a trimmed anchor is closed after each anchor
            // before it, so these are all gone through
            if (!trees || (end_trim > 0 && can_end)) {
                for_each_inv_hop(lo + x, lo, can_extend, try_hop);
            } else {
                for (size_t a : trimmed_starts) {
                    if (!can_extend(lo + a))
                        continue;

                    const ChainScore hop_score = get_inv_hop_score(inv_range(lo + a), r);
                    if (hop_score > ScoreModel::ninf_s)
                        try_hop(lo + a, hop_score);
                }

                for_each_best_inv_hop(*trees, lo + x, lo, inv_anchors[lo + x].score, ext_scores[x],
                                      [&](size_t a_inv, ChainScore hop_score) {
                    return can_extend(a_inv) ? try_hop(a_inv, hop_score) : ScoreModel::ninf_s;
                });
            }

            if (!end_trim && can_end && ext_scores[x] > ScoreModel::ninf_s)
                check(ext_scores[x] + close_score, x, ext_lasts[x], ext_from_starts[x]);

            if (trees) {
                if (start_trims[x] && start_scores[x] > ScoreModel::ninf_s)
                    trimmed_starts.emplace_back(x);

                if (get_tree_score(x) > ScoreModel::ninf_s && prev.qend < r.qbegin)
                    add_inv(*trees, lo + x, get_tree_score(x));
            }
        }

        if (trees)
            clear_inv(*trees);

        if (best_end == npos)
            return;

        best.second.assign(1, inv_anchors[lo + best_end].pos);
        for (size_t x = best_pred; true; x = ext_lasts[x]) {
            best.second.emplace_back(inv_anchors[lo + x].pos);
            if (best_pred_start)
                break;

            best_pred_start = ext_from_starts[x];
        }
    };

    const ChainScore max_gap_score = std::max(get_max_mismatch_score(target_idx, target),
                                              get_max_mismatch_score(query_idx, query)) + bound_slack;

    // the content of each inverted anchor, from the ones of the anchors before it
    for (size_t x = 0; chain_inversions && x < inv_anchors.size(); ++x) {
        const Ranges &r = inv_range(x);

        // what a chain up to the anchor a scores at most with the hop from a to x, but
        // without what x adds
        auto get_content = [&](size_t a, ChainScore hop_score) {
            return inv_anchors[a].content + hop_score - get_overlap_score(r, get_inv_overlap(inv_range(a), r), r.rend);
        };

        ChainScore best = 0;
        if (keep_inv_hops) {
            for (const InvHop &hop : inv_anchors[x].hops) {
                best = std::max(best, get_content(hop.from, hop.score));
            }
        } else if (lookup_inv_hops) {
            for_each_best_inv_hop(inv_trees[0], x, 0, 0, best, [&](size_t a, ChainScore hop_score) {
                const ChainScore content = get_content(a, hop_score);
                best = std::max(best, content);
                return content;
            });
        } else {
            // the hops were not kept, so this goes through all anchors before x
            #pragma omp parallel for num_threads(num_threads) schedule(static) reduction(max: best) if(x >= 256)
            for (size_t a = 0; a < x; ++a) {
                ChainScore hop_score = get_inv_hop_score(inv_range(a), r);
                if (hop_score > ScoreModel::ninf_s)
                    best = std::max(best, get_content(a, hop_score));
            }
        }

        inv_anchors[x].content = get_max_anchor_score(r) + best;
        if (lookup_inv_hops)
            add_inv(inv_trees[0], x, inv_anchors[x].content);
    }

    if (lookup_inv_hops)
        clear_inv(inv_trees[0]);

    // the most of these over a range of inverted anchors, from a table of the most over
    // each range of which the size is a power of two
    std::vector<std::vector<ChainScore>> inv_content_maxes(1);
    for (size_t x = 0; chain_inversions && x < inv_anchors.size(); ++x) {
        inv_content_maxes[0].emplace_back(inv_anchors[x].content);
    }

    const size_t num_contents = inv_content_maxes[0].size();
    for (size_t width = 2; width <= num_contents; width *= 2) {
        auto &maxes = inv_content_maxes.emplace_back(num_contents - width + 1);
        const auto &half = inv_content_maxes[inv_content_maxes.size() - 2];
        for (size_t x = 0; x < maxes.size(); ++x) {
            maxes[x] = std::max(half[x], half[x + width / 2]);
        }
    }

    auto get_max_inv_content = [&](size_t lo, size_t hi) {
        assert(lo < hi && hi <= num_contents);
        const size_t level = std::bit_width(hi - lo) - 1;
        return std::max(inv_content_maxes[level][lo], inv_content_maxes[level][hi - (size_t(1) << level)]);
    };

    // what a chain can score at most from a forward anchor with the score prev_score to
    // a forward anchor of which no part scores more than next_bound: directly, and
    // with an inversion of the inverted anchors from lo to hi in between
    auto get_hop_bound = [&](ChainScore prev_score, ChainScore next_bound) {
        return prev_score + max_gap_score + next_bound;
    };

    auto get_inv_bound = [&](ChainScore prev_score, ChainScore next_bound, size_t lo, size_t hi) {
        return prev_score + chain_score_model.inv_open_s + 2 * max_gap_score
                + get_max_inv_content(lo, hi) + next_bound;
    };

    for (size_t f = 0; f < fwd_anchors.size(); ++f) {
        fwd_anchors[f].bound = get_max_anchor_score(*dp_table[fwd_anchors[f].pos].it);
    }

    // the least score that the forward anchor f has in the end, if ancestor is an anchor
    // before it in its chain without inversions of which the score is final
    auto get_min_score = [&](size_t f, size_t ancestor) {
        return fwd_anchors[f].min_score + (ancestor != nidx ? fwd_anchors[ancestor].best_gain : 0);
    };

    // The chain of inverted anchors that one of them, s, opens if trim bases are trimmed
    // off its start. This is co-linear chaining from a single anchor. For the anchor
    // that is b anchors after s in inv_anchors, at b: the best score up to it, without the
    // chain before the inversion and without s itself, the anchor before it for that
    // score, and the anchor after s. Only the first m anchors from s on are chained
    struct InvRow {
        std::vector<ChainScore> scores;
        std::vector<size_t> last;
        std::vector<size_t> succ;
    };

    auto get_inv_row = [&](size_t s, SOffset trim, size_t m) {
        const Ranges &start = inv_range(s);
        assert(m && s + m <= inv_anchors.size());

        InvRow row;
        row.scores.assign(m, ScoreModel::ninf_s);
        row.last.assign(m, npos);
        row.succ.assign(m, npos);
        row.scores[0] = get_inv_score.operator()<true>(start.qbegin, start.qend);

        // something has to be left of the start for further anchors to come after it
        if (trim >= static_cast<SOffset>(start.size()))
            return row;

        InvTrees *trees = lookup_inv_hops ? &inv_trees[omp_get_thread_num()] : nullptr;
        for (size_t b = 1; b < m; ++b) {
            const Ranges &range_b = inv_range(s + b);

            // what is left of the start has to be in order with the anchor after it
            const bool after_start = start.rbegin + trim < range_b.rbegin && start.qend - trim > range_b.qend;
            auto can_extend = [&](size_t a_inv) {
                return row.scores[a_inv - s] > ScoreModel::ninf_s && (a_inv != s || after_start);
            };

            // of the anchors with the best score, the first one is kept
            auto try_hop = [&](size_t a_inv, ChainScore hop_score) {
                const size_t a = a_inv - s;
                const ChainScore score = row.scores[a] + hop_score;
                if (score > row.scores[b] || (score == row.scores[b] && a < row.last[b])) {
                    row.scores[b] = score;
                    row.last[b] = a;
                    row.succ[b] = a ? row.succ[a] : b;
                }

                return score;
            };

            if (!trees) {
                for_each_inv_hop(s + b, s, can_extend, try_hop);
                continue;
            }

            // the start is not in the trees, since what is left of it has to be in order
            // with the anchor
            if (after_start) {
                const ChainScore hop_score = get_inv_hop_score(start, range_b);
                if (hop_score > ScoreModel::ninf_s)
                    try_hop(s, hop_score);
            }

            for_each_best_inv_hop(*trees, s + b, s + 1, inv_anchors[s + b].score, row.scores[b],
                                  [&](size_t a_inv, ChainScore hop_score) {
                return row.scores[a_inv - s] > ScoreModel::ninf_s ? try_hop(a_inv, hop_score) : ScoreModel::ninf_s;
            });

            if (row.scores[b] > ScoreModel::ninf_s)
                add_inv(*trees, s + b, row.scores[b]);
        }

        if (trees)
            clear_inv(*trees);

        return row;
    };

    // The inversions that the inverted anchor at the position s_pos of the table opens,
    // if the query in the gaps around them is not inverted.
    // All forward anchors that they can come after are before s_pos, so their scores are
    // final. If a forward anchor before or after the inversion trims it, then the gaps
    // do depend on both forward anchors, so these are scored one by one
    auto chain_from_start = [&](size_t s_pos) {
        const size_t s = num_inv[s_pos];
        const Ranges &start = *dp_table[s_pos].it;
        const SOffset start_len = start.size();

        // the forward anchors before and after s_pos
        const size_t f_split = s_pos - s;
        if (!f_split)
            return;

        // No chain scores more than this before what an inversion from s has in it, and
        // with the gaps around it, whichever forward anchor it comes after
        const ChainScore prev_bound = fwd_anchors[f_split - 1].max_score + chain_score_model.inv_open_s
                                        + 2 * max_gap_score;

        // The forward anchors after s that an inversion from s can still get above the
        // score that they have, or will have at least. An inversion before one of them
        // has inverted anchors before it only, and m is how many anchors from s on that
        // is at most
        std::vector<size_t> nexts;
        std::vector<ChainScore> next_floors;
        size_t m = 0;
        ChainScore min_floor = std::numeric_limits<ChainScore>::max();
        const ChainScore max_content = get_max_inv_content(s, inv_anchors.size());
        for (size_t f = f_split; f < fwd_anchors.size(); ++f) {
            // none of the anchors from here on
            if (prev_bound + max_content <= fwd_anchors[f].min_next_floor)
                break;

            // the last anchor before s in the best chain without inversions up to this one
            const size_t pred = fwd_anchors[f].pred;
            fwd_anchors[f].ancestor = pred == npos || pred < f_split ? pred : fwd_anchors[pred].ancestor;

            const size_t n_pos = fwd_anchors[f].pos;
            const size_t hi = num_inv[n_pos];
            const ChainScore floor = std::max(dp_table[n_pos].chain_score, get_min_score(f, fwd_anchors[f].ancestor))
                                        - fwd_anchors[f].bound;
            if (prev_bound + get_max_inv_content(s, hi) <= floor)
                continue;

            nexts.emplace_back(f);
            next_floors.emplace_back(floor);
            m = std::max(m, hi - s);
            min_floor = std::min(min_floor, floor);
        }

        if (nexts.empty())
            return;

        // The forward anchors before s that score too low for an inversion from s after
        // them to get any of these above its score are left out. The best score of the
        // forward anchors up to each one never goes down, so they are the first ones
        const ChainScore prev_floor = min_floor - chain_score_model.inv_open_s - 2 * max_gap_score
                                        - get_max_inv_content(s, s + m);
        const size_t f_first = std::upper_bound(fwd_anchors.begin(), fwd_anchors.begin() + f_split, prev_floor,
                                                [](ChainScore floor, const FwdAnchor &anchor) {
                                                    return floor < anchor.max_score;
                                                }) - fwd_anchors.begin();
        if (f_first == f_split)
            return;

        // The forward anchors before s that end after it begins in the target, so they
        // trim it. They are right before it in the table
        const size_t f_overlap = std::partition_point(fwd_anchors.begin(), fwd_anchors.begin() + f_split,
                                                      [&](const FwdAnchor &anchor) {
                                                          return dp_table[anchor.pos].it->rend <= start.rbegin;
                                                      }) - fwd_anchors.begin();
        const ChainScore start_base_t = use_trees ? get_base(target_idx, target, start.rbegin) : 0;

        // the chains from s, for every number of bases that a forward anchor trims off it
        // A trim is less than the length of s, so the chain for it is looked up by it
        // directly
        const uint32_t no_row = std::numeric_limits<uint32_t>::max();
        std::vector<uint32_t> row_of_trim(start_len, no_row);
        std::vector<SOffset> trims(1, 0);
        row_of_trim[0] = 0;
        auto add_trim = [&](SOffset trim) {
            if (trim > 0 && trim < start_len && row_of_trim[trim] == no_row) {
                row_of_trim[trim] = trims.size();
                trims.emplace_back(trim);
            }
        };

        for (size_t f = use_trees ? f_overlap : f_first; f < f_split; ++f) {
            add_trim(dp_table[fwd_anchors[f].pos].it->rend - start.rbegin);
        }

        for (size_t f : nexts) {
            add_trim(start.qend - dp_table[fwd_anchors[f].pos].it->qbegin);
        }

        std::vector<InvRow> rows(trims.size());
        for (size_t k = 0; k < trims.size(); ++k) {
            rows[k] = get_inv_row(s, trims[k], m);
        }

        auto get_row = [&](SOffset trim) -> const InvRow& {
            assert(trim >= 0 && trim < start_len && row_of_trim[trim] != no_row);
            return rows[row_of_trim[trim]];
        };

        const InvRow &row = rows[0];

        // what is left of the start if trim bases are trimmed off it
        auto get_start_score = [&](SOffset trim) {
            return get_overlap_score(start, start_len - trim, start.rend);
        };

        // and if it is the last anchor of the inversion too, so both trims are on it
        auto get_single_score = [&](SOffset start_trim, SOffset end_trim) {
            return get_overlap_score(start, start_len - start_trim - end_trim, start.rend - end_trim);
        };

        // The chain of row_t, for which start_trim bases are trimmed off the start, up to
        // the anchor b if b ends the inversion and end_trim bases are trimmed off its
        // end: the score, with what is left of b, and the anchor before b, or ninf_s if
        // there is no such chain. If b is trimmed, then what is left of it depends on
        // the anchor before it, so this is the best one of them. Other than by the
        // trims, it does not depend on the forward anchors around the inversion, so it
        // is found before they are gone through
        auto get_end = [&](const InvRow &row_t, SOffset start_trim, size_t b, SOffset end_trim) {
            std::pair<ChainScore, size_t> best(ScoreModel::ninf_s, npos);
            const Ranges &end = inv_range(s + b);
            if (end_trim >= static_cast<SOffset>(end.size()))
                return best;

            if (!end_trim) {
                best = { row_t.scores[b], row_t.last[b] };
                return best;
            }

            auto in_order = [&](size_t a_inv) {
                if (row_t.scores[a_inv - s] <= ScoreModel::ninf_s)
                    return false;

                // what is left of b has to be in order with the anchor before it
                const Ranges &range_a = inv_range(a_inv);
                if (end.rend - end_trim <= range_a.rend || end.qbegin + end_trim >= range_a.qbegin)
                    return false;

                // and if that is the start, what is left of the start with b
                return a_inv != s || (start.rbegin + start_trim < end.rbegin && start.qend - start_trim > end.qend);
            };

            for_each_inv_hop(s + b, s, in_order, [&](size_t a_inv, ChainScore hop_score) {
                const SOffset inv_overlap = get_inv_overlap(inv_range(a_inv), end);
                assert(inv_overlap > end_trim);
                ChainScore score = row_t.scores[a_inv - s] + hop_score
                                    + get_overlap_score(end, inv_overlap - end_trim, end.rend - end_trim)
                                    - get_overlap_score(end, inv_overlap, end.rend);
                if (score > best.first)
                    best = { score, a_inv - s };
            });

            return best;
        };

        // A forward anchor before the inversion that trims it, for one anchor that the
        // inversion ends with: its position, the bases that it trims off the start and
        // off the end, the score of the chain up to the last anchor of the inversion,
        // with the gap before the inversion, and the chain from s that this is from,
        // with the anchor before the last one in it
        struct TrimmingPrev {
            size_t pos;
            SOffset start_trim;
            SOffset end_trim;
            ChainScore score;
            const InvRow *row;
            size_t pred;
        };

        // For each anchor that the inversion can end with: the best score of a chain up
        // to a forward anchor that does not trim the inversion, with the gap after it,
        // that anchor, and the forward anchors before the inversion that do trim it
        std::vector<ChainScore> open_scores(m, ScoreModel::ninf_s);
        std::vector<size_t> open_prevs(m, npos);
        std::vector<std::vector<TrimmingPrev>> trimming_prevs(m);

        // The forward anchor f before an inversion from s that ends with the anchor b.
        // If it does not trim the inversion, it is kept if it is the best one of these
        // so far. If it does, it is added to the ones that trim it
        auto try_prev = [&](size_t f, size_t b) {
            const size_t p_pos = fwd_anchors[f].pos;
            const Ranges &prev = *dp_table[p_pos].it;
            const Ranges &end = inv_range(s + b);
            const ChainScore prev_score = dp_table[p_pos].chain_score;
            if (prev_score <= ScoreModel::ninf_s || prev.qend >= end.qend)
                return;

            const SOffset start_trim = std::max<SOffset>(prev.rend - start.rbegin, 0);
            const SOffset end_trim = std::max<SOffset>(prev.qend - end.qbegin, 0);
            if (!start_trim && !end_trim) {
                ChainScore score = prev_score + get_gap_mm_score(prev.rend, start.rbegin, prev.qend, end.qbegin);
                if (score > open_scores[b]) {
                    open_scores[b] = score;
                    open_prevs[b] = p_pos;
                }

                return;
            }

            if (!can_open(prev, start))
                return;

            const ChainScore gap_score = prev_score + get_gap_mm_score(prev.rend, start.rbegin + start_trim,
                                                                       prev.qend, end.qbegin + end_trim);
            if (!b) {
                // the inversion of s alone
                if (start_trim + end_trim < start_len) {
                    trimming_prevs[0].emplace_back(p_pos, start_trim, end_trim,
                                                   gap_score + row.scores[0] + get_single_score(start_trim, end_trim),
                                                   &row, npos);
                }

                return;
            }

            if (start_trim >= start_len)
                return;

            const InvRow &row_t = get_row(start_trim);
            auto [end_score, pred] = get_end(row_t, start_trim, b, end_trim);
            if (end_score > ScoreModel::ninf_s) {
                trimming_prevs[b].emplace_back(p_pos, start_trim, end_trim,
                                               gap_score + get_start_score(start_trim) + end_score,
                                               &row_t, pred);
            }
        };

        // All forward anchors before an inversion from s that ends with the anchor b.
        // With the trees, the best one that does not trim the inversion is looked up,
        // and the ones that trim it are the ones that end in the query inside b and the
        // ones that overlap s in the target
        auto try_prevs = [&](size_t b) {
            if (!use_trees) {
                for (size_t f = f_first; f < f_split; ++f) {
                    try_prev(f, b);
                }

                return;
            }

            const Ranges &end = inv_range(s + b);
            std::tie(open_scores[b], open_prevs[b])
                = get_best_prev(start.rbegin, end.qbegin, start_base_t, inv_anchors[s + b].base_q_begin,
                                f_first, f_overlap, end.qbegin);

            std::vector<size_t> trimming;
            for (auto it = std::upper_bound(fwd_by_qend.begin(), fwd_by_qend.end(),
                                            std::make_pair(end.qbegin, std::numeric_limits<size_t>::max()));
                    it != fwd_by_qend.end() && it->first < end.qend; ++it) {
                if (it->second < f_overlap)
                    trimming.emplace_back(it->second);
            }

            std::sort(trimming.begin(), trimming.end());
            for (size_t f : trimming) {
                try_prev(f, b);
            }

            for (size_t f = f_overlap; f < f_split; ++f) {
                try_prev(f, b);
            }
        };

        try_prevs(0);

        #pragma omp parallel for num_threads(num_threads) schedule(dynamic, 16)
        for (size_t b = 1; b < m; ++b) {
            if (row.scores[b] > ScoreModel::ninf_s)
                try_prevs(b);
        }

        const ChainScore start_score = get_start_score(0);

        // The gap after an inversion, if the query in it is not inverted, is the one
        // between the point where the last anchor of the inversion ends in the target
        // and its first one, s, ends in the query, and the forward anchor after it. It
        // is scored like a hop from a forward anchor that ends at that point. So with
        // the trees, the anchors that an inversion from s can end with are kept in the
        // order of their target ends, with the best score up to each one for the forward
        // anchors before the inversion that do not trim it: once for a gap that is
        // shorter in the target, and once for one that is shorter in the query. A
        // forward anchor after the inversion then looks up the best ones of these.
        // What trims the inversion is not looked up: the forward anchors before it that
        // do are few, and trimmed_ends are the anchors that have one
        std::vector<size_t> ends_by_rend(use_trees ? m : 0);
        MaxTree<ChainScore> close_t(ends_by_rend.size());
        MaxTree<ChainScore> close_q(ends_by_rend.size());
        std::vector<size_t> trimmed_ends;
        const ChainScore start_base_q = use_trees ? get_base(query_idx, query, start.qend) : 0;
        const ChainScore start_window_q = use_trees ? get_max_window(query_idx, query, start.qend) : 0;
        auto get_rend = [&](size_t b) { return inv_range(s + b).rend; };
        if (use_trees) {
            for (size_t b = 0; b < m; ++b) {
                ends_by_rend[b] = b;
            }

            auto by_rend = [&](size_t a, size_t b) { return get_rend(a) < get_rend(b); };
            if (!std::is_sorted(ends_by_rend.begin(), ends_by_rend.end(), by_rend))
                std::stable_sort(ends_by_rend.begin(), ends_by_rend.end(), by_rend);

            for (size_t leaf = 0; leaf < m; ++leaf) {
                const size_t b = ends_by_rend[leaf];
                if (!trimming_prevs[b].empty())
                    trimmed_ends.emplace_back(b);

                if (open_scores[b] <= ScoreModel::ninf_s || row.scores[b] <= ScoreModel::ninf_s)
                    continue;

                const InvAnchor &end = inv_anchors[s + b];
                const ChainScore score = open_scores[b] + row.scores[b] + start_score;
                close_t.set(leaf, score - end.base_t_end + end.window_t - gap_slope * get_rend(b));
                close_q.set(leaf, score + gap_slope * get_rend(b));
            }
        }

        #pragma omp parallel for num_threads(num_threads) schedule(dynamic, 16)
        for (size_t k = 0; k < nexts.size(); ++k) {
            const size_t f = nexts[k];
            const size_t n_pos = fwd_anchors[f].pos;
            const Ranges &next = *dp_table[n_pos].it;
            const bool next_empty = !next.size();

            // the query has to advance from the start to the forward anchor after it
            if (!next_empty && (start.qend >= next.qend || start.qbegin >= next.qbegin))
                continue;

            const SOffset next_start_trim = std::max<SOffset>(start.qend - next.qbegin, 0);
            if (next_start_trim >= start_len)
                continue;

            const ChainScore next_score = get_overlap_score(next, next.size(), next.rend);

            // an inversion that ends with an anchor up to which no chain of inverted
            // anchors scores more than this cannot get the forward anchor above its score
            const ChainScore content_floor = next_floors[k] - prev_bound;

            // The best inversion, the forward anchor before it, and the anchors of the
            // inversion: the last one, the one before it and the chain that this is from.
            // Of the ones with the best score, the one with the first last anchor is
            // kept, and for that anchor the first forward anchor before the inversion,
            // where the best one that does not trim it comes first. order is the place
            // of a forward anchor in that
            ChainScore best_score = dp_table[n_pos].chain_score;
            size_t best_prev = npos;
            size_t best_end = npos;
            size_t best_pred = npos;
            size_t best_order = 0;
            const InvRow *best_row = nullptr;
            auto check = [&](ChainScore score, size_t p_pos, size_t b, size_t pred, const InvRow &row_t, size_t order) {
                if (score > best_score || (score == best_score && best_end != npos
                                                && std::make_pair(b, order) < std::make_pair(best_end, best_order))) {
                    best_score = score;
                    best_prev = p_pos;
                    best_end = b;
                    best_pred = pred;
                    best_order = order;
                    best_row = &row_t;
                }
            };

            const size_t m_next = num_inv[n_pos] - s;
            assert(m_next <= m);

            // The best forward anchor before an inversion that ends with the anchor b
            // if this forward anchor trims next_end_trim bases off its end: only the gap
            // before the inversion depends on the forward anchors before it that do
            // not trim it, so the best one is found for that
            auto get_open = [&](size_t b, SOffset next_end_trim) {
                const SOffset t = start.rbegin + next_start_trim;
                const SOffset end_qbegin = inv_range(s + b).qbegin;
                const SOffset q = end_qbegin + next_end_trim;
                return get_best_prev(t, q,
                                     use_trees ? get_base(target_idx, target, t) : 0,
                                     use_trees ? get_base(query_idx, query, q) : 0,
                                     f_first, f_overlap, end_qbegin);
            };

            // The inversions from s that end with the anchor b, which is before this
            // forward anchor. If neither trims the other, then the best forward anchor
            // before the inversion that does not trim it either is only tried if
            // with_open
            auto try_end = [&](size_t b, bool with_open) {
                if (b >= m_next)
                    return;

                if (!b) {
                    // the inversion of s alone, if the target advances from it to the
                    // forward anchor after it
                    if (inv_anchors[s].content <= content_floor
                            || (!next_empty && (start.rbegin >= next.rbegin || start.rend >= next.rend)))
                        return;

                    auto get_close_score = [&](SOffset start_trim, SOffset end_trim) {
                        return get_gap_mm_score(start.rend - end_trim, next.rbegin, start.qend - start_trim, next.qbegin)
                                + next_score;
                    };

                    const SOffset next_end_trim = std::max<SOffset>(start.rend - next.rbegin, 0);
                    if (!next_start_trim && !next_end_trim) {
                        if (with_open && open_scores[0] > ScoreModel::ninf_s) {
                            check(open_scores[0] + row.scores[0] + get_single_score(0, 0) + get_close_score(0, 0),
                                  open_prevs[0], 0, npos, row, 0);
                        }

                        for (size_t x = 0; x < trimming_prevs[0].size(); ++x) {
                            const TrimmingPrev &prev = trimming_prevs[0][x];
                            check(prev.score + get_close_score(prev.start_trim, prev.end_trim),
                                  prev.pos, 0, npos, row, x + 1);
                        }
                    } else if (next_start_trim + next_end_trim < start_len) {
                        // the forward anchor after it trims it. The best forward anchor
                        // before it that does not, and then the ones that trim it too
                        auto [open_score, open_prev] = get_open(0, next_end_trim);
                        if (open_score > ScoreModel::ninf_s) {
                            check(open_score + row.scores[0] + get_single_score(next_start_trim, next_end_trim)
                                    + get_close_score(next_start_trim, next_end_trim),
                                  open_prev, 0, npos, row, 0);
                        }

                        for (size_t x = 0; x < trimming_prevs[0].size(); ++x) {
                            const TrimmingPrev &trimming = trimming_prevs[0][x];
                            const SOffset start_trim = std::max(trimming.start_trim, next_start_trim);
                            const SOffset end_trim = std::max(trimming.end_trim, next_end_trim);
                            if (start_trim + end_trim >= start_len)
                                continue;

                            const Ranges &prev = *dp_table[trimming.pos].it;
                            check(dp_table[trimming.pos].chain_score
                                    + get_gap_mm_score(prev.rend, start.rbegin + start_trim, prev.qend, start.qbegin + end_trim)
                                    + row.scores[0] + get_single_score(start_trim, end_trim)
                                    + get_close_score(start_trim, end_trim),
                                  trimming.pos, 0, npos, row, x + 1);
                        }
                    }

                    return;
                }

                if (row.scores[b] <= ScoreModel::ninf_s || inv_anchors[s + b].content <= content_floor)
                    return;

                // the target has to advance from the end to the forward anchor after it
                const Ranges &end = inv_range(s + b);
                if (!next_empty && (end.rbegin >= next.rbegin || end.rend >= next.rend))
                    return;

                // the gap after the inversion and the forward anchor after it, for an
                // inversion that is trimmed by these bases at its start and at its end
                auto get_close_score = [&](SOffset start_trim, SOffset end_trim) {
                    return get_gap_mm_score(end.rend - end_trim, next.rbegin, start.qend - start_trim, next.qbegin)
                            + next_score;
                };

                const SOffset next_end_trim = std::max<SOffset>(end.rend - next.rbegin, 0);
                if (!next_start_trim && !next_end_trim) {
                    if (with_open && open_scores[b] > ScoreModel::ninf_s) {
                        check(open_scores[b] + row.scores[b] + start_score + get_close_score(0, 0),
                              open_prevs[b], b, row.last[b], row, 0);
                    }

                    for (size_t x = 0; x < trimming_prevs[b].size(); ++x) {
                        const TrimmingPrev &prev = trimming_prevs[b][x];
                        check(prev.score + get_close_score(prev.start_trim, prev.end_trim),
                              prev.pos, b, prev.pred, *prev.row, x + 1);
                    }

                    return;
                }

                // The forward anchor after the inversion trims it. The best forward
                // anchor before it that does not, and then the ones that trim it too
                const InvRow &row_t = get_row(next_start_trim);
                auto [end_score, pred] = get_end(row_t, next_start_trim, b, next_end_trim);
                if (end_score > ScoreModel::ninf_s) {
                    auto [open_score, open_prev] = get_open(b, next_end_trim);
                    if (open_score > ScoreModel::ninf_s) {
                        check(open_score + get_start_score(next_start_trim) + end_score
                                + get_close_score(next_start_trim, next_end_trim),
                              open_prev, b, pred, row_t, 0);
                    }
                }

                for (size_t x = 0; x < trimming_prevs[b].size(); ++x) {
                    const TrimmingPrev &trimming = trimming_prevs[b][x];
                    const SOffset start_trim = std::max(trimming.start_trim, next_start_trim);
                    const SOffset end_trim = std::max(trimming.end_trim, next_end_trim);
                    const InvRow &row_p = get_row(start_trim);
                    auto [end_score_p, pred_p] = get_end(row_p, start_trim, b, end_trim);
                    if (end_score_p <= ScoreModel::ninf_s)
                        continue;

                    const Ranges &prev = *dp_table[trimming.pos].it;
                    check(dp_table[trimming.pos].chain_score
                            + get_gap_mm_score(prev.rend, start.rbegin + start_trim, prev.qend, end.qbegin + end_trim)
                            + get_start_score(start_trim) + end_score_p + get_close_score(start_trim, end_trim),
                          trimming.pos, b, pred_p, row_p, x + 1);
                }
            };

            if (!use_trees || next_start_trim) {
                // every anchor that the inversion can end with
                for (size_t b = 0; b < m_next; ++b) {
                    try_end(b, true);
                }
            } else {
                // The anchors that end before this forward anchor in the target, for the
                // forward anchors before the inversion that do not trim it. The gap has
                // the same length in the target and in the query if the anchor ends at
                // no_gap_rend in the target. It is shorter in the target if the anchor
                // ends after that, and shorter in the query if it ends before
                const FwdAnchor &to = fwd_anchors[f];
                const SOffset no_gap_rend = to.diag + start.qend;
                auto get_leaf = [&](SOffset rend) {
                    return std::partition_point(ends_by_rend.begin(), ends_by_rend.end(),
                                                [&](size_t b) { return get_rend(b) < rend; })
                            - ends_by_rend.begin();
                };
                const size_t no_gap_begin = get_leaf(no_gap_rend);
                const size_t no_gap_end = get_leaf(no_gap_rend + 1);
                const size_t before_end = get_leaf(next.rbegin + 1);
                assert(no_gap_end <= before_end);

                const ChainScore tail = to.score + bound_slack;
                const ChainScore bound_t = to.base_t_begin + gap_slope * no_gap_rend + tail;
                const ChainScore bound_q = to.base_q_begin - start_base_q + start_window_q
                                            - gap_slope * no_gap_rend - gap_open + tail;
                auto try_leaf = [&](size_t leaf, ChainScore max_score) {
                    if (max_score <= best_score)
                        return false;

                    const size_t b = ends_by_rend[leaf];
                    assert(b < m_next);
                    const ChainScore score = open_scores[b] + row.scores[b] + start_score
                        + (get_gap_mm_score(get_rend(b), next.rbegin, start.qend, next.qbegin) + next_score);
                    assert(score <= max_score);
                    check(score, open_prevs[b], b, row.last[b], row, 0);
                    return true;
                };

                TreeRanges &tree_ranges = thread_ranges[omp_get_thread_num()];
                close_t.for_each_best(no_gap_begin, no_gap_end, tree_ranges, [&](size_t leaf, ChainScore value) {
                    return try_leaf(leaf, value + bound_t);
                });
                close_t.for_each_best(no_gap_end, before_end, tree_ranges, [&](size_t leaf, ChainScore value) {
                    return try_leaf(leaf, value + bound_t - gap_open);
                });
                close_q.for_each_best(0, no_gap_begin, tree_ranges, [&](size_t leaf, ChainScore value) {
                    return try_leaf(leaf, value + bound_q);
                });

                // the same anchors, for the forward anchors before the inversion that
                // do trim it
                for (size_t b : trimmed_ends) {
                    if (get_rend(b) <= next.rbegin)
                        try_end(b, false);
                }

                // and the anchors that this forward anchor trims, which end inside it
                for (size_t leaf = before_end; leaf < m && get_rend(ends_by_rend[leaf]) < next.rend; ++leaf) {
                    try_end(ends_by_rend[leaf], true);
                }
            }

            if (best_end == npos)
                continue;

            dp_table[n_pos].chain_score = best_score;
            dp_table[n_pos].last = best_prev;
            dp_table[n_pos].inv.assign(1, inv_anchors[s + best_end].pos);
            if (best_end) {
                for (size_t x = best_pred; x; x = best_row->last[x]) {
                    dp_table[n_pos].inv.emplace_back(inv_anchors[s + x].pos);
                }

                dp_table[n_pos].inv.emplace_back(s_pos);
            }
        }
    };

    // the score of the forward anchor at the position j of the table is final
    auto set_final = [&](size_t j) {
        const size_t f_j = j - num_inv[j];
        fwd_anchors[f_j].max_score = std::max(f_j ? fwd_anchors[f_j - 1].max_score : ScoreModel::ninf_s,
                                              dp_table[j].chain_score);
        if (fwd_anchors[f_j].min_score > ScoreModel::ninf_s) {
            fwd_anchors[f_j].gain = dp_table[j].chain_score - fwd_anchors[f_j].min_score;
            fwd_anchors[f_j].best_gain = std::max<ChainScore>(fwd_anchors[f_j].gain, fwd_anchors[f_j].pred != npos ? fwd_anchors[fwd_anchors[f_j].pred].best_gain : 0);
        }

        fwd_anchors[f_j].max_gain = std::max<ChainScore>(fwd_anchors[f_j].gain, f_j ? fwd_anchors[f_j - 1].max_gain : 0);
    };

    // Looks up the best hop to the forward anchor at the position j of the table from a
    // forward anchor before it, and gives j its score if that is more than j has. The
    // trees have the forward anchors before j of which the score is final
    auto try_forward_hops = [&](size_t j) {
        const size_t f_j = j - num_inv[j];
        const FwdAnchor &to = fwd_anchors[f_j];
        const Ranges &next = *dp_table[j].it;

        // tries j after the forward anchor f. If j is not trimmed for it, then the hop
        // does not score more than bound. Of the hops with the best score, the one
        // from the nearest anchor is kept. A hop does not replace an inversion that
        // scores the same
        auto try_hop = [&](size_t f, ChainScore bound) {
            const size_t i = fwd_anchors[f].pos;
            if (dp_table[i].chain_score <= ScoreModel::ninf_s)
                return;

            Hop hop;
            update(i, j, &hop);
            if (!hop.valid)
                return;

            assert(hop.score <= bound || dp_table[i].it->rend > next.rbegin || dp_table[i].it->qend > next.qbegin);
            std::ignore = bound;

            if (hop.score > dp_table[j].chain_score
                    || (hop.score == dp_table[j].chain_score && dp_table[j].last != nidx && i > dp_table[j].last
                            && dp_table[j].inv.empty())) {
                dp_table[j].chain_score = hop.score;
                dp_table[j].last = i;
                dp_table[j].inv.clear();
            }
        };

        const ChainScore no_bound = std::numeric_limits<ChainScore>::max();

        // the anchors that overlap j in the target. They are right before it in the table
        const size_t f_overlap = std::partition_point(fwd_anchors.begin(), fwd_anchors.begin() + f_j,
                                                      [&](const FwdAnchor &anchor) {
                                                          return dp_table[anchor.pos].it->rend <= next.rbegin;
                                                      }) - fwd_anchors.begin();
        for (size_t f = f_overlap; f < f_j; ++f) {
            try_hop(f, no_bound);
        }

        // the anchors that overlap j in the query. The ones before them in the order
        // of their query ends are the ones that end before j in the query
        const auto qend_overlap = std::upper_bound(fwd_by_qend.begin(), fwd_by_qend.end(),
                                                   std::make_pair(next.qbegin, std::numeric_limits<size_t>::max()));
        for (auto it = qend_overlap; it != fwd_by_qend.end() && it->first < next.qend; ++it) {
            if (it->second < f_overlap)
                try_hop(it->second, no_bound);
        }

        // the anchors on the diagonal of j, the ones above it and the ones below it
        const ChainScore tail = to.score + bound_slack;
        const ChainScore bound_t = to.base_t_begin + gap_slope * to.diag + tail;
        const ChainScore bound_q = to.base_q_begin - gap_slope * to.diag - gap_open + tail;
        auto try_leaf = [&](size_t leaf, ChainScore max_score) {
            if (max_score <= dp_table[j].chain_score)
                return false;

            if (fwd_by_diag[leaf] < f_overlap)
                try_hop(fwd_by_diag[leaf], max_score);

            return true;
        };

        auto try_best = [&](size_t begin, size_t end, ChainScore bound) {
            tree_t.for_each_best(begin, end, thread_ranges[0], [&](size_t leaf, ChainScore value) {
                return try_leaf(leaf, value + bound);
            });
        };

        try_best(to.diag_begin, to.diag_end, bound_t);
        try_best(to.diag_end, fwd_anchors.size(), bound_t - gap_open);
        tree_q.for_each_best(qend_overlap - fwd_by_qend.begin(), to.diag_begin, thread_ranges[0],
                             [&](size_t leaf, ChainScore value) {
            assert(fwd_by_diag[leaf] < f_overlap);
            return try_leaf(leaf, value + bound_q);
        });
    };

    // the score of the forward anchor at the position j of the table is final, so the
    // forward anchors after it can look it up
    auto add_to_trees = [&](size_t j) {
        const FwdAnchor &anchor = fwd_anchors[j - num_inv[j]];
        const ChainScore score = dp_table[j].chain_score;
        if (score > ScoreModel::ninf_s) {
            tree_t.set(anchor.diag_leaf, score - anchor.base_t_end + anchor.window_t - gap_slope * anchor.diag);
            tree_q.set(anchor.qend_rank, anchor.diag_leaf,
                       score - anchor.base_q_end + anchor.window_q + gap_slope * anchor.diag);
        }
    };

    // what was found for one forward anchor that the anchor j is tried after
    struct Candidate {
        bool improved = false;
        ChainScore score = ScoreModel::ninf_s;
        std::vector<size_t> inv;
    };

    // The forward anchor at the position j of the table is tried after the forward
    // anchors before it, the nearest ones first, a block of them at a time. The scores of
    // all of them are final. Once no anchor that is left can get j above the score that
    // it has, the rest are skipped. With the trees, the best hop from one of them is
    // looked up first, and they are only gone through for the inversions between them
    // and j
    const size_t block_size = 64;
    std::vector<PairTable> tables(num_threads);
    std::vector<Candidate> candidates(block_size);
    auto chain_to = [&](size_t j, bool with_inversions) {
        const size_t f_j = j - num_inv[j];
        const size_t hi = num_inv[j];
        const ChainScore next_bound = fwd_anchors[f_j].bound;

        // The forward anchor that j comes after in its best chain without inversions, if
        // these chains have been found. The hop from it is tried first. It scores as much
        // above the min_score of j as that anchor does above its own. A hop from any other
        // forward anchor scores at most as much above it as that one does above its own,
        // since without inversions it is not better. So a hop from another anchor is
        // only tried if that anchor has gained more, by more than rounding
        const size_t first = !use_trees && fwd_anchors[f_j].min_score > ScoreModel::ninf_s
                                ? fwd_anchors[f_j].pred : npos;
        if (use_trees)
            try_forward_hops(j);

        if (first != npos) {
            Hop hop;
            update(fwd_anchors[first].pos, j, &hop);
            if (hop.valid && hop.score > dp_table[j].chain_score) {
                dp_table[j].chain_score = hop.score;
                dp_table[j].last = fwd_anchors[first].pos;
                dp_table[j].inv.clear();
            }
        }

        auto try_hops = [&](ChainScore gain) {
            return !use_trees && (first == npos || gain > fwd_anchors[first].gain + bound_slack);
        };

        for (size_t f_end = f_j; f_end > 0; ) {
            // what j has, and what it will have at least
            const ChainScore threshold = dp_table[j].chain_score;
            const ChainScore floor = std::max(threshold, get_min_score(f_j, fwd_anchors[f_j].pred));
            ChainScore rest_bound = ScoreModel::ninf_s;
            if (try_hops(fwd_anchors[f_end - 1].max_gain))
                rest_bound = get_hop_bound(fwd_anchors[f_end - 1].max_score, next_bound);

            if (with_inversions && hi)
                rest_bound = std::max(rest_bound, get_inv_bound(fwd_anchors[f_end - 1].max_score, next_bound, 0, hi));

            if (rest_bound <= floor)
                break;

            const size_t f_begin = f_end > block_size ? f_end - block_size : 0;

            #pragma omp parallel for num_threads(num_threads) schedule(dynamic, 4)
            for (size_t f = f_begin; f < f_end; ++f) {
                Candidate &candidate = candidates[f - f_begin];
                candidate.improved = false;
                candidate.score = threshold;
                candidate.inv.clear();

                const size_t i = fwd_anchors[f].pos;
                const ChainScore prev_score = dp_table[i].chain_score;
                if (prev_score <= ScoreModel::ninf_s)
                    continue;

                if (f != first && try_hops(fwd_anchors[f].gain) && get_hop_bound(prev_score, next_bound) > floor) {
                    Hop hop;
                    update(i, j, &hop);
                    assert(!hop.valid || hop.score <= get_hop_bound(prev_score, next_bound));
                    if (hop.valid && hop.score > candidate.score) {
                        candidate.improved = true;
                        candidate.score = hop.score;
                    }
                }

                // an inversion between i and j
                const size_t lo = num_inv[i + 1];
                if (with_inversions && hi > lo
                        && get_inv_bound(prev_score, next_bound, lo, hi) > std::max(candidate.score, floor)) {
                    BestInv best(candidate.score, {});
                    chain_between(i, j, tables[omp_get_thread_num()], best);
                    if (!best.second.empty()) {
                        assert(best.first <= get_inv_bound(prev_score, next_bound, lo, hi));
                        candidate.improved = true;
                        candidate.score = best.first;
                        candidate.inv = std::move(best.second);
                    }
                }
            }

            // of the ones with the best score, the nearest one is kept
            for (size_t f = f_end; f-- > f_begin; ) {
                Candidate &candidate = candidates[f - f_begin];
                if (candidate.improved && candidate.score > dp_table[j].chain_score) {
                    dp_table[j].chain_score = candidate.score;
                    dp_table[j].last = fwd_anchors[f].pos;
                    dp_table[j].inv = std::move(candidate.inv);
                }
            }

            f_end = f_begin;
        }

        if (use_trees)
            add_to_trees(j);

        set_final(j);
    };

    // The best chains without inversions, for min_score. Then everything starts over,
    // other than for the forward anchors before the first inverted one. No chain up to
    // one of these can have an inversion, so what was found for them is final
    const bool chained_without_inv = chain_inversions && !inv_anchors.empty();
    if (chained_without_inv) {
        if (show_progress)
            std::cerr << "Initial chaining without inversions" << std::endl;

        std::vector<ChainScore> init_scores(fwd_anchors.size());
        for (size_t f = 0; f < fwd_anchors.size(); ++f) {
            init_scores[f] = dp_table[fwd_anchors[f].pos].chain_score;
        }

        {
            ProgressBar progress_bar(fwd_anchors.size() * (fwd_anchors.size() - 1) / 2, "Chaining without inversions", std::cerr, !show_progress);
            for (size_t fwd_i = 0; fwd_i < fwd_anchors.size(); ++fwd_i) {
                chain_to(fwd_anchors[fwd_i].pos, false);
                progress_bar += fwd_i;
            }
        }

        ChainScore floor = std::numeric_limits<ChainScore>::max();
        for (size_t f = fwd_anchors.size(); f-- > 0; ) {
            fwd_anchors[f].min_score = dp_table[fwd_anchors[f].pos].chain_score;
            floor = std::min(floor, fwd_anchors[f].min_score - fwd_anchors[f].bound);
            fwd_anchors[f].min_next_floor = floor;

            const size_t last = dp_table[fwd_anchors[f].pos].last;
            fwd_anchors[f].pred = last != npos ? last - num_inv[last] : npos;

            if (num_inv[fwd_anchors[f].pos]) {
                dp_table[fwd_anchors[f].pos].chain_score = init_scores[f];
                dp_table[fwd_anchors[f].pos].last = npos;
                dp_table[fwd_anchors[f].pos].inv.clear();
                fwd_anchors[f].max_score = ScoreModel::ninf_s;
            }
        }

        // the trees start over too, with the forward anchors that keep their scores
        if (use_trees) {
            tree_t = MaxTree<ChainScore>(fwd_anchors.size());
            tree_q = MaxTree2D<ChainScore>(leaf_of_qend_rank);
            for (const FwdAnchor &anchor : fwd_anchors) {
                if (!num_inv[anchor.pos])
                    add_to_trees(anchor.pos);
            }
        }
    }

    // All anchors that an anchor can come after are before it in the table. So when it
    // is the turn of a forward anchor, the scores of all forward anchors that it can
    // come after are final, and so is everything that the inversions opened before it
    // gave it, and when it is the turn of an inverted anchor, the scores of all forward
    // anchors that an inversion that it opens can come after are final
    ProgressBar progress_bar(size * (size - 1) / 2, "Chaining", std::cerr, !show_progress);
    for (size_t i = 0; i < size; ++i) {
        progress_bar += size - (i + 1);
        if (!is_inv(i)) {
            // without an inverted anchor before it, it has its score already
            if (!chained_without_inv || num_inv[i])
                chain_to(i, chain_inversions);
        } else if (chain_inversions) {
            chain_from_start(i);
        }
    }

    // backtrack
    ChainScore best_score = dp_table.back().chain_score;

    std::vector<Ranges> ret_val;
    assert(best_score >= ScoreModel::ninf_s);

    if (best_score > ScoreModel::ninf_s) {
        for (size_t i = size - 1; i != npos; i = dp_table[i].last) {
            assert(!is_inv(i));
            ret_val.emplace_back(*dp_table[i].it);
            for (size_t i_inv : dp_table[i].inv) {
                ret_val.emplace_back(*dp_table[i_inv].it);
            }

            #ifndef NDEBUG
            // score the hop to this anchor again. This has to give the score that is in
            // the table for it
            const size_t last = dp_table[i].last;
            const std::vector<size_t> &inv = dp_table[i].inv;
            if (last == npos)
                continue;

            Hop hop;
            if (inv.empty()) {
                update(last, i, &hop);
            } else {
                hop.start = inv.back();
                hop.prev = last;
                hop.unclosed = dp_table[last].chain_score
                                + get_inv_score.operator()<true>(dp_table[hop.start].it->qbegin,
                                                                 dp_table[hop.start].it->qend);
                for (size_t k = inv.size() - 1; k > 0; --k) {
                    ChainScore hop_score = get_inv_hop_score(*dp_table[inv[k]].it, *dp_table[inv[k - 1]].it);
                    assert(hop_score > ScoreModel::ninf_s);
                    hop.unclosed += hop_score;
                }

                if (inv.size() > 1) {
                    hop.start_succ = inv[inv.size() - 2];
                    hop.end_pred = inv[1];
                }

                update(inv.front(), i, &hop);
            }

            // the scores are added up in another order here, so they are only the same
            // up to rounding
            assert(hop.valid);
            assert(std::abs(hop.score - dp_table[i].chain_score)
                    <= 1e-6L * std::max({ 1.0L, std::abs(hop.score), std::abs(dp_table[i].chain_score) }));
            #endif
        }
    }

    assert(ranges.size() > 2);
    ranges.erase(ranges.end() - 2, ranges.end());

    if (std::all_of(ret_val.begin(), ret_val.end(), [](const auto& a) { return a.size() == 0; }))
        return {};

    assert(ret_val.size() > 2);

    std::reverse(ret_val.begin(), ret_val.end());

    return std::make_pair(std::move(ret_val), best_score);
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
