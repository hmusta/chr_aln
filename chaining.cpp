#include "chaining.hpp"

#include "repeat_aligner.hpp"

#include <map>

struct Mass {
    long double pmf;
    long double cmf;
    long double sf;
};

ScoreModel ChainScoreModel::get_connection_score_model(long double e_s,
                                                       long double e_i,
                                                       long double e,
                                                       size_t long_indel_cutoff) const {
    long double s_odds = e_s / (1.0L - e_s);

    long double e_s_p = get_sub_rate_est();
    long double sp_odds = e_s_p / (1.0L - e_s_p);

    long double rho = sp_odds / s_odds;

    long double e_i_p = rho * e_i / (1.0L + (rho - 1.0L) * e_i);
    long double e_p = rho * e / (1.0L + (rho - 1.0L) * e);

    std::cerr << "e_s: " << e_s << "\te_i: " << e_i << "\te: " << e << "\tL: " << long_indel_cutoff << "\t->\t"
              << "e_s': " << e_s_p << "\te_i': " << e_i_p << "\te': " << e_p
              << std::endl;

    return ScoreModel(e_s_p, e_i_p, e_p, long_indel_cutoff);
}

std::pair<std::vector<double>, double> generate_mismatch_scores(const ScoreModel &score_model, size_t min_len) {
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

    // long double l2_1mpi = m - lsub_rate_c / M_LN2;

    std::cerr << "log(o(s)): " << ls_odds
              << "\tlsub_rate: " << lsub_rate << " lsub_rate_c: " << lsub_rate_c
              << "\tsub_rate: " << std::exp(lsub_rate)
              << std::endl;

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
    std::cerr << "x_star: " << xstar << " log(x_star): " << lxstar << std::endl;

    // long double lxstar_c = log1mexp(lxstar);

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

    std::cerr << "c: " << std::exp(lc) << " log(c): " << lc << std::endl;
    // double c2 = x + lalph_size_m1 + lalph_size + lxstar;
    // double c2 = x_approx + l2_1mpi + lxstar / M_LN2;
    // double c2 = l2_1mpi + lxstar / M_LN2;
    double c2 = (sub_rate_c - xstar) / ((1.0L - xstar) * min_len - xstar);
    assert(c2 >= 0.0L);
    std::cerr << "c2: " << c2 << std::endl;

    bool print = true;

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

        long double nmm_diff = nmismatches - est_mismatches[n - 1];
        long double diff_nmm = std::abs(nmm_diff - c2);

        long double total_diff = diff_sf + diff_nmm;

        if (print) {
            long double gap_len = n - k;
            std::cerr << "n: " << n << "\t n-k: " << gap_len
                        << "\test. nmismatches: " << est_mismatches[n]
                        << "\test. sub rate: " << (est_mismatches[n] + 1) / (n + 1)
                        << "\terr rate: " << std::exp(lsub_rate)
                        // << "\tpmf: " << pmf << "," << pmf_est
                        // << "\tcmf: " << cmf
                        // << "\tsf: " << sf << "," << sf_est
                        << "\t|delta(sf)|: " << diff_sf
                        << "\t|delta(nmm)|: " << diff_nmm
                        << "\ttot_diff: " << total_diff
                        // << "\t|tot p - 1|: " << p_diff
                        << "\tetol: " << 2 * etol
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
                    size_t mx_gap)
      : match_s(1),
        mismatch_s(0),
        m(score_model.M),
        x(score_model.X),
        max_gap(mx_gap),
        inv_ext_s(0),
        min_len(min_seed_len) {
    assert(score_model.model_type == ScoreModel::ModelType::GAP_LOG);

    std::tie(est_mismatches, c2) = generate_mismatch_scores(score_model, min_seed_len);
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

long double ChainScoreModel::get_mismatch_score_logodds(const SeqIndex &idx, std::string_view seq) const {
    if (seq.empty())
        return 0;

    size_t n = seq.size() + min_len - 1;
    size_t nest_idx = std::min(n, est_mismatches.size() - 1);
    long double est_nmm = est_mismatches[nest_idx] + c2 * (n - nest_idx) + 1.0L;
    assert(est_nmm <= seq.size());
    long double est_nm = static_cast<long double>(seq.size()) - est_nmm;

    return est_nmm * x + est_nm * m + idx.get_entropy(seq);
}

long double ChainScoreModel::get_match_score_logodds(const SeqIndex &idx, std::string_view seq) const {
    return m * seq.size() + idx.get_entropy(seq);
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

// The chain is found with chain_lookback() below, unless approx is set
static std::pair<std::vector<Ranges>, ChainScore>
chain_ranges_impl(const SeqIndex &target_idx,
                  const SeqIndex &query_idx,
                  const SeqIndex &query_rc_idx,
                  std::string_view target,
                  std::string_view query,
                  std::string_view query_rc,
                  std::vector<Ranges>& ranges,
                  const ChainScoreModel &chain_score_model,
                  bool chain_inversions,
                  size_t nthreads,
                  bool show_progress,
                  bool approx,
                  size_t inv_lookback) {
    std::ignore = query_rc_idx;
    if (ranges.empty())
        return std::make_pair(ranges, 0);

    #ifndef NDEBUG
    for (const auto &range : ranges) {
        range.assert_valid(false);
    }
    #endif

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
        dp_table.emplace_back(chain_score,
                              ScoreModel::ninf_s, // closed estimate after an extension
                              !it->qorientation ? ScoreModel::ninf_s : chain_score, // inverse chain score
                              ScoreModel::ninf_s, // inverse chain score after an extension
                              it);
    }
    assert(dp_table.size() == ranges.size());

    std::sort(dp_table.begin(), dp_table.end());

    // The bases that the inverted anchor b adds to an inversion after the inverted
    // anchor a in it
    auto get_inv_overlap = [](const Ranges &a, const Ranges &b) -> SOffset {
        return std::min(b.rend - std::max(b.rbegin, a.rend),
                        std::min(a.qbegin, b.qend) - b.qbegin);
    };

    // What the closed estimate of an inversion that was extended to the anchor b has
    // on top of the unclosed score: b is trimmed by end_trim at its end, and the anchor
    // start that opened the inversion and the gap before it are scored
    auto get_close_adj = [&](const Ranges &b, const Ranges &start, SOffset overlap, SOffset end_trim,
                             SOffset t_begin, SOffset t_gap, SOffset q_begin, SOffset q_gap,
                             SOffset start_overlap) -> ChainScore {
        SOffset t_end = t_begin + t_gap + start_overlap;
        SOffset q_end = q_begin + q_gap + start_overlap;

        return get_overlap_score(b, overlap - end_trim, b.rend - end_trim)
                - get_overlap_score(b, overlap, b.rend)
                + get_overlap_score(start, start_overlap, t_end)
                + get_gap_score(t_begin, t_end, q_begin, q_end, start_overlap)
                + get_mismatch_score(t_begin, t_end - start_overlap, t_end, q_begin, q_end, start_overlap);
    };

    // The unclosed score of the extension of the anchor i with the best closed estimate.
    // It is not stored, but that estimate only differs from it by the terms above
    auto get_ext_unclosed = [&](size_t i) -> ChainScore {
        const auto &elem = dp_table[i];
        if (elem.last_ext == ChainTableElem::npos)
            return ScoreModel::ninf_s;

        size_t i_prev = dp_table[elem.prev_ext].it - ranges.begin();
        size_t i_start = dp_table[elem.start_ext].it - ranges.begin();
        size_t i_end = elem.it - ranges.begin();

        auto [ql, query_w, query_rc_w, target_w, mum_length, q_begin, t_begin, start_overlap]
            = extract_gap_seqs_switch<false>(target, query, query_rc,
                                             ranges, i_prev, i_start, i_end);

        SOffset end_trim = std::max<SOffset>(q_begin + query_w.size() - elem.it->qbegin, 0);

        return elem.chain_score_ext
                - get_close_adj(*elem.it, ranges[i_start],
                                get_inv_overlap(*dp_table[elem.last_ext].it, *elem.it), end_trim,
                                t_begin, target_w.size(), q_begin, query_w.size(), start_overlap);
    };

    // To check a hop of the chain from i to j when backtracking, its scores are computed
    // again here without changing the table. If i is in an inversion, start, prev,
    // unclosed and ext_inv say what the state of i is at that point of the chain
    struct Hop {
        size_t start = ChainTableElem::npos;
        size_t prev = ChainTableElem::npos;
        ChainScore unclosed = 0;
        bool ext_inv = false;

        // for a hop that closes an inversion of more than one anchor, the anchor after
        // start and the anchor before i in that inversion. If these are not given, they
        // are found by following ext_inv through the table
        size_t start_succ = ChainTableElem::npos;
        size_t end_pred = ChainTableElem::npos;

        // whether j can follow i at all, the score of the chain up to j (the unclosed one
        // if j extends an inversion), and the closed estimate if j extends an inversion
        bool valid = false;
        ChainScore score = 0;
        ChainScore score_close = 0;
    };

    // unclosed_ext_a is get_ext_unclosed(i). If hop is given, then only its scores are
    // computed
    auto update = [&](size_t i, size_t j, ChainScore unclosed_ext_a, Hop *hop = nullptr) -> uint8_t {
        dp_table[i].assert_valid();
        const auto& [chain_score_a, chain_score_ext_a, chain_score_inv_a, chain_score_inv_ext_a, it_a, last_a, last_inv_a,
                     last_ext_a, start_ext_a, prev_ext_a, last_inv_ext_a, start_inv_a, prev_inv_a,
                     last_op_a, last_op_inv_a,
                     last_from_inv_a, last_ext_from_inv_a, last_inv_ext_from_inv_a] = dp_table[i];

        it_a->assert_valid();
        const auto& [rbegin_a, rend_a, rorientation_a, qbegin_a, qend_a, qorientation_a,
                     left_trim_a, right_trim_a, entropy_a] = *it_a;

        SOffset mum_length_a = it_a->size();

        dp_table[j].assert_valid();
        auto& [chain_score_b, chain_score_ext_b, chain_score_inv_b, chain_score_inv_ext_b, it_b, last_b, last_inv_b,
               last_ext_b, start_ext_b, prev_ext_b, last_inv_ext_b, start_inv_b, prev_inv_b,
               last_op_b, last_op_inv_b,
               last_from_inv_b, last_ext_from_inv_b, last_inv_ext_from_inv_b] = dp_table[j];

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
            if (hop) {
                hop->valid = true;
                hop->score = chain_score;
                return 0;
            }

            uint8_t updated = 1;

            // the best closed score, which is an estimate if b opens an inversion, and
            // the best unclosed score are kept independently, each with the anchor
            // that it is from
            if (chain_score > chain_score_b) {
                // std::cerr << (qorientation_b ? "FTOI\t" : "FTOF\t") << chain_score_a << " -> " << chain_score << "\t" << *it_a << "\t" << *it_b << "\n";
                chain_score_b = chain_score;
                last_b = i;
                last_op_b = qorientation_b ? LastOp::INVERTED : LastOp::MATCH;
                updated = 2;
            // } else {
            //     std::cerr << "FTOfail\t" << chain_score_a << " -> " << chain_score << " <= " << chain_score_b << "\t" << *it_a << "\t" << *it_b << "\n";
            }

            if (qorientation_b && base_chain_score > chain_score_inv_b) {
                chain_score_inv_b = base_chain_score;
                last_inv_b = i;
                last_op_inv_b = LastOp::MATCH;
                updated = 2;
            }

            return updated;
        }

        assert(chain_inversions);
        assert(mum_length_a > 0);

        // a is in an inversion that start_a opened after the forward anchor prev_a, and
        // unclosed_a is the score of the chain up to a before that inversion is closed.
        // If a extended the inversion, ext_inv_a tells which of its two extensions this is
        auto update_inv = [&](size_t start_a, size_t prev_a, ChainScore unclosed_a, bool ext_inv_a) -> uint8_t {
            assert(start_a < dp_table.size());
            assert(prev_a < dp_table.size());

            if (qorientation_b) { // inversion to the next inversion
                assert(mum_length_b > 0);

                // must advance query, so we need qbegin_b < qbegin_a and qend_b < qend_a
                if (qbegin_b >= qbegin_a || qend_b >= qend_a)
                    return 0;

                auto prev_it = dp_table[prev_a].it;
                assert(!prev_it->qorientation);
                SOffset prev_qend = prev_it->qend;

                size_t i_prev = prev_it - ranges.begin();
                size_t i_start = dp_table[start_a].it - ranges.begin();
                size_t i_end = dp_table[j].it - ranges.begin();

                assert(!ranges[i_prev].qorientation);
                assert(ranges[i_start].qorientation);
                assert(ranges[i_end].qorientation);

                assert(prev_it->rbegin <= ranges[i_start].rbegin);
                assert(prev_it->size() == 0 || prev_it->rbegin < ranges[i_start].rbegin);
                assert(prev_it->rend < ranges[i_start].rend);
                assert(prev_it->qbegin <= ranges[i_start].qbegin);
                assert(prev_it->size() == 0 || prev_it->qbegin < ranges[i_start].qbegin);
                assert(prev_qend < ranges[i_start].qend);

                // the last forward anchor may touch or overlap the inversion, as long as
                // something is left of b once it is trimmed. If the query of that anchor
                // reaches a, then nothing can be, since the query of b has to end before a
                if (prev_qend >= qbegin_a)
                    return 0;

                auto [ql_1, query_w_1, query_rc_w_1, target_w_1, mum_length_1, q_begin, t_begin, eml_1]
                    = extract_gap_seqs_switch<false>(target, query, query_rc,
                                                     ranges, i_prev, i_start, i_end);
                assert(query_rc_w_1.empty());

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

                Offset start_target_trim = std::max<SOffset>(t_begin + target_w_1.size() - ranges[i_start].rbegin, 0);
                Offset start_query_trim = 0; // unknown at this point
                Offset start_prefix_trim = std::max(start_target_trim, start_query_trim);

                Offset end_query_trim = std::max<SOffset>(q_begin + query_w_1.size() - ranges[i_end].qbegin, 0);
                Offset end_target_trim = 0; // unknown at this point;
                Offset end_suffix_trim = std::max(end_query_trim, end_target_trim);

                if (i_start != i_end) {
                    if (start_prefix_trim >= ranges[i_start].size())
                        return 0;

                    if (end_suffix_trim >= ranges[i_end].size())
                        return 0;

                    // these next ones ensure that both begin and end coordinates advance after trimming
                    if (dp_table[i].it - ranges.begin() == static_cast<SOffset>(i_start) && ranges[i_start].rbegin + static_cast<SOffset>(start_prefix_trim) >= ranges[i_end].rbegin)
                        return 0;

                    if (dp_table[i].it - ranges.begin() == static_cast<SOffset>(i_start) && ranges[i_start].qend - static_cast<SOffset>(start_prefix_trim) <= ranges[i_end].qend)
                        return 0;

                    assert(ranges[dp_table[j].it - ranges.begin()].qbegin < ranges[dp_table[i].it - ranges.begin()].qbegin);
                    if (ranges[dp_table[j].it - ranges.begin()].qbegin + static_cast<SOffset>(end_suffix_trim) >= ranges[dp_table[i].it - ranges.begin()].qbegin)
                        return 0;
                } else {
                    if (start_prefix_trim + end_suffix_trim >= ranges[i_start].size())
                        return 0;
                }

                SOffset overlap = get_inv_overlap(*it_a, *it_b);
                assert(overlap >= 0);
                assert(mum_length_b == 0 || overlap > 0);

                // if the inversion closes at b, compute_invs() trims end_suffix_trim bases
                // off the end of it
                SOffset overlap_trim = overlap - static_cast<SOffset>(end_suffix_trim);

                // b is only trimmed when its query reaches the last forward anchor, and
                // then no further anchor can extend the inversion, so it has to close at b
                if (overlap_trim <= 0)
                    return 0;

                // the query between b and a starts after the part of b that is left
                ChainScore gap_score = get_gap_score(rend_a, rend_b, qbegin_b, qbegin_a, overlap)
                                        + get_mismatch_score(rend_a, rbegin_b, rend_b, qbegin_b + overlap, qbegin_a + overlap, overlap);

                // b is scored untrimmed here, since a further anchor may extend the inversion
                ChainScore chain_score = unclosed_a
                        + gap_score
                        + get_inv_score.operator()<false>(qbegin_b, qbegin_a)
                        + get_overlap_score(*it_b, overlap, rend_b);

                // the estimate if the inversion is closed after b instead
                ChainScore chain_score_close = chain_score
                        + get_close_adj(*it_b, ranges[i_start], overlap, end_suffix_trim,
                                        t_begin, target_w_1.size(), q_begin, query_w_1.size(), eml_1);

                if (hop) {
                    hop->valid = true;
                    hop->score = chain_score;
                    hop->score_close = chain_score_close;
                    return 0;
                }

                uint8_t updated = 1;

                // the extension with the best closed estimate and the one with the best
                // unclosed score are kept independently
                if (chain_score_close > chain_score_ext_b) {
                    chain_score_ext_b = chain_score_close;
                    last_ext_b = i;
                    start_ext_b = start_a;
                    prev_ext_b = prev_a;
                    last_ext_from_inv_b = ext_inv_a;

                    // chain_score is the best closed estimate overall, but last stays
                    // a forward anchor that the inversion can be opened after
                    if (chain_score_close > chain_score_b)
                        chain_score_b = chain_score_close;

                    updated = 2;
                }

                if (chain_score > chain_score_inv_ext_b) {
                    chain_score_inv_ext_b = chain_score;
                    last_inv_ext_b = i;
                    start_inv_b = start_a;
                    prev_inv_b = prev_a;
                    last_inv_ext_from_inv_b = ext_inv_a;
                    updated = 2;
                }

                return updated;
            } else { // inversion to forward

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
                    size_t i_start_succ = i_end;
                    if (hop && hop->start_succ != ChainTableElem::npos) {
                        assert(hop->end_pred != ChainTableElem::npos);
                        i_start_succ = dp_table[hop->start_succ].it - ranges.begin();
                        i_end_pred = dp_table[hop->end_pred].it - ranges.begin();
                    } else {
                        // compute a backtrace to get the indices from i_start to i_end
                        std::vector<size_t> bt;
                        size_t dp_i_cur = i;
                        bool cur_inv = ext_inv_a;
                        size_t i_cur = dp_table[dp_i_cur].it - ranges.begin();
                        assert(i_cur == i_end);
                        while (i_cur != i_start) {
                            const auto &cur = dp_table[dp_i_cur];
                            dp_i_cur = cur_inv ? cur.last_inv_ext : cur.last_ext;
                            cur_inv = cur_inv ? cur.last_inv_ext_from_inv : cur.last_ext_from_inv;
                            assert(dp_i_cur < dp_table.size());

                            i_cur = dp_table[dp_i_cur].it - ranges.begin();
                            assert(i_cur < ranges.size());

                            if (i_cur != i_start)
                                bt.emplace_back(i_cur);
                        }

                        if (!bt.empty()) {
                            i_start_succ = bt.back();
                            i_end_pred = bt.front();
                        }
                    }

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

                if (hop) {
                    hop->valid = true;
                    hop->score = chain_score;
                    return 0;
                }

                if (chain_score > chain_score_b) {
                    // std::cerr << "ITOF\t" << chain_score_a << " -> " << chain_score << "\t" << *it_a << "\t" << *it_b << "\n";
                    chain_score_b = chain_score;
                    last_b = i;

                    // keep track of which state of a the inversion was closed from,
                    // and of the forward anchor before the inversion
                    last_op_b = start_a == i ? LastOp::MATCH : LastOp::INVERTED;
                    last_from_inv_b = ext_inv_a;
                    last_inv_b = prev_a;
                    last_op_inv_b = LastOp::MATCH;
                    return 2;
                // } else {
                //     std::cerr << "ITOFfail\t" << chain_score_a << " -> " << chain_score << " <= " << chain_score_b << "\t" << *it_a << "\t" << *it_b << "\n";
                }

                return 1;
            }

            return 0;
        };

        if (hop)
            return update_inv(hop->start, hop->prev, hop->unclosed, hop->ext_inv);

        uint8_t updated = 0;

        // a opened the inversion after the forward anchor with the best unclosed score
        if (last_inv_a != ChainTableElem::npos)
            updated = std::max(updated, update_inv(i, last_inv_a, chain_score_inv_a, false));

        // a opened the inversion after the forward anchor with the best closed estimate.
        // The unclosed score is not stored for this one, but it only depends on that anchor
        if (last_a != ChainTableElem::npos && last_a != last_inv_a) {
            assert(!dp_table[last_a].it->qorientation);
            ChainScore unclosed_a = dp_table[last_a].chain_score
                                        + get_inv_score.operator()<true>(qbegin_a, qend_a);
            updated = std::max(updated, update_inv(i, last_a, unclosed_a, false));
        }

        // a extended an inversion, and this is its extension with the best unclosed score
        if (last_inv_ext_a != ChainTableElem::npos)
            updated = std::max(updated, update_inv(start_inv_a, prev_inv_a, chain_score_inv_ext_a, true));

        // its extension with the best closed estimate, if that is a different one
        if (last_ext_a != ChainTableElem::npos
                && (last_ext_a != last_inv_ext_a || start_ext_a != start_inv_a || prev_ext_a != prev_inv_a
                        || last_ext_from_inv_a != last_inv_ext_from_inv_a)) {
            updated = std::max(updated, update_inv(start_ext_a, prev_ext_a, unclosed_ext_a, false));
        }

        return updated;
    };

    // Removes the endpoints from ranges again and puts the chain, which was collected
    // from its last anchor to its first, in order
    auto finish = [&ranges](std::vector<Ranges> &&chain, ChainScore score) {
        assert(ranges.size() > 2);
        ranges.erase(ranges.end() - 2, ranges.end());

        if (std::all_of(chain.begin(), chain.end(), [](const auto& a) { return a.size() == 0; }))
            return std::pair<std::vector<Ranges>, ChainScore>{};

        assert(chain.size() > 2);

        std::reverse(chain.begin(), chain.end());

        return std::make_pair(std::move(chain), score);
    };

    // What an inversion scores when it is closed depends on the forward anchor prev
    // before it, on its first two anchors start and start_succ, on its last two anchors
    // and on the forward anchor after it, so no way to get to an anchor in an inversion
    // can be dropped before that last anchor is known without risking the best chain.
    // Here each anchor in an inversion keeps all of them, one for every prev, start and
    // start_succ that it can be reached with, and the inversion is extended and closed
    // from each. Every hop is scored by update().
    //
    // inv_lookback limits this. An anchor in an inversion then only keeps these for the
    // (prev, start) pairs of which prev, and so also start, is among the inv_lookback
    // anchors before it in the table. Of all others, it keeps the one with the best
    // unclosed score, which is used if nothing that it keeps for those pairs is better.
    // With the number of anchors, this is all pairs. Without it, an anchor would keep
    // something for every forward anchor before it, which is too much to store
    auto chain_lookback = [&](size_t inv_lookback) {
        const size_t npos = ChainTableElem::npos;
        const size_t size = dp_table.size();
        const size_t num_threads = std::max<size_t>(nthreads, 1);
        auto is_inv = [&](size_t i) { return dp_table[i].it->qorientation; };

        // The best chain up to each forward anchor has its score in the chain_score of
        // that anchor, and this has what is before the anchor in that chain: the
        // anchors of an inversion from its last one to its first one, if there is an
        // inversion right before it, and then the forward anchor last
        struct Pred {
            size_t last = npos;
            std::vector<size_t> inv;
        };
        std::vector<Pred> preds(size);

        // A way to get to an anchor in an inversion, for one prev, start and start_succ.
        // froms has the anchors of the inversion that this anchor can be extended from,
        // each with the unclosed score that this gives, and last is the one with the
        // best unclosed score. Extending the inversion further only depends on that
        // best score, but closing it also depends on the anchor before, so all are kept.
        // For start itself, start_succ and the anchor before are npos
        struct State {
            std::vector<std::pair<size_t, ChainScore>> froms;
            ChainScore unclosed = ScoreModel::ninf_s;
            size_t last = npos;
        };

        // prev, start, start_succ. An anchor has these for the pairs that it looks back at
        using Key = std::tuple<size_t, size_t, size_t>;
        std::vector<std::map<Key, State>> states(size);

        // the best way to get to an anchor with any other pair, and the anchor of the
        // inversion that it is extended from there
        struct Far {
            Key key;
            size_t from = npos;
            ChainScore unclosed = ScoreModel::ninf_s;
        };
        std::vector<Far> far(size);

        // j can be reached from the anchor from of the same inversion with this score.
        // Only what is kept for j changes here
        auto add_state = [&](size_t j, const Key &key, size_t from, ChainScore unclosed) {
            assert(std::get<0>(key) < j);
            if (j - std::get<0>(key) <= inv_lookback) {
                State &state = states[j][key];
                state.froms.emplace_back(from, unclosed);
                if (unclosed > state.unclosed) {
                    state.unclosed = unclosed;
                    state.last = from;
                }
            } else if (unclosed > far[j].unclosed) {
                far[j] = Far { key, from, unclosed };
            }
        };

        // the anchor that i was extended from with this key, in the state that was kept
        auto get_last = [&](size_t i, const Key &key) {
            auto find = states[i].find(key);
            if (find != states[i].end())
                return find->second.last;

            assert(far[i].key == key);
            return far[i].from;
        };

        ProgressBar progress_bar(size * (size - 1) / 2, "Chaining", std::cerr, !show_progress);

        // All anchors that i can be reached from are before it in the table, so its
        // score, or its states, are final when it is its turn here. A hop from i to j
        // only changes what is kept for j, so the hops from i can be done in parallel
        for (size_t i = 0; i < size; ++i) {
            progress_bar += size - (i + 1);

            if (!is_inv(i)) {
                if (dp_table[i].chain_score <= ScoreModel::ninf_s)
                    continue;

                #pragma omp parallel for num_threads(num_threads)
                for (size_t j = i + 1; j < size; ++j) {
                    Hop hop;
                    update(i, j, ScoreModel::ninf_s, &hop);
                    if (!hop.valid)
                        continue;

                    if (!is_inv(j)) {
                        if (hop.score > dp_table[j].chain_score) {
                            dp_table[j].chain_score = hop.score;
                            preds[j].last = i;
                            preds[j].inv.clear();
                        }

                        continue;
                    }

                    // j opens an inversion after i
                    add_state(j, Key(i, j, npos), npos,
                              dp_table[i].chain_score
                                + get_inv_score.operator()<true>(dp_table[j].it->qbegin,
                                                                 dp_table[j].it->qend));
                }

                continue;
            }

            // everything for the pairs that i looks back at, and the best one of the
            // others if it is better than all of these
            std::vector<std::pair<const Key*, const State*>> kept;
            ChainScore best_unclosed = ScoreModel::ninf_s;
            for (const auto &[key, state] : states[i]) {
                assert(std::get<0>(key) < std::get<1>(key) && std::get<1>(key) <= i);
                kept.emplace_back(&key, &state);
                best_unclosed = std::max(best_unclosed, state.unclosed);
            }

            State far_state;
            if (far[i].unclosed > best_unclosed) {
                far_state.froms.emplace_back(far[i].from, far[i].unclosed);
                far_state.unclosed = far[i].unclosed;
                far_state.last = far[i].from;
                kept.emplace_back(&far[i].key, &far_state);
            }

            if (kept.empty())
                continue;

            #pragma omp parallel for num_threads(num_threads)
            for (size_t j = i + 1; j < size; ++j) {
                for (const auto &[key_ptr, state_ptr] : kept) {
                    const Key &key = *key_ptr;
                    const State &state = *state_ptr;
                    const auto &[prev, start, start_succ] = key;

                    if (is_inv(j)) {
                        // extend the inversion
                        Hop hop;
                        hop.start = start;
                        hop.prev = prev;
                        hop.unclosed = state.unclosed;
                        update(i, j, ScoreModel::ninf_s, &hop);
                        if (!hop.valid)
                            continue;

                        add_state(j, Key(prev, start, i == start ? j : start_succ), i, hop.score);
                        continue;
                    }

                    // close the inversion after i, for each anchor that can be before i in it
                    for (const auto &[from, unclosed] : state.froms) {
                        Hop hop;
                        hop.start = start;
                        hop.prev = prev;
                        hop.unclosed = unclosed;
                        hop.start_succ = start_succ;
                        hop.end_pred = from;
                        update(i, j, ScoreModel::ninf_s, &hop);
                        if (!hop.valid || hop.score <= dp_table[j].chain_score)
                            continue;

                        dp_table[j].chain_score = hop.score;
                        preds[j].last = prev;

                        auto &inv = preds[j].inv;
                        inv.assign(1, i);
                        if (i != start) {
                            // the anchors between start and i are all reached with the
                            // same prev, start and start_succ
                            for (size_t k = from; k != start; k = get_last(k, key)) {
                                inv.emplace_back(k);
                            }

                            inv.emplace_back(start);
                        }
                    }
                }
            }

            // only the anchors that i was extended from with the best scores are needed
            // from here on, to go back along an inversion
            for (auto &[key, state] : states[i]) {
                std::vector<std::pair<size_t, ChainScore>>().swap(state.froms);
            }
        }

        std::vector<Ranges> chain;
        ChainScore score = dp_table.back().chain_score;
        if (score > ScoreModel::ninf_s) {
            for (size_t i = size - 1; i != npos; i = preds[i].last) {
                chain.emplace_back(*dp_table[i].it);
                for (size_t i_inv : preds[i].inv) {
                    chain.emplace_back(*dp_table[i_inv].it);
                }

#ifndef NDEBUG
                // score the hops to this anchor again, along the anchors that are
                // reported. This has to give the score that the search found for it
                const auto &[last, inv] = preds[i];
                if (last == npos)
                    continue;

                Hop hop;
                if (inv.empty()) {
                    update(last, i, ScoreModel::ninf_s, &hop);
                } else {
                    hop.start = inv.back();
                    hop.prev = last;

                    Hop open_hop;
                    update(last, hop.start, ScoreModel::ninf_s, &open_hop);
                    assert(open_hop.valid);

                    hop.unclosed = dp_table[last].chain_score
                            + get_inv_score.operator()<true>(dp_table[hop.start].it->qbegin,
                                                             dp_table[hop.start].it->qend);
                    for (size_t k = inv.size() - 1; k > 0; --k) {
                        hop.valid = false;
                        update(inv[k], inv[k - 1], ScoreModel::ninf_s, &hop);
                        assert(hop.valid);
                        hop.unclosed = hop.score;
                    }

                    if (inv.size() > 1) {
                        hop.start_succ = inv[inv.size() - 2];
                        hop.end_pred = inv[1];
                    }

                    hop.valid = false;
                    update(inv.front(), i, ScoreModel::ninf_s, &hop);
                }

                assert(hop.valid);
                assert(std::abs(hop.score - dp_table[i].chain_score)
                        <= 1e-6L * std::max({ 1.0L, std::abs(hop.score), std::abs(dp_table[i].chain_score) }));
#endif
            }
        }

        return std::make_pair(std::move(chain), score);
    };

    if (!approx) {
        auto [chain, score] = chain_lookback(inv_lookback);
        return finish(std::move(chain), score);
    }

    ProgressBar progress_bar(dp_table.size() * (dp_table.size() - 1) / 2,
                             "Chaining", std::cerr, !show_progress);
    for (size_t i = 0; i < dp_table.size(); ++i) {
        ChainScore unclosed_ext = get_ext_unclosed(i);

        #pragma omp parallel for num_threads(nthreads)
        for (size_t j = i + 1; j < dp_table.size(); ++j) {
            update(i, j, unclosed_ext);
        }

        progress_bar += dp_table.size() - (i + 1);
    }

    // backtrack
    size_t i = dp_table.size() - 1;
    ChainScore best_score = dp_table[i].chain_score;

    std::vector<Ranges> ret_val;
    assert(best_score >= ScoreModel::ninf_s);

    if (best_score > ScoreModel::ninf_s) {
        assert(dp_table[i].last_op != LastOp::CLIPPED);

#ifndef NDEBUG
        // Every hop of the chain is scored again, starting from the scores of the hop
        // before it, and this has to give the scores that are in the table. Scores that
        // went through get_ext_unclosed() are only the same up to rounding
        auto scores_match = [](ChainScore a, ChainScore b) {
            return std::abs(a - b) <= 1e-6L * std::max({ 1.0L, std::abs(a), std::abs(b) });
        };
#endif

        // i is always a forward anchor here
        while (i < dp_table.size()) {
            const size_t i_cur = i;
            const auto &elem = dp_table[i_cur];
            assert(!elem.it->qorientation);
            assert(elem.last_op != LastOp::CLIPPED || elem.last == ChainTableElem::npos);
            ret_val.emplace_back(*elem.it);

            i = elem.last;
            if (i < dp_table.size() && dp_table[i].it->qorientation) {
                // this anchor closed an inversion that ends at i. Go back to the anchor
                // that opened it, keeping track of which extension of each anchor it is
                bool from_inv = elem.last_from_inv;
                std::vector<std::pair<size_t, bool>> inv { { i, from_inv } };

                if (elem.last_op == LastOp::INVERTED) {
                    size_t start = from_inv ? dp_table[i].start_inv : dp_table[i].start_ext;
                    assert(start < dp_table.size());
                    while (i != start) {
                        const auto &cur = dp_table[i];
                        i = from_inv ? cur.last_inv_ext : cur.last_ext;
                        from_inv = from_inv ? cur.last_inv_ext_from_inv : cur.last_ext_from_inv;
                        assert(i < dp_table.size());
                        inv.emplace_back(i, from_inv);
                    }
                }

                for (const auto &[i_inv, ext_inv] : inv) {
                    std::ignore = ext_inv;
                    ret_val.emplace_back(*dp_table[i_inv].it);
                }

                // continue from the forward anchor before the inversion
                i = elem.last_inv;
                assert(i < dp_table.size());
                assert(!dp_table[i].it->qorientation);

#ifndef NDEBUG
                // opening the inversion after that anchor
                const auto &start_elem = dp_table[inv.back().first];
                assert(i == start_elem.last_inv || i == start_elem.last);

                Hop hop;
                hop.start = inv.back().first;
                hop.prev = i;
                hop.unclosed = dp_table[i].chain_score
                                + get_inv_score.operator()<true>(start_elem.it->qbegin, start_elem.it->qend);
                assert(i != start_elem.last_inv || scores_match(hop.unclosed, start_elem.chain_score_inv));

                // extending it, from the anchor that opened it to its last anchor
                for (size_t k = inv.size() - 1; k > 0; --k) {
                    const auto &[i_from, from_ext_inv] = inv[k];
                    const auto &[i_to, to_ext_inv] = inv[k - 1];
                    hop.ext_inv = from_ext_inv;
                    hop.valid = false;
                    update(i_from, i_to, ScoreModel::ninf_s, &hop);
                    assert(hop.valid);

                    // the unclosed score is only stored for one of the two extensions
                    if (to_ext_inv) {
                        assert(scores_match(hop.score, dp_table[i_to].chain_score_inv_ext));
                    } else {
                        assert(scores_match(hop.score_close, dp_table[i_to].chain_score_ext));
                    }

                    hop.unclosed = hop.score;
                }

                // closing it
                hop.ext_inv = inv.front().second;
                hop.valid = false;
                update(inv.front().first, i_cur, ScoreModel::ninf_s, &hop);
                assert(hop.valid);
                assert(scores_match(hop.score, elem.chain_score));
#endif
            } else if (i < dp_table.size()) {
#ifndef NDEBUG
                Hop hop;
                update(i, i_cur, ScoreModel::ninf_s, &hop);
                assert(hop.valid);
                assert(scores_match(hop.score, elem.chain_score));
#endif
            }
        }
    }

    return finish(std::move(ret_val), best_score);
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
                                                   size_t inv_lookback,
                                                   size_t nthreads,
                                                   bool show_progress) {
    // all anchors are among this many anchors before any other one
    if (inv_lookback == std::numeric_limits<size_t>::max())
        inv_lookback = ranges.size();

    return chain_ranges_impl(target_idx, query_idx, query_rc_idx, target, query, query_rc,
                             ranges, chain_score_model, chain_inversions, nthreads,
                             show_progress, false, inv_lookback);
}

std::pair<std::vector<Ranges>, ChainScore> chain_ranges_approx(const SeqIndex &target_idx,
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
    return chain_ranges_impl(target_idx, query_idx, query_rc_idx, target, query, query_rc,
                             ranges, chain_score_model, chain_inversions, nthreads,
                             show_progress, true, 0);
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
                       size_t inv_lookback,
                       size_t nthreads,
                       bool show_progress,
                       bool show_progress_per_chaining) {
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

            std::cout << "Continue i: " << i << " in "
                      << ti+1 << "-" << ti + target_w.size() << "(" << target_w.size() << ")\t"
                      << qi+1 << "-" << qi + query_w.size() << "(" << query_w.size() << ")\t"
                      << std::endl;
            std::vector<Ranges> mums;
            size_t num_fw_seeds = 0;
            size_t num_rc_seeds = 0;
            call_seeds(query_w, query_rc_w, target_idx, target_w, k, [&](Ranges&& mum) {
                num_fw_seeds += !mum.qorientation;
                num_rc_seeds += mum.qorientation;
                mums.emplace_back(std::move(mum));
            }, seed_type);
            std::cout << "\tReseeding found "
                    << num_fw_seeds << " fw seeds and "
                    << num_rc_seeds << " rc seeds"
                    << std::endl;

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
            std::cout << "\tChaining" << std::endl;

            auto [local_chain, local_chain_score] = chain_ranges(
                target_idx, query_idx, query_rc_idx, target_w, query_w, query_rc_w, mums, local_chain_score_model,
                check_inversions,
                inv_lookback,
                std::min<size_t>(nthreads, mums.size() * (mums.size() - 1)),
                show_progress_per_chaining
            );

            if (local_chain.empty()) {
                std::sort(mums.begin(), mums.end());
                std::cout << "Continue i: " << i << " no chain found.\n";
                std::cout << "Has large gap: " << has_large_gap(query_w, target_w) << "\n";
                continue;
            }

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

            std::cout << "Continue i: " << i << " "
                    << "(" << new_fw_seeds << " fwd and " << new_rc_seeds << " rc). "
                    << "rechaining locally: "
                    << new_anchor_count << " anchors. "
                    << "Ref coverage: "
                    << new_rbegin+1 << "-" << new_rend << " " << new_ref_coverage << " / " << target_w.size() << " "
                    << "Qry coverage: "
                    << new_qbegin+1 << "-" << new_qend << " " << new_qry_coverage << " / " << query_w.size()
                    << "\n";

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

            std::cout << "Switch i: " << i << " in "
                      << ti_1+1 << "-" << ti_1 + tlen << "(" << tlen << ")\t"
                      << qi_1+1 << "-" << qi_1 + qlen << "(" << qlen << ")" << std::endl;

            std::cout << "\tfwd" << std::endl;
            call_seeds(query_w, query_rc_w, target_idx, target_w, k, push_mum, seed_type);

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

            std::cout << "\treseeding found "
                    << num_fw_seeds << " fw seeds and "
                    << num_rc_seeds << " rc seeds in"
                    << std::endl;

            if (mums.empty())
                continue;

            std::cout << "\tChaining" << std::endl;
            auto [local_chain, local_chain_score] = chain_ranges(
                target_idx, query_idx, query_rc_idx, target_w, query_w, query_rc_w, mums, local_chain_score_model,
                check_inversions,
                inv_lookback,
                std::min<size_t>(nthreads, mums.size() * (mums.size() - 1)),
                show_progress_per_chaining
            );
            std::cout << "\tDone!" << std::endl;

            if (local_chain.empty()) {
                std::sort(mums.begin(), mums.end());
                std::cout << "Switch i: " << i << " no chain found.\n";
                std::cout << "Has large gap: " << has_large_gap(query_w, target_w) << "\n";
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

            std::cout << "\tSwitch i: [" << it_b - best_chain.begin() << ":" << it_e - best_chain.begin() << ") "
                    << "(" << new_fw_seeds << " fwd and " << new_rc_seeds << " rc). "
                    << "rechaining locally: "
                    << prev_anchor_count << " -> " << new_anchor_count << " anchors. "
                    << "Coverage "
                    << prev_covered << " -> " << new_covered
                    << " / " << target_w.size() << ","
                    << query_w.size()
                    << "\n";

            if (new_covered <= prev_covered) {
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
