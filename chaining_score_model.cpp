#include "chaining_score_model.h"

#include "helpers_math.h"
#include "helpers_optim.h"
#include "offset_vector.hpp"
#include "two_piece_affine_fit.hpp"

struct Mass {
    long double pmf;
    long double cmf;
    long double sf;
};

static std::tuple<long double, long double, long double, long double, long double>
polylog_and_partial(long double z, long double q, size_t l_s,
                    long double rel_tol = std::numeric_limits<long double>::epsilon()) {
    assert(l_s >= 1);
    assert(0.0 < q);
    assert(q <= 1.0);

    long double lq = std::log(q);
    long double llq = 0.0;

    long double zm1 = z - 1;
    assert(q < 1.0 || z > 1.0);

    long double li = 0;
    long double li_part = 0;
    long double dli = 0;
    long double dli_part = 0;
    long double li_part_sub = 0.0;
    long double dli_part_sub = 0.0;

    for (size_t l = 1; ; ++l) {
        if (l == l_s) {
            li_part_sub = li;
            dli_part_sub = dli;

            if (q == 1.0) {
                const long double inf = std::numeric_limits<long double>::infinity();
                li  = z > 1.0L ? std::riemann_zeta(z) : inf;
                dli = zm1 > 1.0L ? std::riemann_zeta(zm1) : inf;
                break;
            }
        }

        llq += lq;
        long double ll = std::log(static_cast<long double>(l));
        long double zmll = zm1 * ll;
        long double zll = zmll + ll;

        long double term = std::exp(llq - zll);
        long double dterm = std::exp(llq - zmll);

        long double old_li = li;
        long double old_dli = dli;
        li += term;
        dli += dterm;

        if (l > l_s && li - old_li <= rel_tol && dli - old_dli <= rel_tol)
            break;
    }

    assert(li >= li_part_sub);
    assert(dli >= dli_part_sub);
    li_part = li - li_part_sub;
    dli_part = dli - dli_part_sub;

    long double mean = dli / li;
    assert(mean > 0.0);

    long double l_s_est = dli_part / li_part - mean;

    dli /= q;
    dli_part /= q;

    return std::make_tuple(li, li_part, dli, dli_part, l_s_est);
}

// The scores of the log-gap model for sequences with a substitution rate of e_s, a rate
// of substitutions and short indels of e_i and an error rate of e, where an indel is
// long from L bases: the log-probabilities of a match and of a mismatch, and of an
// indel of k bases as O + a * log2(k) + b * k
struct LogGapScores {
    long double M;
    long double X;
    long double O;
    long double a;
    long double b;
};

static LogGapScores fit_log_gap_scores(long double e_s, long double e_i, long double e, size_t L, bool verbose) {
    assert(e >= e_i);
    assert(e_i >= e_s);

    long double r_short = (odds(e_i) - odds(e_s)) / (odds(e) - odds(e_s));
    assert(r_short >= 0.0);
    assert(r_short <= 1.0);

    long double r_long = 1.0 - r_short;
    long double l_s = L;

    auto get_error = [&](long double z, long double q) {
        auto [li, li_part, dli, dli_part, l_s_est] = polylog_and_partial(z, q, L);

        long double r_long_est = dli_part / dli;
        assert(r_long_est >= 0.0);
        assert(r_long_est <= 1.0);

        long double r_long_err = r_long_est - r_long;
        r_long_err = r_long_err * r_long_err;

        return std::make_pair(r_long_est, r_long_err);
    };

    auto get_params = [L,e,me=1.0-e,num=e-e_s,l2num=std::log2(e-e_s)](long double z, long double q) {
        auto [li, li_part, dli, dli_part, l_s_est] = polylog_and_partial(z, q, L);
        long double li_zm = dli * q;
        long double mean = li_zm / li;

        long double denom = num + mean * me;
        long double l2p_i = l2num - std::log2(denom);

        long double O = l2p_i - std::log2(li);
        assert(O <= 0.0);

        long double a = -z;
        assert(a <= 0.0);

        long double b = std::log2(q);
        assert(b <= 0.0);

        return std::make_tuple(O, a, b, l2p_i, mean);
    };

    // the power law and the geometric factor decay at the same rate per base, z / k and
    // -ln(q), at k = l_s
    auto get_z = [&](long double q) { return -l_s * std::log(q); };

    constexpr long double etol = std::numeric_limits<long double>::epsilon();

    auto [q, err, _, __] = brent_minimize(
        [&](long double q) { return get_error(get_z(q), q).second; },
        0.0L, 1.0L, etol
    );

    long double z = get_z(q);

    auto print_fit = [&](bool init = false) {
        assert(q > 0.0);
        assert(q < 1.0);
        assert(z > 0.0);

        std::cerr << (!init ? "Fit: " : "Init: ") << "z: " << z << " ";
        std::cerr << "log2q: " << std::log2(q) << " ";
        std::cerr << "r: " << r_long
                // << " r_est: " << r_long_est
                << " "
                << "L: " << L
                //   << " L_est: " << l_s_est
                << "\t"
                //   << "z_err: " << z_err
                //   << " q_err: " << q_err
                //   << " "
                //   << "r_err: " << r_err
                //   << " l_err: " << l_err
                //   << " "
                << "err: " << err << "\t"
                << "etol: " << etol
                << std::endl;
    };

    if (verbose)
        print_fit(true);

    long double O;
    long double a;
    long double b;
    long double mean;
    long double l2p_i;
    std::tie(O, a, b, l2p_i, mean) = get_params(z, q);
    long double lp_i = l2p_i * M_LN2;

    long double lp_i_c = log1mexp(lp_i);
    long double l2p_i_c = lp_i_c / M_LN2;

    const long double M = l2p_i_c + std::log1p(-e_s) / M_LN2;
    const long double Mk = M + SeqIndex::get_match_score();

    const long double X = l2p_i_c + std::log2(e_s);
    const long double Xk = X + SeqIndex::get_mismatch_score();

    if (verbose) {
        std::cout << "P(I) = " << std::exp2(l2p_i) << " 1-P(I) = " << std::exp2(l2p_i_c) << " E[L]: " << mean
                << "\nraw"
                << "\tM = " << M
                << "\tX = " << X
                << "\tE[-log2(k)] = " << SeqIndex::get_match_score()
                << "\tE[-log2(1-k)] = " << SeqIndex::get_mismatch_score()
                << "\tM1 = " << Mk
                << "\tX1 = " << Xk
                << "\tO = " << O << "\tE_1(log term) = " << a << "\tE_2(lin term) = " << b
                << std::endl;
    }

    assert(M > X);
    assert(O <= 0);
    assert(a <= 0);
    assert(b <= 0);

    return LogGapScores{ M, X, O, a, b };
}

ChainScoreModel ChainScoreModel::get_connection_score_model(long double e_s,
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
        std::cerr << "Input model"
                  << "\n\tsubstitution rate: " << e_s
                  << "\n\tmutation rate (no long): " << e_i
                  << "\n\toverall mutation rate: " << e
                  << "\n\tL: " << long_indel_cutoff
                  << "\n->\nConnection model"
                  << "\n\tsubstitution rate: " << e_s_p
                  << "\n\tmutation rate (no long): " << e_i_p
                  << "\n\toverall mutation rate: " << e_p
                << std::endl;
    }

    return ChainScoreModel(e_s_p, e_i_p, e_p, long_indel_cutoff, min_len, max_gap, verbose);
}

ScoreModel ChainScoreModel::get_score_model() const {
    TwoPieceAffine fit = fit_two_piece_affine(*this, 3, true, true);

    std::cerr << "Best fit: " << fit.kl << "\tis_one_piece: " << fit.is_one_piece() << std::endl;

    return ScoreModel(fit.match_s,
                      fit.mismatch_s,
                      fit.gap_open_s,
                      fit.gap_ext_s,
                      fit.gap_open2_s,
                      fit.gap_ext2_s,
                      fit.gap_open2_s * 2,
                      0);
}

static std::pair<std::vector<double>, double> generate_mismatch_scores(long double m,
                                                                       long double x,
                                                                       size_t min_len,
                                                                       bool print = false) {
    std::vector<double> est_mismatches(min_len, 0);
    OffsetVector<Mass> masses(min_len, Mass{.pmf=0.0L, .cmf=0.0L, .sf=1.0L});

    constexpr long double etol = std::numeric_limits<long double>::epsilon();

    // M = log2(1-s) + log2(1-P(I))
    // X = log2(s) + log2(1-P(I))
    // => s/(1-s) = exp2(X-M) =: x
    // x = s/(1-s) => s = x/(1+x), 1-s = 1/(1+x)

    long double l2s_odds = x - m;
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
    assert(c2 <= 1.0L);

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

ChainScoreModel::ChainScoreModel(long double e_s,
                                 long double e_i,
                                 long double e,
                                 size_t long_indel_cutoff,
                                 size_t min_seed_len,
                                 size_t mx_gap,
                                 bool verbose)
      : match_s(1),
        mismatch_s(0),
        max_gap(mx_gap),
        inv_ext_s(0),
        min_len(min_seed_len) {
    // the scores: the log-probabilities, and the log-odds of a match and of a mismatch
    // against the background
    const LogGapScores scores = fit_log_gap_scores(e_s, e_i, e, long_indel_cutoff, verbose);
    m = scores.M;
    x = scores.X;
    mk = m + SeqIndex::get_match_score();
    xk = x + SeqIndex::get_mismatch_score();

    // the penalties
    b = mk + std::log2(static_cast<long double>(alph_size));
    mp = (b - m) * 2;
    mbp = (b - mk) * 2;
    xp = (b - xk) * 2;

    assert(mk > 0);
    assert(xk < 0);
    assert(mk > m);
    assert(mk > xk);
    assert(b >= 0);
    assert(mp >= 0);
    assert(mbp >= 0);
    assert(xp >= 0);

    std::tie(est_mismatches, c2) = generate_mismatch_scores(m, x, min_seed_len, verbose);
    assert(c2 >= 0.0L);

    h = -scores.a;
    c1 = -scores.b;
    open = -scores.O;

    inv_open_s = compute_inv_open_s(long_indel_cutoff);

    f = c2 / c1;

    long double l2alph_size_m1 = std::log2(static_cast<long double>(alph_size - 1));
    long double l2s_odds = x - m + l2alph_size_m1;
    long double ls_odds = l2s_odds * M_LN2;
    long double lsub_rate_c = -logsumexp(ls_odds, 0.0L);
    long double lsub_rate = ls_odds + lsub_rate_c;
    xx = lsub_rate - l2alph_size_m1;
}

long double ChainScoreModel::get_mismatch_estimate(size_t len) const {
    if (!len)
        return 0;

    size_t n = len + min_len;
    size_t nest_idx = std::min(n, est_mismatches.size() - 1);

    long double est_nmm = est_mismatches[nest_idx] + c2 * (n - nest_idx);
    assert(est_nmm <= len);

    return est_nmm;
}

ChainScore ChainScoreModel::get_mismatch_score_logodds(const SeqIndex &idx, std::string_view seq) const {
    if (seq.empty())
        return 0;

    long double est_nmm = get_mismatch_estimate(seq.size() - 1) + 1;
    long double est_nm = static_cast<long double>(seq.size() - 1) - est_nmm;

    std::ignore = idx;
    return est_nmm * xk + est_nm * mk;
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

ChainPenalty ChainScoreModel::get_match_penalty(const SeqIndex &idx, std::string_view seq) const {
    if (seq.empty())
        return 0;

    long double p = mp * seq.size() + idx.get_l2prob(seq) * 2;
    assert(p >= 0);
    return p;
}

ChainPenalty ChainScoreModel::get_mismatch_penalty(const SeqIndex &idx, std::string_view seq) const {
    std::ignore = idx;
    return get_mismatch_penalty(seq.size());
}

ChainPenalty ChainScoreModel::get_mismatch_penalty(SOffset len) const {
    if (!len)
        return 0;

    long double est_nmm = get_mismatch_estimate(len - 1) + 1;
    long double est_nm = static_cast<long double>(len) - est_nmm;
    long double p = xp * est_nmm + est_nm * mbp;
    assert(p >= 0);
    return p;
}

ChainPenalty ChainScoreModel::get_mismatch_penalty_slope() const {
    // of each base past the end of the table, c2 are estimated to mismatch
    return xp * c2 + mbp * (1 - c2);
}

ChainPenalty ChainScoreModel::get_gap_penalty(const SeqIndex &target_idx,
                                              std::string_view target_w,
                                              const SeqIndex &query_idx,
                                              std::string_view query_w) const {
    std::ignore = target_idx;
    std::ignore = query_idx;

    SOffset dist = target_w.size();
    SOffset qdist = query_w.size();
    return get_gap_penalty(std::abs(dist - qdist));
}

ChainPenalty ChainScoreModel::get_gap_penalty(SOffset gap_edits) const {
    ChainPenalty gp = b * gap_edits - get_gap_score(gap_edits) * 2;
    assert(gap_edits == 0 || gp > 0);

    return gp;
}

ChainPenalty ChainScoreModel::get_gap_penalty_base() const {
    return open * 2;
}

ChainPenalty ChainScoreModel::get_gap_penalty_slope() const {
    return b + c1 * 2;
}

ChainPenalty ChainScoreModel::get_inv_penalty(Offset inv_len, bool open) const {
    // a score s that is not for any bases is a penalty of -2s
    ChainPenalty p = (inv_ext_s * inv_len + (open ? inv_open_s : 0)) * -2;
    assert(p >= 0);
    return p;
}
