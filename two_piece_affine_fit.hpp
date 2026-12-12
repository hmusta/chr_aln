#pragma once

#include "chaining_score_model.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

/**
 * Integer penalties for a two-piece affine gap model with match = 0, in the WFA
 * convention: a mismatch costs x and a gap of length k costs
 * min(o1 + e1 * k, o2 + e2 * k). If e1 == e2 the model is one-piece and o1 == o2.
 *
 * The *_s members hold an equivalent scoring model (match > 0, everything else <= 0)
 * that maps back to exactly these penalties under
 *   mismatch_p  = (match_s - mismatch_s) * 2
 *   gap_open_p  = gap_open_s * -2          gap_ext_p  = match_s - gap_ext_s * 2
 *   gap_open2_p = gap_open2_s * -2         gap_ext2_p = match_s - gap_ext2_s * 2
 */
struct TwoPieceAffine {
    int x = 0;
    int o1 = 0;
    int e1 = 0;
    int o2 = 0;
    int e2 = 0;

    double match_s = 0.0;
    double mismatch_s = 0.0;
    double gap_open_s = 0.0;
    double gap_ext_s = 0.0;
    double gap_open2_s = 0.0;
    double gap_ext2_s = 0.0;

    double scale = 0.0; // penalty units per bit
    double kl = std::numeric_limits<double>::infinity(); // bits per alignment column
    double kl_per_indel = std::numeric_limits<double>::infinity(); // kl / P(indel)

    bool is_one_piece() const { return e1 == e2; }
};

/**
 * Find the integer penalties closest to a log-affine (polylogarithm) scoring model,
 * together with an equivalent scoring model.
 *
 * The input model has, per alignment column and in bits, the scores
 *   match:              m = log2((1 - P_I) * (1 - lambda))
 *   mismatch:           x = log2((1 - P_I) * lambda)
 *   indel of length k:  -open - h * log2(k) - c1 * k
 * so that 2^m + 2^x + sum_k 2^(-open - h * log2(k) - c1 * k) = 1, with h >= 0 the
 * power-law exponent and c1 > 0 the negated log2 of the exponential cutoff. The scores
 * of a match and of a mismatch against the background are mk and xk.
 *
 * It also has the penalty of each of these, which is what is fitted: mbp for a match
 * and xp for a mismatch, and for an indel of length k, get_gap_penalty_base() plus
 * get_gap_penalty_slope() per base plus 2 * h * log2(k). A penalty is two per bit, and
 * each base of a column has the same offset in it, so that none is negative. With
 * match = 0, a mismatch has xp - mbp, and each base of an indel has mbp / 2 less.
 *
 * Each candidate (x, o1, e1, o2, e2) together with a scale sigma (penalty units per bit)
 * implies a distribution over the same column events, in which gap lengths follow a
 * maximum of two geometrics. The function minimises the KL divergence from the input
 * model to that implied distribution, optimising sigma separately for every candidate,
 * since multiplying all penalties by a constant leaves the model unchanged.
 *
 * Scores. All score sets with mismatch_s = match_s - x / 2, gap_open_s = -o / 2 and
 * gap_ext_s = (match_s - e) / 2 give the same penalties, so match_s is free. Any
 * match_s in (0, e2) keeps both gap extension scores strictly negative.
 *  - integer_scores == false: match_s is the match log-odds implied by the fitted
 *    model, sigma * half_a in score units (which are half penalty units), rounded
 *    down to a multiple of 1/64. Every score is then a dyadic rational, so the
 *    conversion above is exact in floating point and survives a truncating cast.
 *  - integer_scores == true: all scores are integers. That requires x, o1 and o2 to be
 *    even and e1, e2 and match_s to share parity, so the search is restricted to such
 *    penalties. match_s is e2 - 2, the valid integer closest to the implied match
 *    log-odds (which is just below e2), so gap_ext2_s = (match_s - e2) / 2 = -1.
 *    This needs e2 >= 3; e2 = 1 and e2 = 2 only admit gap_ext2_s = 0.
 *
 * @param model            the model to fit, with its scores and penalties
 * @param e2               extension penalty of the long-gap piece; fixes the scale and
 *                         hence the magnitude of all penalties (WFA cost grows with it);
 *                         must be at least 3 if integer_scores is set
 * @param allow_two_piece  if false, only one-piece models (e1 == e2) are considered
 * @param integer_scores   restrict to penalties reachable from integer scores (see above)
 * @param max_len          cap on the gap lengths summed over
 */
inline TwoPieceAffine fit_two_piece_affine(const ChainScoreModel &model,
                                           int e2 = 1,
                                           bool allow_two_piece = true,
                                           bool integer_scores = false,
                                           size_t max_len = size_t(1) << 22) {
    // the scores of the column events, which are their log-probabilities
    const double M = model.m;
    const double X = model.x;
    const double O = -model.open;
    const double E1 = -model.h;
    const double E2 = -model.c1;

    // what the background has for a matching and for a mismatching base
    const double h_m = model.mk - model.m;
    const double h_x = model.xk - model.x;

    // the penalties with match = 0, in bits
    const double x_real = (model.xp - model.mbp) / 2.0;
    const double open_real = model.get_gap_penalty_base() / 2.0;
    const double c = model.h;
    const double beta = (model.get_gap_penalty_slope() - model.mbp / 2.0) / 2.0;

    if (!(E2 < 0.0) || E1 > 0.0 || e2 < 1)
        throw std::invalid_argument("fit_two_piece_affine: need E2 < 0, E1 <= 0, e2 >= 1");

    if (integer_scores && e2 < 3)
        throw std::invalid_argument(
                "fit_two_piece_affine: integer scores with gap_ext2_s < 0 need e2 >= 3");

    const double inf = std::numeric_limits<double>::infinity();
    const double ln2 = std::log(2.0);

    // lengths 1..K hold all but a 2^-64 fraction of the cutoff's mass
    const size_t K = std::max<size_t>(
            2, std::min(max_len, static_cast<size_t>(std::ceil(64.0 / -E2))));

    // true distribution over column events, renormalised to guard against rounding
    double pi_m = std::exp2(M);
    double pi_x = std::exp2(X);
    std::vector<double> pk(K + 1, 0.0);
    double total = pi_m + pi_x;
    for (size_t k = 1; k <= K; ++k) {
        const double kd = static_cast<double>(k);
        pk[k] = std::exp2(O + E1 * std::log2(kd) + E2 * kd);
        total += pk[k];
    }
    pi_m /= total;
    pi_x /= total;

    // s0[j] = sum_{k <= j} pk, s1[j] = sum_{k <= j} k * pk, neg_h = sum_k pk * log2(pk)
    std::vector<double> s0(K + 1, 0.0);
    std::vector<double> s1(K + 1, 0.0);
    double neg_h = 0.0;
    for (size_t k = 1; k <= K; ++k) {
        pk[k] /= total;
        s0[k] = s0[k - 1] + pk[k];
        s1[k] = s1[k - 1] + static_cast<double>(k) * pk[k];
        if (pk[k] > 0.0)
            neg_h += pk[k] * std::log2(pk[k]);
    }
    const double p_indel = s0[K];
    if (!(p_indel > 0.0) || !(p_indel < 1.0))
        throw std::invalid_argument("fit_two_piece_affine: indel probability not in (0, 1)");

    // Real-valued starting point in match = 0 penalties (bits): the gap cost is
    // open_real + c * log2(k) + beta * k. Split lengths at a breakpoint, take the tangent
    // at the mean length of each side, and move the breakpoint to where the tangents cross.
    double m1 = s1[K] / p_indel;
    double m2 = m1;
    if (c > 0.0) {
        double kstar = m1;
        for (int it = 0; it < 200; ++it) {
            const size_t kappa
                    = std::min(K - 1, std::max<size_t>(1, static_cast<size_t>(kstar)));
            const double upper = s0[K] - s0[kappa];
            if (!(upper > 0.0))
                break;

            const double lo_mean = s1[kappa] / s0[kappa];
            const double hi_mean = (s1[K] - s1[kappa]) / upper;
            if (!(hi_mean > lo_mean))
                break;

            m1 = lo_mean;
            m2 = hi_mean;
            const double next = m1 * m2 * std::log(m2 / m1) / (m2 - m1);
            if (std::abs(next - kstar) < 1e-9)
                break;

            kstar = next;
        }
    }
    const auto tangent_open = [&](double m) { return open_real + c * (std::log2(m) - 1.0 / ln2); };
    const auto tangent_ext = [&](double m) { return beta + c / (m * ln2); };
    const double o1_real = tangent_open(m1);
    const double o2_real = tangent_open(m2);
    const double e1_real = tangent_ext(m1);
    const double e2_real = tangent_ext(m2);
    if (!(e2_real > 0.0))
        throw std::invalid_argument("fit_two_piece_affine: need a positive gap extension "
                                    "penalty with match = 0");

    const double sigma0 = static_cast<double>(e2) / e2_real;

    // Model implied by the penalties at scale sigma: mismatch rate lambda, indel
    // probability w and half the match log-odds half_a (in bits). A gap of length k has
    // probability 2^(-min(o1 + e1 * k, o2 + e2 * k) / sigma + half_a * k), and these must
    // sum to w, while w in turn fixes half_a = (h_m + log2((1 - w) * (1 - lambda))) / 2.
    // In terms of t = e2 / sigma - half_a > 0, the gap mass falls and w rises with t, so
    // there is exactly one consistent solution.
    // A mismatch penalty of x at scale sigma is the difference of the two log-odds,
    // h_m - h_x + log2((1 - lambda) / lambda), so lambda = odds / (odds + 2^(x / sigma))
    const double mismatch_odds = std::exp2(h_m - h_x);
    struct Implied {
        double lambda;
        double w;
        double half_a;
        size_t kappa; // piece 1 is the cheaper one for k <= kappa
    };
    const auto implied = [&](int x, int o1, int e1, int o2, double sigma, Implied& out) {
        out.kappa = e1 == e2 ? 0 : std::min(K, static_cast<size_t>((o2 - o1) / (e1 - e2)));
        out.lambda = mismatch_odds / (mismatch_odds + std::exp2(x / sigma));
        const double kd = static_cast<double>(out.kappa);
        const double a1 = std::exp2(-o1 / sigma);
        const double a2 = std::exp2(-o2 / sigma);
        const double log_rest = h_m + std::log2(1.0 - out.lambda);

        // total gap probability if every gap base carries half_a
        const auto gap_mass = [&](double half_a) {
            const double r2 = std::exp2(half_a - e2 / sigma);
            if (!(r2 < 1.0))
                return inf;

            const double r1 = std::exp2(half_a - e1 / sigma);
            const double w1 = out.kappa == 0
                    ? 0.0
                    : a1 * r1 * (1.0 - std::pow(r1, kd)) / (1.0 - r1);
            return w1 + a2 * std::pow(r2, kd + 1.0) / (1.0 - r2);
        };

        // Fixed-point iteration converges quickly unless the long-gap ratio is close to 1.
        double w = p_indel;
        for (int it = 0; it < 8; ++it) {
            const double half_a = (log_rest + std::log2(1.0 - w)) / 2.0;
            const double next = gap_mass(half_a);
            if (!(next < 1.0))
                break;

            if (std::abs(next - w) <= 1e-13 * w) {
                out.w = w;
                out.half_a = half_a;
                return true;
            }
            w = next;
        }

        // Otherwise bisect on t. w(t) = 1 - 2^(2 * (e2 / sigma - t) - log_rest) must be
        // non-negative, which bounds t from below.
        const auto w_of = [&](double t) {
            return 1.0 - std::exp2(2.0 * (e2 / sigma - t) - log_rest);
        };
        double t_lo = std::max(0.0, e2 / sigma - log_rest / 2.0);
        double t_hi = t_lo + 1.0;
        for (int it = 0; it < 64 && gap_mass(e2 / sigma - t_hi) > w_of(t_hi); ++it) {
            t_hi = t_lo + 2.0 * (t_hi - t_lo);
        }
        for (int it = 0; it < 100 && t_hi - t_lo > 1e-11 * t_hi; ++it) {
            const double t = 0.5 * (t_lo + t_hi);
            if (gap_mass(e2 / sigma - t) > w_of(t)) {
                t_lo = t;
            } else {
                t_hi = t;
            }
        }
        out.half_a = e2 / sigma - t_hi;
        out.w = w_of(t_hi);
        return out.w > 0.0 && out.w < 1.0;
    };

    // KL divergence from the true model to the implied one
    const auto divergence = [&](int x, int o1, int e1, int o2, double sigma) {
        Implied q;
        if (!implied(x, o1, e1, o2, sigma, q))
            return inf;

        const double weighted_cost = o1 * s0[q.kappa] + e1 * s1[q.kappa]
                + o2 * (s0[K] - s0[q.kappa]) + e2 * (s1[K] - s1[q.kappa]);
        return pi_m * std::log2(pi_m / ((1.0 - q.w) * (1.0 - q.lambda)))
                + pi_x * std::log2(pi_x / ((1.0 - q.w) * q.lambda))
                + neg_h + weighted_cost / sigma - q.half_a * s1[K];
    };

    // Best scale for fixed integer penalties: coarse grid, then golden-section search.
    // The divergence is close to convex in sigma, so between the neighbours of the best
    // grid point it cannot fall below that point by more than the larger rise to a
    // neighbour. If even twice that cannot beat `bound`, the refinement is skipped.
    const auto best_scale = [&](int x, int o1, int e1, int o2, double bound) {
        constexpr int grid = 16;
        const double lo = 0.9 * sigma0;
        const double step = 0.2 * sigma0 / grid;
        double d_grid[grid + 1];
        double best_d = inf;
        int best_i = -1;
        for (int i = 0; i <= grid; ++i) {
            d_grid[i] = divergence(x, o1, e1, o2, lo + step * i);
            if (d_grid[i] < best_d) {
                best_d = d_grid[i];
                best_i = i;
            }
        }
        if (best_i < 0)
            return std::make_pair(inf, sigma0);

        if (best_i > 0 && best_i < grid) {
            const double rise = std::max(d_grid[best_i - 1], d_grid[best_i + 1]) - best_d;
            if (best_d - 2.0 * rise >= bound)
                return std::make_pair(best_d, lo + step * best_i);
        }

        const double ratio = 0.5 * (std::sqrt(5.0) - 1.0);
        double a = lo + step * std::max(best_i - 1, 0);
        double b = lo + step * std::min(best_i + 1, grid);
        double p = b - ratio * (b - a);
        double q = a + ratio * (b - a);
        double d_p = divergence(x, o1, e1, o2, p);
        double d_q = divergence(x, o1, e1, o2, q);
        for (int it = 0; it < 32; ++it) {
            if (d_p < d_q) {
                b = q;
                q = p;
                d_q = d_p;
                p = b - ratio * (b - a);
                d_p = divergence(x, o1, e1, o2, p);
            } else {
                a = p;
                p = q;
                d_p = d_q;
                q = a + ratio * (b - a);
                d_q = divergence(x, o1, e1, o2, q);
            }
        }
        const double d = std::min(d_p, d_q);
        return d < best_d ? std::make_pair(d, d_p < d_q ? p : q)
                          : std::make_pair(best_d, lo + step * best_i);
    };

    // With integer scores, x and the opening penalties must be even and e1 must have the
    // parity of e2, so those loops advance in steps of two from an even start.
    const int stride = integer_scores ? 2 : 1;
    const int x_min = integer_scores ? 2 : 1;
    const auto round_up = [&](int v) { return integer_scores ? v + (v & 1) : v; };
    const int x_mid = static_cast<int>(std::lround(sigma0 * x_real));
    const int e1_span
            = std::max(2, static_cast<int>(std::ceil(sigma0 * (e1_real - e2_real))) + 1);

    // Search a window around the real-valued solution and widen it for as long as the
    // optimum lies on its edge.
    TwoPieceAffine best;
    for (int widen = 1; widen <= 8; widen *= 2) {
        const int margin = 4 * widen;
        const int x_lo = round_up(std::max(x_min, x_mid - (integer_scores ? 4 : 1) * widen));
        const int x_hi = x_mid + (integer_scores ? 4 : 1) * widen;
        const int e1_hi = allow_two_piece ? e2 + e1_span * stride * widen : e2;
        // Rounding e1 up lowers the best o1 by about the mean short-gap length per unit,
        // so the lower end of the opening range has to allow for the largest e1 tried.
        const double o1_shift = std::max(0.0, e1_hi - sigma0 * e1_real) * m1;
        const int o_lo = round_up(std::max(
                0, static_cast<int>(std::floor(sigma0 * o1_real - o1_shift)) - margin));
        const int o_hi = static_cast<int>(std::ceil(sigma0 * o2_real)) + margin;

        best = TwoPieceAffine();
        for (int e1 = e2; e1 <= e1_hi; e1 += stride) {
            for (int x = x_lo; x <= x_hi; x += stride) {
                for (int o1 = o_lo; o1 <= o_hi; o1 += stride) {
                    // one piece: o2 == o1; two pieces: the crossover must be at k >= 1
                    const int o2_lo = e1 == e2 ? o1 : o1 + (e1 - e2);
                    const int o2_hi = e1 == e2 ? o1 : o_hi;
                    for (int o2 = o2_lo; o2 <= o2_hi; o2 += stride) {
                        // A common factor means the same model exists at a smaller scale.
                        // With integer scores that smaller model may not be representable.
                        if (!integer_scores
                                && std::gcd(std::gcd(std::gcd(x, o1), std::gcd(e1, o2)), e2)
                                        > 1)
                            continue;

                        const auto [d, sigma] = best_scale(x, o1, e1, o2, best.kl);
                        if (d < best.kl) {
                            best.x = x;
                            best.o1 = o1;
                            best.e1 = e1;
                            best.o2 = o2;
                            best.e2 = e2;
                            best.scale = sigma;
                            best.kl = d;
                        }
                    }
                }
            }
        }

        if (!std::isfinite(best.kl))
            continue;

        const bool on_edge = (best.x == x_lo && x_lo > x_min) || best.x + stride > x_hi
                || (best.o1 == o_lo && o_lo > 0) || best.o2 + stride > o_hi
                || (allow_two_piece && best.e1 + stride > e1_hi);
        if (!on_edge)
            break;
    }

    if (!std::isfinite(best.kl))
        throw std::runtime_error("fit_two_piece_affine: no valid integer model found");

    best.kl_per_indel = best.kl / p_indel;

    // Equivalent scores. match_s < e2 <= e1 keeps both gap extension scores negative:
    // without integer scores it is the implied match log-odds in score units,
    // sigma * half_a, which is strictly below e2 for any valid model; with integer
    // scores it is the closest integer below e2 that has the parity of e2.
    if (integer_scores) {
        best.match_s = static_cast<double>(e2 - 2);
    } else {
        Implied q;
        implied(best.x, best.o1, best.e1, best.o2, best.scale, q);
        best.match_s = std::max(1.0, std::floor(best.scale * q.half_a * 64.0)) / 64.0;
    }
    best.mismatch_s = best.match_s - best.x / 2.0;
    best.gap_open_s = -best.o1 / 2.0;
    best.gap_ext_s = (best.match_s - best.e1) / 2.0;
    best.gap_open2_s = -best.o2 / 2.0;
    best.gap_ext2_s = (best.match_s - best.e2) / 2.0;

    // every quantity above is a dyadic rational, so the round trip must be exact
    if ((best.match_s - best.mismatch_s) * 2 != best.x || best.gap_open_s * -2 != best.o1
            || best.match_s - best.gap_ext_s * 2 != best.e1
            || best.gap_open2_s * -2 != best.o2
            || best.match_s - best.gap_ext2_s * 2 != best.e2 || !(best.match_s > 0.0)
            || !(best.mismatch_s < 0.0) || !(best.gap_ext_s < 0.0) || !(best.gap_ext2_s < 0.0))
        throw std::logic_error("fit_two_piece_affine: scores do not reproduce penalties");

    return best;
}