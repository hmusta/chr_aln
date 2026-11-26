#pragma once

#include <algorithm>
#include <iterator>
#include <type_traits>

#include <cmath>

template <std::floating_point T>
inline T logsumexp(T a, T b) {
    if (a < b)
        std::swap(a, b); // a is the max

    if (!std::isfinite(a))
        return a; // both -inf (or a +inf present); avoids inf - inf = NaN

    return a + std::log1p(std::exp(b - a));
}

template <std::input_iterator It, std::floating_point T = std::iter_value_t<It>>
inline T logsumexp(It begin, It end) {
    if (begin == end)
        return -std::numeric_limits<T>::infinity(); // log of an empty sum

    auto max_it = std::max_element(begin, end);
    T m = *max_it;
    if (!std::isfinite(m))
        return m; // all -inf (or a +inf present); avoids inf - inf = NaN

    T sum = 0;
    for (auto it = begin; it != end; ++it) {
        if (it != max_it)
            sum += std::exp(*it - m);
    }

    return m + std::log1p(sum);
}

template <std::floating_point T>
inline T log1mexp(T x) {        // log(1 - exp(x)), x < 0
    return x > -std::numbers::ln2_v<T> ? std::log(-std::expm1(x))
                                       : std::log1p(-std::exp(x));
}

template <std::floating_point T>
inline T odds(T p) { return p / (static_cast<T>(1) - p); }

namespace detail {

// σ(1) = e/(1+e) as a non-overlapping sum of doubles, each term being what is left of
// σ(1) after the previous ones, rounded to nearest. Five terms are good to ~1e-83,
// enough to split σ(1) into two parts in any binary format up to binary128.
inline constexpr double sigmoid_1_terms[] = {
    0x1.764d4f5d5a2bdp-1,   -0x1.35dae23bc734ap-56,  0x1.1a74f9932bd06p-112,
    -0x1.052cb7da4c681p-166, 0x1.02d892eebe336p-220,
};

// σ(1) = hi + lo, where hi is σ(1) rounded to T and lo is σ(1) - hi rounded to T
template <std::floating_point T>
constexpr std::pair<T, T> split_sigmoid_1() {
    static_assert(std::numeric_limits<T>::is_iec559);
    static_assert(std::numeric_limits<T>::digits <= 113);
    using W = std::common_type_t<T, double>;

    W sum = 0;
    for (double term : sigmoid_1_terms)
        sum += term;

    T hi = static_cast<T>(sum);

    // every addition here is exact until the terms drop below the precision of lo
    W lo = -static_cast<W>(hi);
    for (double term : sigmoid_1_terms)
        lo += term;

    return { hi, static_cast<T>(lo) };
}

template <std::floating_point T>
inline constexpr std::pair<T, T> sigmoid_1 = split_sigmoid_1<T>();

// Smallest integer n such that the truncation error of the asymptotic series used in
// digamma(), which is bounded by its first omitted term |B_22| / (22 x^22) ~ 281 / x^22,
// is well below the epsilon of T for all x >= n.
// Gives 4 (float), 9 (double), 12 (x87 long double), 54 (binary128).
template <std::floating_point T>
constexpr T digamma_asymptotic_min() {
    constexpr T first_omitted = 282;
    constexpr T safety = 64;
    T n = 2;
    for (;; ++n) {
        T n2 = n * n;
        T n4 = n2 * n2;
        T n8 = n4 * n4;
        T n22 = n8 * n8 * n4 * n2;
        if (n22 * std::numeric_limits<T>::epsilon() > first_omitted * safety)
            return n;
    }
}

} // namespace detail

template <std::floating_point T>
inline T logit(T p) {
    // logit(p) = log(p/(1-p)) = log1p((2p-1)/(1-p))
    if (p >= 0.5) {
        return std::log1p((p * 2 - 1) / (1 - p));
    } else {
        // logit(p) = -logit(1-p) = -log1p((1-2p)/p)
        return -std::log1p((1 - p * 2) / p);
    }
}

template <std::floating_point T>
inline T logit_minus_1(T p) {
    // logit(p) <= 0 here, so subtracting 1 doesn't cancel
    if (p < 0.5)
        return logit(p) - 1;

    // logit(p) - 1 = log1p((p - q) / (q * (1 - p))), where q = σ(1)
    constexpr T q_hi = detail::sigmoid_1<T>.first;
    constexpr T q_lo = detail::sigmoid_1<T>.second;
    T d = (p - q_hi) - q_lo; // p - σ(1) to full relative precision
    return std::log1p(d / (q_hi * (1 - p)));
}

// Digamma function psi(x) = d/dx log(Gamma(x)).
//
// Special values:
//   psi(NaN) = NaN, psi(+inf) = +inf, psi(-inf) = NaN,
//   psi(+0) = -inf, psi(-0) = +inf, psi(-n) = NaN for n = 1, 2, ...
//
// Absolute error is a few ulp of max(1, |psi(x)|). Relative error is not controlled near
// the zeros of psi (x ~ 1.4616321 and one in each interval (-n - 1, -n)).
template <std::floating_point T>
T digamma(T x) {
    if (std::isnan(x))
        return x;

    if (std::isinf(x))
        return x > 0 ? x : std::numeric_limits<T>::quiet_NaN();

    if (x == 0)
        return std::copysign(std::numeric_limits<T>::infinity(), -x);

    T result = 0;

    if (x < 0) {
        // Reflection: psi(x) = psi(1 - x) - pi * cot(pi * x).
        // cot has period 1, so reduce to r in [-1/2, 1/2] first (this is exact).
        T r = x - std::round(x);
        if (r == 0)
            return std::numeric_limits<T>::quiet_NaN();

        // at |r| == 1/2, tan() is huge but finite and this term correctly vanishes
        result = -std::numbers::pi_v<T> / std::tan(std::numbers::pi_v<T> * r);
        x = 1 - x;
    }

    // Recurrence: psi(x) = psi(x + 1) - 1 / x.
    static constexpr T x_min = detail::digamma_asymptotic_min<T>();
    while (x < x_min) {
        result -= 1 / x;
        x += 1;
    }

    // Asymptotic series:
    // psi(x) ~ log(x) - 1 / (2 x) - sum_{n >= 1} B_{2n} / (2n x^{2n}),
    // evaluated in y = 1 / x^2 up to n = 10.
    T y = 1 / (x * x);
    T series = y * (T(1) / 12
             - y * (T(1) / 120
             - y * (T(1) / 252
             - y * (T(1) / 240
             - y * (T(1) / 132
             - y * (T(691) / 32760
             - y * (T(1) / 12
             - y * (T(3617) / 8160
             - y * (T(43867) / 14364
             - y * (T(174611) / 6600))))))))));

    return result + std::log(x) - 1 / (2 * x) - series;
}