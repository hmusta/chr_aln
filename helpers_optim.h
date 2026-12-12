#pragma once

#include <numeric>
#include <tuple>
#include <type_traits>

#include <cmath>

#include "helpers_math.h"

template <std::floating_point T, class F>
std::tuple<T, T, T, T> // {x_min, f(x_min), a, b}
brent_minimize(F&& f, T a, T b, T xtol = std::numeric_limits<T>::min()) {
    if (!(a < b) || !std::isfinite(b - a))
        throw std::invalid_argument("brent_minimize: need a < b, with b - a finite");

    if (!(xtol > 0.0))
        throw std::invalid_argument("brent_minimize: need xtol > 0");

    // The smallest relative step for which x +- tol1 always differs from x. Every
    // evaluation is then at a new point strictly inside (a, b), so the bracket shrinks on
    // each iteration and the loop terminates whatever f returns.
    const T rtol = std::numeric_limits<T>::epsilon();

    // 1 - 1/phi ≈ 0.381966
    const T cgold = (3 - std::sqrt(static_cast<T>(5))) / 2;

    // x: best point so far; w: second best; v: previous w
    T x = a + cgold * (b - a), w = x, v = x;
    T fx = f(x), fw = fx, fv = fx;
    T d = 0.0, e = 0.0; // d: current step, e: step before last

    for (;;) {
        const T xm = std::midpoint(a, b);
        const T tol1 = rtol * std::fabs(x) + xtol;
        const T tol2 = tol1 * 2;
        if (std::fabs(x - xm) <= tol2 - (b - a) / 2) // bracket small enough
            return { x, fx, a, b };

        bool golden = true;
        if (std::fabs(e) > tol1) {
            // parabola through (x,fx), (w,fw), (v,fv)
            T r = (x - w) * (fx - fv);
            T q = (x - v) * (fx - fw);
            T p = (x - v) * q - (x - w) * r;
            q = (q - r) * 2;
            if (q > 0.0) {
                p = -p;
            } else {
                q = -q;
            }

            const T etemp = e;
            e = d;
            // accept only if the step is inside (a,b) and less than half the step before
            // last
            if (std::fabs(p) < std::fabs(q * etemp / 2) && p > q * (a - x)
                && p < q * (b - x)) {
                d = p / q;
                const T u = x + d;
                // don't evaluate too close to an endpoint
                if (u - a < tol2 || b - u < tol2)
                    d = (xm - x >= 0.0) ? tol1 : -tol1;

                golden = false;
            }
        }

        if (golden) { // golden-section step into the larger subinterval
            e = (x >= xm) ? a - x : b - x;
            d = cgold * e;
        }

        const T u = (std::fabs(d) >= tol1) ? x + d : x + ((d >= 0.0) ? tol1 : -tol1);
        const T fu = f(u);

        if (fu <= fx) { // u is the new best point
            if (u >= x) {
                a = x;
            } else {
                b = x;
            }
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            if (u < x) {
                a = u;
            } else {
                b = u;
            }
            if (fu <= fw || w == x) {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u;
                fv = fu;
            }
        }
    }
}

template <std::floating_point T, typename F>
T bisect(F f, T lo, T hi, T tol = std::numeric_limits<T>::epsilon()) {
    T flo = f(lo);
    T fhi = f(hi);

    if (flo == 0)
        return lo;

    if (fhi == 0)
        return hi;

    assert(std::signbit(flo) != std::signbit(fhi));

    while (hi - lo > tol) {
        T mid = std::midpoint(lo, hi);
        T fmid = f(mid);
        if (fmid == 0)
            return mid;

        if (std::signbit(fmid) == std::signbit(flo)) {
            lo = mid;
            flo = fmid;
        } else {
            hi = mid;
        }
    }

    return std::midpoint(lo, hi);
}