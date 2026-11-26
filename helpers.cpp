#include "helpers.hpp"

#include <array>
#include <numeric>
#include <optional>
#include <unordered_map>

#include <cctype>

std::tuple<long double, long double, long double, long double, long double>
polylog_and_partial(long double ilogit_z, long double q, size_t l_s,
                    long double rel_tol = std::numeric_limits<long double>::epsilon()) {
    assert(l_s >= 1);
    assert(0.0 < q);
    assert(q <= 1.0);

    long double lq = std::log(q);
    long double llq = 0.0;

    long double zm1 = logit_minus_1(ilogit_z);
    long double z = logit(ilogit_z);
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



ScoreModel::ScoreModel(long double e_s, long double e_i, long double e, size_t L)
      : model_type(ModelType::GAP_LOG),
        gap_switch(L) {
    assert(e >= e_i);
    assert(e_i >= e_s);

    std::cout << "sub rate: " << e_s << " sub+short indel: " << e_i << " error: " << e << " L_s: " << L << std::endl;

    p = e;

    // long double ls = std::log(static_cast<long double>(alph_size));
    // long double ls_m1 = std::log(static_cast<long double>(alph_size - 1));


    long double r_short = (odds(e_i) - odds(e_s)) / (odds(e) - odds(e_s));
    assert(r_short >= 0.0);
    assert(r_short <= 1.0);

    long double r_long = 1.0 - r_short;
    long double l_s = L;

    auto get_error = [&](long double ilgtz, long double q) {
        auto [li, li_part, dli, dli_part, l_s_est] = polylog_and_partial(ilgtz, q, L);

        long double r_long_est = dli_part / dli;
        assert(r_long_est >= 0.0);
        assert(r_long_est <= 1.0);

        long double r_long_err = r_long_est - r_long;
        r_long_err = r_long_err * r_long_err;

        return std::make_pair(r_long_est, r_long_err);

        // long double l_s_err = l_s - l_s_est;
        // l_s_err = l_s_err * l_s_err;

        // return std::tuple(r_long_est, l_s_est, r_long_err, l_s_err);
    };

    auto get_params = [L,e,me=1.0-e,num=e-e_s,l2num=std::log2(e-e_s)](long double ilgtz, long double q) {
        auto [li, li_part, dli, dli_part, l_s_est] = polylog_and_partial(ilgtz, q, L);
        long double li_zm = dli * q;
        long double mean = li_zm / li;

        long double denom = num + mean * me;
        long double l2p_i = l2num - std::log2(denom);

        long double O = l2p_i - std::log2(li);
        assert(O <= 0.0);

        long double a = -logit(ilgtz);
        assert(a <= 0.0);

        long double b = std::log2(q);
        assert(b <= 0.0);

        return std::make_tuple(O, a, b, l2p_i, mean);
    };

    auto get_q = [&](double z) { return std::exp2(-z / l_s); };

    // long double q = 0.9;
    long double ilgtz = 0.75;
    long double err = std::numeric_limits<double>::max();
    // long double z = logit(ilogit_z);
    // long double q = get_q(z);
    // long double z_err = std::numeric_limits<double>::max();
    // // long double q_err = std::numeric_limits<double>::max();
    // // auto [r_long_est, l_s_est, r_err, l_err] = get_error(ilgtz, q);
    // auto [r_long_est, err] = get_error(ilgtz, q);
    // long double err = r_err + l_err;
    // long double err = r_
    constexpr long double etol = std::numeric_limits<long double>::epsilon();
    // long double ilgtz_a = 0.5;
    // long double ilgtz_b = 1.0;
    // // long double q_a = 0.0;
    // // long double q_b = 1.0;
    long double _ = 0;
    long double __ = 0;

    std::tie(ilgtz, err, _, __) = brent_minimize(
        [&](double ilgtz) { return get_error(ilgtz, get_q(logit(ilgtz))).second; },
        0.5L, 1.0L, etol
    );

    long double q = get_q(logit(ilgtz));

    auto print_fit = [&](bool init = false) {
        // assert(ilgtz_a >= 0.5);
        // assert(ilgtz_b <= 1.0);
        assert(ilgtz > 0.5);
        assert(ilgtz < 1.0);
        // assert(ilgtz >= ilgtz_a);
        // assert(ilgtz <= ilgtz_b);

        long double z = logit(ilgtz);
        assert(z > 0.0);

        long double q = get_q(z);
        // assert(q_a >= 0.0);
        // assert(q_b <= 1.0);
        assert(q > 0.0);
        assert(q < 1.0);
        // assert(q >= q_a);
        // assert(q <= q_b);

        std::cerr << (!init ? "Fit: " : "Init: ")
                  << "z: " << z << " ";
        // if (!init)
        //     std::cerr << "(" << logit(ilgtz_a) << "," << logit(ilgtz_b) << ") ";

        std::cerr << "log2q: " << std::log2(q) << " ";
        // if (!init)
        //     std::cerr << "(" << std::log(q_a) << "," << std::log(q_b) << ") ";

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

    print_fit(true);



    // while ((q_a < q_b || ilgtz_a < ilgtz_b) && err > etol) {
    // while (ilgtz_a < ilgtz_b && err > etol) {
    //     // first, fit z given q
    //     if (ilgtz_a < ilgtz_b) {
    //         long double old_ilgtz = ilgtz;
    //         std::tie(ilgtz, err, _, __) = brent_minimize(
    //             [&](double ilgtz) {
    //                 auto [_,__,r_err,l_err] = get_error(ilgtz, q);
    //                 return r_err + l_err;
    //             },
    //             ilgtz_a, ilgtz_b,
    //             etol
    //         );

    //         std::tie(r_long_est, l_s_est, r_err, l_err) = get_error(ilgtz, q);
    //         z_err = std::abs(ilgtz - old_ilgtz);
    //         print_fit(true);
    //     }

    //     // if (q_a < q_b) {
    //     //     // then fit q given z
    //     //     long double old_q = q;
    //     //     std::tie(q, err, _, __) = brent_minimize(
    //     //         [&](double q) {
    //     //             auto [_,__,r_err,l_err] = get_error(ilgtz, q);
    //     //             return r_err + l_err;
    //     //         },
    //     //         q_a, q_b,
    //     //         etol
    //     //     );
    //     //     std::tie(r_long_est, l_s_est, r_err, l_err) = get_error(ilgtz, q);
    //     //     q_err = std::abs(q - old_q);
    //     //     print_fit(true);
    //     // }
    // }

    long double mean;
    long double l2p_i;
    std::tie(O, a, b, l2p_i, mean) = get_params(ilgtz, q);
    long double lp_i = l2p_i * M_LN2;

    long double lp_i_c = log1mexp(lp_i);
    long double l2p_i_c = lp_i_c / M_LN2;
    long double l2s_m1 = std::log2(static_cast<long double>(alph_size - 1));
    // long double l2s = std::log2(static_cast<long double>(alph_size));
    // M = l2s + (std::log1p(-e_s) + lp_i_c) / M_LN2;
    // X = std::log2(e_s) + l2s + (lp_i_c - ls_m1) / M_LN2;
    M = l2p_i_c + std::log1p(-e_s) / M_LN2;
    X = std::log2(e_s) - l2s_m1 + l2p_i_c;

    std::cout << "P(I) = " << std::exp2(l2p_i) << " 1-P(I) = " << std::exp2(l2p_i_c) << " E[L]: " << mean
              << "\nraw"
              << "\tM = " << M
            //   << "\tM1 = " << M - seq_l2prob("A")
              << "\tX = " << X
            //   << "\tX1 = " << X - seq_l2prob("A")
              << "\tO = " << O << "\tE_1(log term) = " << a << "\tE_2(lin term) = " << b
            //   << "\nscaled"
            //   << "\tM = 1.0\t\tX = " << X/M << "\tO = " << O/M << "\tE_1(log term) = " << a/M << "\tE_2(lin term) = " << b/M
              << std::endl;

    // assert(M - seq_l2prob("A") > 0);
    // assert(X - seq_l2prob("A") < 0);
    assert(M > X);
    assert(O <= 0);
    assert(a <= 0);
    assert(b <= 0);
}

const std::array<std::string, 5> ScoreModel::model_type_str {
        "Edit distance", "Gap linear", "Gap affine", "2-piece gap affine", "Log gap"
    };

static_assert((1llu << (sizeof(unsigned char) * 8)) == 256);
static std::array<unsigned char, 256> RC_MAP = []() {
    std::array<unsigned char, 256> rc_map;

    // by default, the identity map
    std::iota(rc_map.begin(), rc_map.end(), 0);

    rc_map['A'] = 'T';
    rc_map['a'] = 't';
    rc_map['T'] = 'A';
    rc_map['t'] = 'a';

    rc_map['G'] = 'C';
    rc_map['g'] = 'c';
    rc_map['C'] = 'G';
    rc_map['c'] = 'g';

    // A or G <-> T or C
    rc_map['R'] = 'Y';
    rc_map['r'] = 'y';
    rc_map['Y'] = 'R';
    rc_map['y'] = 'r';

    // G or T <-> C or A
    rc_map['K'] = 'M';
    rc_map['k'] = 'm';
    rc_map['M'] = 'K';
    rc_map['m'] = 'k';

    // C or G or T <-> G or C or A
    rc_map['B'] = 'V';
    rc_map['b'] = 'v';
    rc_map['V'] = 'B';
    rc_map['v'] = 'b';

    // A or G or T <-> T or C or A
    rc_map['D'] = 'H';
    rc_map['d'] = 'h';
    rc_map['H'] = 'D';
    rc_map['h'] = 'd';

    // all others should be the identity, but double-check the remaining characters
    assert(rc_map['N'] == 'N');
    assert(rc_map['n'] == 'n');

    // G or C <-> C or G
    assert(rc_map['S'] == 'S');
    assert(rc_map['s'] == 's');

    // A or T <-> T or A
    assert(rc_map['W'] == 'W');
    assert(rc_map['w'] == 'w');

    return rc_map;
}();

std::string reverse_complement(std::string_view fw) {
    assert(std::all_of(fw.begin(), fw.end(), [](unsigned char c) { return c == std::toupper(c); }));

    std::string rc;
    rc.reserve(fw.size());
    std::transform(fw.rbegin(), fw.rend(), std::back_inserter(rc),
                   [](unsigned char c) { return RC_MAP[c]; });
    return rc;
}

bool is_reverse_complement(std::string_view fw, std::string_view rc) {
    return std::equal(fw.rbegin(), fw.rend(), rc.begin(), rc.end(), [](unsigned char f, unsigned char r) {
        assert(f == std::toupper(f));
        assert(r == std::toupper(r));
        return f == RC_MAP[r];
    });
}

std::vector<Ranges> rc_ranges(const std::vector<Ranges>& mummer_ranges,
                              SOffset query_size) {
    std::vector<Ranges> rc_mummer_ranges = mummer_ranges;
    for (auto &mum : rc_mummer_ranges) {
        mum.reverse_complement(query_size);
    }

    return rc_mummer_ranges;
}
