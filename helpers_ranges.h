#pragma once

#include "helpers_defs.h"
#include "helpers_seq_enc.h"
#include "helpers_seq_index.h"

#include <iostream>
#include <string_view>
#include <tuple>
#include <vector>

#include <cassert>

inline char orientation_to_char(bool orientation) {
    static const char tab[] = { '+', '-' };
    return tab[orientation];
}

struct Ranges {
    Ranges(SOffset rb, SOffset re, bool ro, SOffset qb, SOffset qe, bool qo,
           SOffset lt = 0, SOffset rt = 0)
        : rbegin(rb), rend(re), rorientation(ro),
          qbegin(qb), qend(qe), qorientation(qo),
          left_trim(lt), right_trim(rt), entropy(0.0) {
        // set_entropy(std::string_view());
        assert_valid();
    }

    static_assert(std::is_same_v<SOffset, std::make_signed_t<SOffset>>);
    SOffset rbegin;
    SOffset rend;
    bool rorientation;
    SOffset qbegin;
    SOffset qend;
    bool qorientation;
    SOffset left_trim;
    SOffset right_trim;
    double entropy;

    void reverse_complement(SOffset query_size) {
        assert(query_size >= qbegin);
        assert(query_size >= qend);
        SOffset new_query_begin = query_size - qend;
        SOffset new_query_end = query_size - qbegin;
        qbegin = new_query_begin;
        qend = new_query_end;
        qorientation = !qorientation;
    }

    void set_entropy(const SeqIndex &idx, std::string_view seq) {
        entropy = -idx.get_l2prob(seq);
    }

    size_t size() const {
        assert_valid();
        return rend - rbegin;
    }

    Diag diag() const {
        assert_valid();
        return rend - qend;
    }

    void assert_valid(bool allow_empty = true) const {
        assert(!rorientation);
        assert(rbegin >= 0);
        assert(qbegin >= 0);
        assert(rbegin <= rend);
        assert(allow_empty || rbegin < rend);
        assert(qbegin <= qend);
        assert(allow_empty || qbegin < qend);
        assert(rend - rbegin == qend - qbegin);

        #ifdef NDEBUG
        std::ignore = allow_empty;
        #endif
    }

    void shift_start(size_t target_shift, size_t query_shift) {
        assert_valid();
        rbegin += target_shift;
        rend += target_shift;
        qbegin += query_shift;
        qend += query_shift;
        assert_valid();
    }

    void trim_prefix(size_t trim, bool allow_empty = true) {
        assert_valid();
        assert(trim <= size());
        if (trim > 0) {
            rbegin += trim;
            if (qorientation) {
                qend -= trim;
            } else {
                qbegin += trim;
            }
            assert_valid(allow_empty);
            left_trim += trim;
        }
    }

    void trim_suffix(size_t trim, bool allow_empty = true) {
        assert_valid();
        assert(trim <= size());
        if (trim > 0) {
            rend -= trim;
            if (qorientation) {
                qbegin += trim;
            } else {
                qend -= trim;
            }
            assert_valid(allow_empty);
            right_trim += trim;
        }
    }

    std::string_view get_seq_from_target(std::string_view target) const {
        assert_valid();
        assert(rbegin + size() <= target.size());
        return std::string_view(target.data() + rbegin, size());
    }

    std::string_view get_seq_from_query(std::string_view query,
                                        std::string_view query_rc,
                                        bool get_rc = false) const {
        assert_valid();
        assert(qorientation || qbegin + size() <= query.size());
        assert(!qorientation || static_cast<ssize_t>(query_rc.size()) >= qend);
        assert(!qorientation || query_rc.size() - qend + size() <= query_rc.size());
        return std::string_view(!qorientation || get_rc
                                        ? query.data() + qbegin
                                        : query_rc.data() + query_rc.size() - qend,
                                 size());
    }

    std::ostream& print(std::ostream &out) const {
        out << orientation_to_char(rorientation) << " "
            << rbegin + 1 << "-" << rend << "\t"
            << orientation_to_char(qorientation) << " "
            << qbegin + 1 << "-" << qend << "\t"
            << size() << "(" << left_trim << "," << right_trim << ")\t"
            << rend - qend;

        return out;
    }

    bool check_equal(std::string_view target,
                     std::string_view query,
                     std::string_view query_rc) const {
        assert_valid();
        std::string_view target_w = get_seq_from_target(target);
        std::string_view query_w = get_seq_from_query(query, query_rc);

        if (target_w != query_w) {
            std::cerr << "ERROR: invalid MUM\n";
            print(std::cerr) << "\n"
                             << target_w << "\n"
                             << query_w
                             << std::endl;
            return false;
        }

        return true;
    }
};

inline bool operator<(const Ranges &a, const Ranges &b) {
    // anchors for the same target interval: the forward ones first, by ascending query
    // position, then the reverse-complement ones, by descending query position
    if (std::tie(a.rend, a.rbegin, a.qorientation) != std::tie(b.rend, b.rbegin, b.qorientation))
        return std::tie(a.rend, a.rbegin, a.qorientation) < std::tie(b.rend, b.rbegin, b.qorientation);

    return !a.qorientation ? std::tie(a.qend, a.qbegin) < std::tie(b.qend, b.qbegin)
                           : std::tie(b.qbegin, b.qend) < std::tie(a.qbegin, a.qend);
}

inline bool operator==(const Ranges &a, const Ranges &b) {
    return std::tie(a.rbegin, a.rend, a.rorientation, a.qbegin, a.qend, a.qorientation)
            == std::tie(b.rbegin, b.rend, b.rorientation, b.qbegin, b.qend, b.qorientation);
}

inline std::ostream& operator<<(std::ostream &out, const Ranges &a) { return a.print(out); }

std::vector<Ranges> rc_ranges(const std::vector<Ranges>& mummer_ranges,
                              SOffset query_size);