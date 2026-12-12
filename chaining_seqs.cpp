#include "chaining.hpp"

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

template <bool is_close>
std::tuple<bool, std::string_view, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_switch(std::string_view target,
                        std::string_view query,
                        std::string_view query_rc,
                        const std::vector<Ranges>& ranges,
                        size_t i_prev,
                        size_t i_start,
                        size_t i_end,
                        size_t i_next) {
    if (i_next == nidx)
        i_next = ranges.size();

    assert(i_prev < ranges.size());
    assert(i_start < ranges.size());
    assert(i_end < ranges.size());
    assert(i_next <= ranges.size());
    assert(!is_close || i_next < ranges.size());

    const auto& [rbegin_prev, rend_prev, rorientation_prev, qbegin_prev, qend_prev, qorientation_prev, left_trim_prev,
                 right_trim_prev, entropy_prev] = ranges[i_prev];
    const auto& [rbegin_start, rend_start, rorientation_start, qbegin_start, qend_start, qorientation_start, left_trim_start,
                 right_trim_start, entropy_start] = ranges[i_start];
    const auto& [rbegin_end, rend_end, rorientation_end, qbegin_end, qend_end, qorientation_end, left_trim_end,
                 right_trim_end, entropy_end] = ranges[i_end];

    assert(qorientation_prev != qorientation_start);

    const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation, left_trim,
                 right_trim, entropy] = ranges[!is_close ? i_start : i_next];

    SOffset mum_length = rend - rbegin;
    SOffset target_begin;
    SOffset target_end;

    if constexpr (!is_close) {
        target_begin = rend_prev;
        target_end = std::max(rbegin, rend_prev);
    } else {
        assert(qorientation_end != qorientation);
        target_begin = std::min(rend_end, rbegin);
        target_end = rbegin;
    }

    assert(target_begin <= target_end);

    std::string_view target_w = target.substr(target_begin, target_end - target_begin);

    std::string_view query_w;
    std::string_view query_rc_w;

    SOffset inv_earliest_qbegin = qend_prev;
    SOffset inv_latest_qbegin = std::max(qbegin_end, qend_prev);
    assert(inv_earliest_qbegin <= inv_latest_qbegin);

    SOffset inv_earliest_qend;
    SOffset inv_latest_qend;
    SOffset query_begin;

    // if there's an overlap, forward takes priority
    if constexpr (!is_close) {
        if (i_next < ranges.size()) {
            const auto& [rbegin_next, rend_next, rorientation_next, qbegin_next, qend_next, qorientation_next, left_trim_next,
                         right_trim_next, entropy_next] = ranges[i_next];
            assert(qorientation_end != qorientation_next);
            // assert(rend_end <= rbegin_next);
            // assert(qend_start <= qbegin_next);
            // assert(rbegin_end < rbegin_next && rend_end < rend_next);
            // assert(qbegin_start < qbegin_next && qend_start < qend_next);
            inv_earliest_qend = std::min(qend_start, qbegin_next);
            assert(inv_latest_qbegin < inv_earliest_qend);

            inv_latest_qend = qbegin_next;
        } else {
            inv_earliest_qend = qend_start;
            assert(inv_latest_qbegin < inv_earliest_qend);

            inv_latest_qend = inv_earliest_qend;
        }
        assert(inv_earliest_qend <= inv_latest_qend);

        query_rc_w = query_rc.substr(query_rc.size() - inv_latest_qend, inv_latest_qend - inv_earliest_qend);

        query_w = query.substr(inv_earliest_qbegin, inv_latest_qbegin - inv_earliest_qbegin);
        query_begin = inv_earliest_qbegin;
    } else {
        const auto& [rbegin_next, rend_next, rorientation_next, qbegin_next, qend_next, qorientation_next, left_trim_next,
                     right_trim_next, entropy_next] = ranges[i_next];
        assert(qorientation_end != qorientation_next);

        inv_earliest_qend = std::min(qend_start, qbegin_next);
        assert(inv_latest_qbegin < inv_earliest_qend);

        inv_latest_qend = qbegin_next;
        assert(inv_earliest_qend <= inv_latest_qend);

        query_rc_w = query.substr(inv_earliest_qend, inv_latest_qend - inv_earliest_qend);

        query_w = query_rc.substr(query_rc.size() - inv_latest_qbegin, inv_latest_qbegin - inv_earliest_qbegin);
        query_begin = inv_earliest_qend;
    }

    SOffset o1 = rend - std::max(rbegin, target_begin);
    SOffset o2 = qend - std::max(qbegin, query_begin);
    SOffset overlap = std::min(o1, o2);

    return std::make_tuple(!qorientation,
                           query_w, query_rc_w,
                           target_w,
                           mum_length,
                           query_begin, target_begin,
                           overlap);
}

template std::tuple<bool, std::string_view, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_switch<false>(std::string_view,
                        std::string_view,
                        std::string_view,
                        const std::vector<Ranges>&,
                        size_t,
                        size_t,
                        size_t,
                        size_t);
template std::tuple<bool, std::string_view, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_switch<true>(std::string_view,
                        std::string_view,
                        std::string_view,
                        const std::vector<Ranges>&,
                        size_t,
                        size_t,
                        size_t,
                        size_t);