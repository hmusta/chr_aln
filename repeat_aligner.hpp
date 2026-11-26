#pragma once

#include "chaining.hpp"
#include "cigar.hpp"

#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

#include <bindings/cpp/WFAligner.hpp>

Cigar repeat_aligner(wfa::WFAligner& aligner,
                     const std::string &query,
                     const std::string &target);

enum SeedType { MUM, MAM, MEM };

void call_seeds(std::string_view query,
                std::string_view query_rc,
                const SeqIndex &target_idx,
                std::string_view target,
                size_t min_length,
                const std::function<void(Ranges&&)> &callback,
                SeedType seed_type,
                SOffset qbegin = 0,
                SOffset qend = -1,
                SOffset qrcbegin = 0,
                SOffset qrcend = -1,
                SOffset tbegin = 0,
                SOffset tend = -1);

std::pair<Score, Cigar>
get_alignment(wfa::WFAligner& aligner,
                const ScoreModel &score_model,
                std::string_view query,
                std::string_view target,
                bool penalty_to_score = true,
                SOffset heuristics_length_cutoff = max_offset,
                Diag min_k = min_diag,
                Diag max_k = max_diag);

template <typename T, typename S>
inline std::optional<std::pair<Score, Cigar>>
hamming_distance(T query_begin,
                 T query_end,
                 S target_begin,
                 S target_end,
                 const ScoreModel &score_model,
                 const std::function<bool(Score, char, SOffset, SOffset)> &terminate = [](Score, char, SOffset, SOffset) { return false; }) {
    Offset qlen = std::distance(query_begin, query_end);
    Offset tlen = std::distance(target_begin, target_end);
    SOffset nmismatch = 0;
    Score local_score = 0;

    if (qlen != tlen)
        return std::nullopt;

    SOffset num = 0;
    char last_op = N_OP;

    Cigar local_cigar;

    for ( ; query_begin != query_end; ++query_begin, ++target_begin) {
        char cur_op = EQ_OP;
        if (*query_begin == 'N' || *target_begin == 'N') {
            cur_op = MATCH_OP;
        } else if (*query_begin != *target_begin) {
            cur_op = NEQ_OP;
        }
        if (cur_op != last_op) {
            if (num) {
                assert(last_op != N_OP);
                nmismatch += last_op == NEQ_OP ? num : 0;
                local_score += (last_op == NEQ_OP ? score_model.mismatch_s : score_model.match_s) * num;
                local_cigar.push(last_op, num);

                if (terminate(local_score, last_op, num, nmismatch))
                    return std::nullopt;

                num = 0;
            }
            last_op = cur_op;
        }
        ++num;
    }
    if (num) {
        assert(last_op != N_OP);
        nmismatch += last_op == NEQ_OP ? num : 0;
        local_score += (last_op == NEQ_OP ? score_model.mismatch_s : score_model.match_s) * num;
        local_cigar.push(last_op, num);

        if (terminate(local_score, last_op, num, nmismatch))
            return std::nullopt;
    }

    return std::make_pair(local_score, local_cigar);
}

inline std::optional<std::pair<Score, Cigar>>
hamming_distance(std::string_view query,
                 std::string_view target,
                 const ScoreModel &score_model,
                 const std::function<bool(Score, char, SOffset, SOffset)> &terminate = [](Score, char, SOffset, SOffset) { return false; }) {
    return hamming_distance(query.begin(), query.end(), target.begin(), target.end(),
                            score_model, terminate);
}

std::pair<Score, SOffset> place_indel(std::string_view query,
                                      std::string_view target,
                                      const ScoreModel &score_model);