#include "chaining.hpp"
#include "cigar.hpp"
#include "helpers.hpp"
#include "readers.hpp"
#include "repeat_aligner.hpp"
#include "wfa_main.hpp"
#include "wfa_switch.hpp"

#ifdef PROFILING
#include "profiler.hpp"
#endif

#include <algorithm>
#include <fstream>
#include <functional>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <cassert>
#include <cstdint>
#include <omp.h>

#include <progress_bar.hpp>

int main(int argc, char** argv) {
    if (argc <= 6) {
        std::cerr << "Usage: chr_aln REF.fa QRY.fa MUMMER.out NTHREADS CHECK_INVERSIONS CHAIN_OUT.out [CHAIN_QRY_RC] [ACCURATE_MODE]"
                  << std::endl;
        return 1;
    }

    #ifdef PROFILING
    auto profile_flusher = start_profiler_flusher();
    #endif

    std::cout << "Parsing sequences\n";
    assert(argc > 1);
    std::ifstream fint(argv[1]);
    auto [target, theader] = read_fasta(fint);
    fint.close();
    SeqIndex target_idx(target);

    assert(argc > 2);
    std::ifstream finq(argv[2]);
    auto [query, qheader] = read_fasta(finq);
    finq.close();
    SeqIndex query_idx(query);

    std::cout << std::endl;

    Diag target_diag = static_cast<ssize_t>(target.size()) - static_cast<ssize_t>(query.size());

    // ScoreModel score_model(1, -9, -16, -2, -41, -1, -82, 0);
    // ScoreModel score_model(0.005, 0.007, 0.02, 26);

    double exp_mismatch_frac_between_mum_bp = 0.01;
    SOffset max_gap = max_offset;

    // TODO: don't hard-code this!
    SOffset k = 31;

    wfa::WFAligner::MemoryModel heuristics_model = wfa::WFAligner::MemoryLow;
    wfa::WFAligner::MemoryModel main_model = wfa::WFAligner::MemoryUltralow;

    // std::cout << score_model << std::endl;

    /* Setting heuristics */
    // SOffset max_dist = std::numeric_limits<SOffset>::max();
    SOffset max_dist = 50;
    SOffset min_wavefront_length = 10;
    UDiag max_diag_diff = std::numeric_limits<UDiag>::max();

    size_t long_seq_length_cutoff = 100000;
    // size_t long_seq_length_cutoff = std::numeric_limits<SOffset>::max();

    SOffset heuristics_length_cutoff = long_seq_length_cutoff;
    SOffset reseed_length_cutoff = long_seq_length_cutoff / 10;
    // SOffset heuristics_length_cutoff = std::numeric_limits<SOffset>::max();

    if (max_dist < std::numeric_limits<SOffset>::max()) {
        max_diag_diff = std::numeric_limits<UDiag>::max();
    }

    if (max_diag_diff < std::numeric_limits<UDiag>::max()
        || max_dist < std::numeric_limits<SOffset>::max()) {
        std::cout << "Heuristics"
                  << "\tActivation min. length: " << heuristics_length_cutoff
                  << "\tMax diag diff: " << max_diag_diff << "\tMax dist: " << max_dist
                  << std::endl;
    }

    Offset long_indel_cutoff = 25;

    auto query_rc = reverse_complement(query);
    SeqIndex query_rc_idx(query_rc);

    std::cout << "Aligning: " << theader << " " << target.size() << " -> " << qheader
              << " " << query.size() << "\t" << target_diag << "\n\n";

    assert(argc > 4);
    int nthreads = std::atoi(argv[4]);
    int nthreads_chaining = nthreads;

    // Feature toggles
    assert(argc > 5);
    bool check_inversions = std::atoi(argv[5]);

    assert(argc > 6);
    std::string chain_out(argv[6]);

    bool check_rc = false;
    if (argc > 7) {
        check_rc = std::atoi(argv[7]);
    }

    bool force_less_heuristics = false;
    if (argc > 8) {
        force_less_heuristics = std::atoi(argv[8]);
    }

    auto check_if_heuristics = [&force_less_heuristics,
                                &heuristics_length_cutoff](SOffset qlen, SOffset tlen) -> bool {
        return !force_less_heuristics && (qlen + tlen > heuristics_length_cutoff);
    };
    auto check_if_reseed_heuristics = [&force_less_heuristics,
                                &reseed_length_cutoff](SOffset qlen, SOffset tlen) -> bool {
        return !force_less_heuristics && (qlen + tlen > reseed_length_cutoff);
    };

    std::cout << "Parsing MUMmer\n";
    assert(argc > 3);
    std::ifstream finn(argv[3]);

    auto mummer_ranges = read_mummer(finn, target_idx, theader, query, qheader, query_rc, k);
    finn.close();

    auto [min_mum_length, total_mum_length] = std::accumulate(
            mummer_ranges.begin(), mummer_ranges.end(),
            std::make_pair<SOffset, SOffset>(std::numeric_limits<SOffset>::max(), 0),
            [](auto&& acc, const auto& range) {
                const auto& [rbegin, rend, rrc, qbegin, qend, qrc, left_trim, right_trim, entropy]
                        = range;
                assert(rend >= rbegin);
                assert(rend - rbegin == qend - qbegin);
                SOffset mum_length = rend - rbegin;
                acc.first = std::min(acc.first, mum_length);
                acc.second += mum_length;
                return acc;
            });

    std::cout << "Min. MUM length: " << min_mum_length << "\tAvg. MUM length: "
              << static_cast<double>(total_mum_length) / mummer_ranges.size() << "\n\n";

    if (min_mum_length < k) {
        throw std::runtime_error("Min. MUM length too short");
    }

    ScoreModel score_model_log(0.005, 0.007, 0.02, 26);
    ChainScoreModel chain_score_model(score_model_log, min_mum_length, max_gap);
    std::cout << chain_score_model << "\n\n";

    ScoreModel score_model = ScoreModel::get_model_from_gaplog(chain_score_model.get_connection_score_model(0.005, 0.007, 0.02, 26));
    std::cout << score_model << "\n" << std::endl;

    // TODO: handle later
    assert(score_model.inv_ext_p == 0);
    assert(score_model.inv_ext_s == 0);
    if (score_model.inv_ext_s != 0 || score_model.inv_ext_p != 0) {
        throw std::runtime_error("Non-zero inversion extension not supported yet");
    }

    ChainScoreModel local_chain_score_model = min_mum_length != k
        ? ChainScoreModel(score_model_log, k, max_gap)
        : chain_score_model;

    if (min_mum_length != k)
        std::cout << local_chain_score_model << "\n\n";

    bool is_rc = false;

    std::cout << "Chaining " << mummer_ranges.size() << " MUMs\n";
    auto [best_chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, mummer_ranges, chain_score_model,
                           check_inversions, nthreads_chaining,
                           true /* show_progress */);

    if (check_rc) {
        auto rc_mummer_ranges = rc_ranges(mummer_ranges, query.size());
        std::cout << "Chaining " << rc_mummer_ranges.size() << " rev-comp MUMs\n";
        auto [best_chain_rc, chain_score_rc]
                = chain_ranges(target_idx, query_rc_idx, query_idx, target, query_rc, query, rc_mummer_ranges, chain_score_model,
                               check_inversions, nthreads_chaining,
                               true /* show_progress */);

        if (best_chain_rc.size() && chain_score_rc > chain_score) {
            std::cout << "Best chain is on rev-comp of query: " << chain_score_rc << " > "
                    << chain_score << "\n";
            is_rc = true;
            std::swap(query_rc, query);
            std::swap(query_rc_idx, query_idx);
            std::swap(chain_score_rc, chain_score);
            std::swap(best_chain_rc, best_chain);
            std::swap(rc_mummer_ranges, mummer_ranges);
        }
    }

    if (best_chain.empty()) {
        std::cout << "No alignment\n";
        return 0;
    }

    auto [inv_starts, inv_ends] = compute_invs(target, query, query_rc, best_chain);

    auto print = [&]() {
        std::ofstream chain_fout(chain_out);
        if (chain_fout) {
            print_chain(chain_fout, theader, target, qheader, query, best_chain, chain_score);
        } else {
            std::cerr << "ERROR: unable to open " << chain_out << " for writing" << std::endl;
            throw std::runtime_error("Failed to open chain output file");
        }
    };

    print();

    reseed_large_gaps(target_idx, query_idx, query_rc_idx,
                      local_chain_score_model,
                      best_chain,
                      inv_starts, inv_ends,
                      k,
                    //   check_if_heuristics,
                      check_if_reseed_heuristics,
                    //   max_gap,
                      exp_mismatch_frac_between_mum_bp,
                      check_inversions, nthreads_chaining,
                      true /* show_progress */,
                      false /* show_progress_per_chaining */);

    auto init_storage = [&]() {
        return std::make_tuple(std::vector<std::tuple<int64_t, uint64_t, uint64_t>>(
                                       best_chain.size()),
                               std::vector<Cigar>(best_chain.size()),
                               std::vector<Score>(best_chain.size()),
                               std::vector<int64_t>(best_chain.size()),
                               std::vector<int64_t>(best_chain.size()),
                               std::vector<int64_t>(best_chain.size()),
                               std::vector<int64_t>(best_chain.size()),
                               std::vector<int64_t>(best_chain.size()),
                               std::vector<int64_t>(best_chain.size()),
                               std::vector<std::vector<Ranges>>(best_chain.size()));
    };

    auto [longest_gaps, cigar_parts, scores, identities, matches, inverted, inverted_r, nref, nquery,
          extra_seeds] = init_storage();

    assert(longest_gaps.size() == best_chain.size());
    assert(cigar_parts.size() == best_chain.size());
    assert(scores.size() == best_chain.size());
    assert(identities.size() == best_chain.size());
    assert(matches.size() == best_chain.size());
    assert(inverted.size() == best_chain.size());
    assert(inverted_r.size() == best_chain.size());
    assert(nref.size() == best_chain.size());
    assert(nquery.size() == best_chain.size());
    assert(extra_seeds.size() == best_chain.size());

    assert(best_chain.size() > 2);
    print();

    auto [max_diag, target_abs_diag]
            = compute_diag(target, query, query_rc, best_chain, inv_starts, inv_ends);
    std::cout << "Max diag: " << max_diag << " / " << target_abs_diag << "\t("
              << (target_abs_diag == target_diag ? '+' : '-')
              << ")\n";

    // first pass: handle SNVs and short mismatch regions
    // prefer all mismatches if X * mismatch_p <= 2(gap_open_p + gap_ext_p)
    double larger_gap_cutoff = static_cast<double>(score_model.get_gap_penalty(1) * 2) / score_model.mismatch_p;
    std::cout << "Use Hamming distance for sequences with fewer than " << larger_gap_cutoff << " mismatches\n";
    std::vector<size_t> larger_gaps;
    size_t nrconsumed = 0;
    size_t nqconsumed = 0;
    size_t prealigned = 0;
    for (size_t i = 1; i < best_chain.size(); ++i) {
        Cigar& local_cigar = cigar_parts[i];
        Score& local_score = scores[i];
        bool qorientation_last = best_chain[i - 1].qorientation;
        bool qorientation = best_chain[i].qorientation;

        if (qorientation == qorientation_last) {
            auto [qorientation_last, query_w, target_w, mum_length, qi, ti, exact_match_length]
                    = extract_gap_seqs_continue(target, query, query_rc, best_chain, i);

            auto score_cigar_opt = hamming_distance(
                query_w, target_w, score_model,
                [&](Score, char, SOffset, SOffset nmismatch) { return nmismatch >= larger_gap_cutoff; }
            );

            if (score_cigar_opt) {
                local_score = score_cigar_opt->first;
                local_cigar = std::move(score_cigar_opt->second);
            } else {
                larger_gaps.emplace_back(i);
                continue;
            }

            // if (query_w.size() != target_w.size()) {
            //     larger_gaps.emplace_back(i);
            //     continue;
            // }

            SOffset qlen = query_w.size();
            SOffset rlen = target_w.size();
            // SOffset num = 0;
            // SOffset nmismatch = 0;
            // char last_op = N_OP;
            // for (size_t j = 0; j < query_w.size(); ++j) {
            //     char cur_op = EQ_OP;
            //     if (query_w[j] == 'N' || target_w[j] == 'N') {
            //         cur_op = MATCH_OP;
            //     } else if (query_w[j] != target_w[j]) {
            //         cur_op = NEQ_OP;
            //     }
            //     if (cur_op != last_op) {
            //         if (num) {
            //             assert(last_op != N_OP);
            //             nmismatch += last_op == NEQ_OP ? num : 0;
            //             if (nmismatch >= larger_gap_cutoff) {
            //                 num = 0;
            //                 break;
            //             }
            //             local_score += (last_op == NEQ_OP ? score_model.mismatch_s : score_model.match_s) * num;
            //             local_cigar.push(last_op, num);
            //             num = 0;
            //         }
            //         last_op = cur_op;
            //     }
            //     ++num;
            // }
            // if (num) {
            //     assert(last_op != N_OP);
            //     nmismatch += last_op == NEQ_OP ? num : 0;
            //     local_score += (last_op == NEQ_OP ? score_model.mismatch_s : score_model.match_s) * num;
            //     local_cigar.push(last_op, num);
            // }
            // if (nmismatch >= larger_gap_cutoff) {
            //     local_score = 0;
            //     local_cigar.clear();
            //     larger_gaps.emplace_back(i);
            //     continue;
            // }

            if (exact_match_length) {
                local_score += exact_match_length * score_model.match_s;
                local_cigar.push(EQ_OP, exact_match_length);

                if (qorientation) {
                    local_score += score_model.inv_ext_s * exact_match_length;
                }
            }

            if (qorientation) {
                inverted[i] += exact_match_length + qlen;
                inverted_r[i] += exact_match_length + rlen;
            }

            nref[i] = exact_match_length + rlen;
            nquery[i] = exact_match_length + qlen;
            nrconsumed += nref[i];
            nqconsumed += nquery[i];
            ++prealigned;
        } else if (!qorientation_last) {
            larger_gaps.emplace_back(i);
        }
    }

    std::cout << "Pre-aligned " << prealigned << " / " << best_chain.size() << " regions\n";

    assert(target.size() >= nrconsumed);
    assert(query.size() >= nqconsumed);
    ProgressBar progress_bar(query.size() + target.size() - nrconsumed - nqconsumed, "Global alignment");
    std::mutex mu;

    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    for (size_t j = 0; j < larger_gaps.size(); ++j) {
        size_t i = larger_gaps[j];
        assert(i);

        Cigar& local_cigar = cigar_parts[i];
        Score& local_score = scores[i];
        auto& [gap_length, gap_pos_r, gap_pos_q] = longest_gaps[i];

        bool qorientation = best_chain[i].qorientation;

        auto run_continue = [&](bool qorientation_last, std::string_view query_w,
                                std::string_view target_w, SOffset mum_length, SOffset qi,
                                SOffset ti, SOffset exact_match_length) {
            assert(qorientation == qorientation_last);

            if (query_w.empty() && target_w.empty())
                return;

            size_t skipped = 0;
            assert(local_cigar.empty());
            while (query_w.size() && target_w.size()) {
                size_t skip_N = std::mismatch(query_w.begin(), query_w.end(), target_w.begin(), target_w.end(),
                                              [](char q, char t) { return q == 'N' || t == 'N'; }).first - query_w.begin();

                if (skip_N) {
                    query_w.remove_prefix(skip_N);
                    target_w.remove_prefix(skip_N);
                    qi += skip_N;
                    ti += skip_N;
                    local_cigar.push(MATCH_OP, skip_N);
                    skipped += skip_N;
                }

                size_t front_eq = std::mismatch(query_w.begin(), query_w.end(), target_w.begin(), target_w.end(),
                                                [](char q, char t) { return q == t && q != 'N' && t != 'N'; }).first - query_w.begin();
                if (front_eq) {
                    query_w.remove_prefix(front_eq);
                    target_w.remove_prefix(front_eq);
                    qi += front_eq;
                    ti += front_eq;
                    local_cigar.push(EQ_OP, front_eq);
                    skipped += front_eq;
                    local_score += score_model.match_s * static_cast<Score>(front_eq);
                }

                if (!skip_N && !front_eq)
                    break;
            }

            size_t back_skipped = 0;
            Cigar back_cigar;
            while (query_w.size() && target_w.size()) {
                size_t skip_N = std::mismatch(query_w.rbegin(), query_w.rend(), target_w.rbegin(), target_w.rend(),
                                              [](char q, char t) { return q == 'N' || t == 'N'; }).first - query_w.rbegin();

                if (skip_N) {
                    query_w.remove_suffix(skip_N);
                    target_w.remove_suffix(skip_N);
                    back_cigar.push(MATCH_OP, skip_N);
                    back_skipped += skip_N;
                }

                size_t back_eq = std::mismatch(query_w.rbegin(), query_w.rend(), target_w.rbegin(), target_w.rend(),
                                               [](char q, char t) { return q == t && q != 'N' && t != 'N'; }).first - query_w.rbegin();
                if (back_eq) {
                    query_w.remove_suffix(back_eq);
                    target_w.remove_suffix(back_eq);
                    back_cigar.push(EQ_OP, back_eq);
                    back_skipped += back_eq;
                    local_score += score_model.match_s * static_cast<Score>(back_eq);
                }

                if (!skip_N && !back_eq)
                    break;
            }
            std::reverse(back_cigar.begin(), back_cigar.end());

            bool use_heuristics = false;
            bool to_print = false;
            bool is_one_big_indel = false;
            Score one_big_indel = 0;
            Score two_small_indels = 0;
            bool large_gap = false;

            auto print = [&]() {
                // TODO: disabled for now
                std::ignore = mum_length;
                std::ignore = exact_match_length;
                // SOffset prev_exact_match_length = 0;
                // {
                //     assert(i);
                //     const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation,
                //                  left_trim, right_trim] = best_chain[i - 1];
                //     assert(rend - rbegin == qend - qbegin);
                //     prev_exact_match_length = rend - rbegin;
                // }

                std::lock_guard<std::mutex> print_lock(mu);
                std::cout << "Continue run: i: " << i << " / " << best_chain.size() << "\t"
                           << "h: " << use_heuristics << "\t"
                           << "i: " << is_one_big_indel << " (" << one_big_indel << "," << two_small_indels << ")\t"
                           << "g: " << large_gap << "\t"
                           << "o: " << qorientation_last << "\t"
                //           << ti - prev_exact_match_length + 1 << ":"
                //           << qi - prev_exact_match_length + 1 << " ("
                //           << prev_exact_match_length << ")\t"
                //           << front_eq << "\t"
                           << ti + 1 << "-"
                           << ti + target_w.size() << " (" << target_w.size() << ")\t"
                           << qi + 1 << "-" << qi + query_w.size() << " (" << query_w.size()
                           << ")\t"
                //           << ti + target_w.size() + exact_match_length << ":"
                //           << qi + query_w.size() + exact_match_length << " ("
                //           << exact_match_length << ")\t" << mum_length
                           << std::endl;
            };

            if (target_w.empty()) {
                assert(query_w.size());
                local_score += score_model.get_gap_score(query_w.size());
                local_cigar.push(QUERY_CONSUME_OP, query_w.size());
                gap_length = query_w.size();
                if (qorientation) {
                    local_score += score_model.inv_ext_s * static_cast<Score>(query_w.size());
                }
            } else if (query_w.empty()) {
                assert(target_w.size());
                local_score += score_model.get_gap_score(target_w.size());
                local_cigar.push(TARGET_CONSUME_OP, target_w.size());
                gap_length = target_w.size();
            } else {
                SOffset min_len = std::min(query_w.size(), target_w.size());
                SOffset max_len = std::max(query_w.size(), target_w.size());
                Score mismatches = min_len * score_model.mismatch_s;
                Score matches = min_len * score_model.match_s;
                SOffset indel_len = max_len - min_len;
                Score big_indel_score = score_model.get_gap_score(indel_len);

                one_big_indel = mismatches + big_indel_score;
                two_small_indels = matches + (indel_len > 0 ? score_model.get_gap_score(1) + score_model.get_gap_score(indel_len - 1) : 0);
                is_one_big_indel = query_w.size() != target_w.size() && (one_big_indel >= two_small_indels);

                use_heuristics = check_if_heuristics(query_w.size(), target_w.size());
                large_gap = has_large_gap(query_w, target_w);

                to_print = (use_heuristics
                            || is_one_big_indel
                            || std::max(query_w.size(), target_w.size())
                                    > long_seq_length_cutoff);

                // TODO: keeping this always true for debugging
                to_print = true;

                if (to_print)
                    print();

                if (large_gap) {
                    auto aligner
                            = make_aligner(score_model, use_heuristics ? heuristics_model : main_model);

                    auto [cigar, aln_score] = run_alignment_gaps(*aligner, query_w, target_w, score_model);
                    local_score += aln_score;
                    local_cigar.insert(local_cigar.end(), std::make_move_iterator(cigar.begin()), std::make_move_iterator(cigar.end()));
                } else if (is_one_big_indel) {
                    // some mismatches with a long indel
                    auto [match_score, indel_insert_point] = place_indel(query_w, target_w, score_model);
                    local_score += match_score + big_indel_score;

                    if (indel_insert_point > 0) {
                        auto hamming_begin = hamming_distance(
                            query_w.substr(0, indel_insert_point),
                            target_w.substr(0, indel_insert_point),
                            score_model
                        );
                        assert(hamming_begin);
                        local_cigar.insert(
                            local_cigar.end(),
                            std::make_move_iterator(hamming_begin->second.begin()),
                            std::make_move_iterator(hamming_begin->second.end())
                        );
                    }

                    local_cigar.push(
                        query_w.size() > target_w.size() ? QUERY_CONSUME_OP : TARGET_CONSUME_OP,
                        indel_len
                    );

                    if (indel_insert_point < min_len) {
                        size_t end_aln_begin = min_len - indel_insert_point;
                        auto hamming_end = hamming_distance(
                            query_w.substr(query_w.size() - end_aln_begin),
                            target_w.substr(target_w.size() - end_aln_begin),
                            score_model
                        );
                        local_cigar.insert(
                            local_cigar.end(),
                            std::make_move_iterator(hamming_end->second.begin()),
                            std::make_move_iterator(hamming_end->second.end())
                        );
                    }
                } else if (use_heuristics) {
                    auto aligner
                            = make_aligner(score_model, main_model);
                    Cigar cigar = repeat_aligner(*aligner, std::string(query_w), std::string(target_w));
                    SeqPair view_pair(query_w, target_w);
                    local_score += score_cigar(cigar, view_pair, score_model);
                    local_cigar.insert(local_cigar.end(), std::make_move_iterator(cigar.begin()), std::make_move_iterator(cigar.end()));
                } else {
                    auto aligner = make_aligner(score_model, main_model);
                    check_lengths(*aligner, score_model.max_pen, query_w.size() + target_w.size());

                    SeqPair view_pair(query_w, target_w);

                    aligner->alignEnd2End(match_char, &view_pair, query_w.size(),
                                         target_w.size());
                    if (aligner->getAlignmentStatus() != wfa::WFAligner::StatusAlgCompleted) {
                        std::cerr << "WARNING: alignment with heuristics failed, rerunning without heuristics\n";
                        aligner->setHeuristicNone();
                        aligner->alignEnd2End(match_char, &view_pair, query_w.size(),
                                         target_w.size());
                    }
                    assert(aligner->getAlignmentStatus() == wfa::WFAligner::StatusAlgCompleted);

                    Score aln_score = 0;
                    Cigar wfa_cigar = aligner->getCIGAR(true);
                    Cigar cigar = cigar_fix_n(wfa_cigar, target_w, query_w);
                    aln_score = score_cigar(cigar, view_pair, score_model);

                    assert(aln_score == score_cigar(cigar, view_pair, score_model));

                    local_score += aln_score;
                    local_cigar.insert(local_cigar.end(), std::make_move_iterator(cigar.begin()), std::make_move_iterator(cigar.end()));
                }
            }

            if (skipped || back_skipped) {
                {
                    std::lock_guard<std::mutex> print_lock(mu);
                    std::cout << "\n\nShrunk range: " << ti + 1 - skipped << "-"
                            << ti + target_w.size() + back_skipped << " x "
                            << qi + 1 - skipped << "-" << qi + query_w.size() + back_skipped
                            << " to " << ti + 1 << "-" << ti + target_w.size() << " x "
                            << qi + 1 << "-" << qi + query_w.size() << "\n\n"
                            << std::endl;
                }

                if (!back_cigar.empty())
                    local_cigar.insert(local_cigar.end(), std::make_move_iterator(back_cigar.begin()), std::make_move_iterator(back_cigar.end()));
            }

            if (to_print)
                print();

            gap_length = std::max(target_w.size(), query_w.size());
        };

        if (qorientation == best_chain[i - 1].qorientation) {
            auto [qorientation_last, query_w, target_w, mum_length, qi, ti, exact_match_length]
                    = extract_gap_seqs_continue(target, query, query_rc, best_chain, i);

            SOffset rlen = target_w.size();
            SOffset qlen = query_w.size();

            run_continue(qorientation_last, query_w, target_w, mum_length, qi, ti,
                         exact_match_length);

            if (qorientation) {
                inverted[i] = query_w.size();
                inverted_r[i] = target_w.size();
                local_score += score_model.inv_ext_s * inverted[i];
            }

            if (exact_match_length) {
                local_score += exact_match_length * score_model.match_s;
                local_cigar.push(EQ_OP, exact_match_length);

                if (qorientation) {
                    local_score += score_model.inv_ext_s * exact_match_length;
                    inverted[i] += exact_match_length;
                    inverted_r[i] += exact_match_length;
                }
            }


            SOffset r_consumed = rlen + exact_match_length;
            SOffset q_consumed = qlen + exact_match_length;

            nref[i] = r_consumed;
            nquery[i] = q_consumed;

            assert(r_consumed || q_consumed);
            progress_bar += r_consumed + q_consumed;

        } else {
            assert(qorientation);
            assert(i < inv_starts.size());
            assert(i == inv_starts[i]);

            auto [ql_1, query_w_1, query_rc_w_1, target_w_1, mum_length_1, qi_1, ti_1, eml_1]
                = extract_gap_seqs_switch<false>(target, query, query_rc,
                                                 best_chain,
                                                 inv_starts[i] - 1,
                                                 inv_starts[i],
                                                 inv_ends[i],
                                                 inv_ends[i] + 1);
            assert(ql_1 != qorientation);
            assert(target.c_str() + ti_1 == target_w_1.data());
            assert(query.c_str() + qi_1 == query_w_1.data());

            assert(i < inv_ends.size());
            size_t j = inv_ends[i] + 1;
            assert(j < best_chain.size());

            auto [ql_2, query_w_2, query_rc_w_2, target_w_2, mum_length_2, qi_2, ti_2, eml_2]
                = extract_gap_seqs_switch<true>(target, query, query_rc,
                                                best_chain,
                                                inv_starts[i] - 1,
                                                inv_starts[i],
                                                inv_ends[i],
                                                inv_ends[i] + 1);
            assert(ql_2 == qorientation);
            assert(target.c_str() + ti_2 == target_w_2.data());

            assert(query_w_1.size() == query_w_2.size());
            assert(query_rc_w_1.size() == query_rc_w_2.size());

            bool use_heuristics =
                (target_w_1.size() || target_w_2.size())
                && (query_w_1.size() || query_rc_w_1.size())
                && check_if_heuristics(
                    std::max(query_w_1.size(), query_rc_w_1.size()) + std::max(query_w_2.size(), query_rc_w_2.size()),
                    target_w_1.size() + target_w_2.size()
                );

            bool to_print = true;

            auto print = [&]() {
                SOffset prev_exact_match_length = 0;
                SOffset ti = 0;
                SOffset qi = 0;
                SOffset next_exact_match_length = 0;
                SOffset rend_next = 0;
                SOffset qend_next = 0;
                {
                    assert(i);
                    const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation,
                                 left_trim, right_trim, entropy] = best_chain[i - 1];
                    assert(rend - rbegin == qend - qbegin);
                    prev_exact_match_length = rend - rbegin;
                    ti = rend;
                    qi = qend;
                }
                {
                    assert(j);
                    const auto& [rbegin, rend, rorientation, qbegin, qend, qorientation,
                                 left_trim, right_trim, entropy] = best_chain[j];
                    next_exact_match_length = rend - rbegin;
                    rend_next = rend;
                    qend_next = qend;
                }
                std::lock_guard<std::mutex> print_lock(mu);
                std::cout << "Switch run: "
                          << "i: " << i << "\t"
                          << "j: " << j << " / " << best_chain.size() << "\t"
                          << "h: " << use_heuristics << "\t"
                          << ti - prev_exact_match_length + 1 << ":"
                          << qi - prev_exact_match_length + 1 << " ("
                          << prev_exact_match_length << ")\t"
                          << target_w_1.size() << " vs. " << query_w_1.size() << "," << query_rc_w_1.size() << "\t"
                          << eml_1 << "\t"
                          << target_w_2.size() << " vs. " << query_w_2.size() << "," << query_rc_w_2.size() << "\t"
                          << eml_2 << "\t"
                          << rend_next << ":" << qend_next << " ("
                          << next_exact_match_length << ")\t"
                        //   << base_penalty
                          << std::endl;
            };

            if (to_print)
                print();

            auto &r_consumed_1 = nref[i];
            auto &r_consumed_2 = nref[j];

            Score &score_1 = scores[i];
            Score &score_2 = scores[j];

            Cigar &cigar_1 = cigar_parts[i];
            Cigar &cigar_2 = cigar_parts[j];

            auto &inv_length_1 = inverted[i];
            auto &inv_length_2 = inverted[j];
            auto &inv_length_r_1 = inverted_r[i];
            auto &inv_length_r_2 = inverted_r[j];

            auto &q_consumed_1 = nquery[i];
            auto &q_consumed_2 = nquery[j];

            SOffset full_inv_len = 0;
            SOffset full_inv_len_r = 0;

            if (query_w_1.empty() && query_rc_w_1.empty() && target_w_1.empty() && target_w_2.empty()) {
                full_inv_len = query_rc_w_2.begin() - query_w_1.end();
                full_inv_len_r = target_w_2.begin() - target_w_1.end();
                assert(full_inv_len > 0);
                assert(full_inv_len_r > 0);
            } else if (query_w_1.empty() && query_rc_w_1.empty()) {
                r_consumed_1 = target_w_1.size();
                score_1 = score_model.get_gap_score(r_consumed_1);
                cigar_1 = Cigar(TARGET_CONSUME_OP, r_consumed_1);

                r_consumed_2 = target_w_2.size();
                score_2 = score_model.get_gap_score(r_consumed_2);
                cigar_2 = Cigar(TARGET_CONSUME_OP, r_consumed_2);

                full_inv_len = query_rc_w_2.begin() - query_w_1.end();
                full_inv_len_r = target_w_2.begin() - target_w_1.end();
                assert(full_inv_len > 0);
                assert(full_inv_len_r > 0);
            } else if (target_w_1.empty() && target_w_2.empty()) {
                q_consumed_1 = query_w_1.size();
                score_1 = score_model.get_gap_score(q_consumed_1);
                cigar_1 = Cigar(QUERY_CONSUME_OP, q_consumed_1);

                q_consumed_2 = query_rc_w_2.size();
                score_2 = score_model.get_gap_score(q_consumed_2);
                cigar_2 = Cigar(QUERY_CONSUME_OP, q_consumed_2);

                full_inv_len = query_rc_w_2.begin() - query_w_1.end();
                full_inv_len_r = target_w_2.begin() - target_w_1.end();
                assert(full_inv_len > 0);
                assert(full_inv_len_r > 0);
            } else {
                auto aligner = make_aligner(score_model, main_model);

                std::tie(score_1, cigar_1, r_consumed_1, q_consumed_1, inv_length_1, inv_length_r_1,
                        score_2, cigar_2, r_consumed_2, q_consumed_2, inv_length_2, inv_length_r_2,
                        full_inv_len, full_inv_len_r)
                    = run_alignment(*aligner, score_model,
                                    query, query_rc, target,
                                    query_w_1, query_rc_w_1, target_w_1,
                                    query_w_2, query_rc_w_2, target_w_2,
                                    heuristics_length_cutoff,
                                    use_heuristics ? min_wavefront_length : max_diag_width,
                                    use_heuristics ? max_dist : max_offset);
            }

            if (eml_1) {
                r_consumed_1 += eml_1;
                q_consumed_1 += eml_1;
                score_1 += (score_model.match_s + score_model.inv_ext_s) * eml_1;
                inv_length_1 += eml_1;
                inv_length_r_1 += eml_1;
                cigar_1.push(EQ_OP, eml_1);
            }

            assert(full_inv_len >= inv_length_1 + inv_length_2);
            assert(full_inv_len_r >= inv_length_r_1 + inv_length_r_2);

            if (eml_2) {
                r_consumed_2 += eml_2;
                q_consumed_2 += eml_2;
                score_2 += score_model.match_s * eml_2;
                cigar_2.push(EQ_OP, eml_2);
            }

            if (to_print)
                print();

            progress_bar += r_consumed_1 + r_consumed_2 + q_consumed_1 + q_consumed_2;
        }
    }

    std::cout << "query is rev-comp: " << is_rc << std::endl;

    std::string query_check;

    Offset r_pos = 0;
    Offset q_pos = 0;
    Offset neq = 0;
    Offset nmatch = 0;
    Offset n_ref = 0;
    Offset n_qry = 0;
    Offset n_longindel_ref = 0;
    Offset n_longindel_qry = 0;

    auto push_op = [&](char last_op, int64_t op_len) {
        assert(q_pos <= query_check.size());
        assert(op_len > 0);
        switch (last_op) {
            case EQ_OP:
            case NEQ_OP:
            case MATCH_OP: {
                assert(r_pos + op_len <= target.size());
                assert(q_pos + op_len <= query.size());

                if (q_pos == query_check.size())
                    query_check += query.substr(q_pos, op_len);

                assert(q_pos + op_len <= query_check.size());

                std::string_view target_w(target.c_str() + r_pos, op_len);
                std::string_view query_w(query_check.c_str() + q_pos, op_len);
                assert(last_op != NEQ_OP || std::equal(target_w.begin(), target_w.end(), query_w.begin(),
                                    [](char a, char b) { return a != b; }));

                if (last_op != MATCH_OP) {
                    assert(target_w.find('N') == std::string_view::npos);
                    assert(query_w.find('N') == std::string_view::npos);
                    nmatch += op_len;
                } else {
                    assert(std::equal(target_w.begin(), target_w.end(), query_w.begin(),
                                      [](char a, char b) { return a == 'N' || b == 'N'; }));
                    n_ref += std::count(target_w.begin(), target_w.end(), 'N');
                    n_qry += std::count(query_w.begin(), query_w.end(), 'N');
                }

                if (last_op == EQ_OP) {
                    assert(target_w == query_w);
                    neq += op_len;
                }

                r_pos += op_len;
                q_pos += op_len;
            } break;
            case TARGET_CONSUME_OP: {
                assert(r_pos + op_len <= target.size());

                std::string_view target_w(target.c_str() + r_pos, op_len);
                Offset n = std::count(target_w.begin(), target_w.end(), 'N');
                n_ref += n;

                if (op_len - n > long_indel_cutoff) {
                    n_longindel_ref += op_len - n;
                }
                r_pos += op_len;
            } break;
            case QUERY_CONSUME_OP: {
                assert(q_pos + op_len <= query.size());

                if (q_pos == query_check.size())
                    query_check += query.substr(q_pos, op_len);

                assert(q_pos + op_len <= query_check.size());

                std::string_view query_w(query_check.c_str() + q_pos, op_len);
                Offset n = std::count(query_w.begin(), query_w.end(), 'N');
                n_qry += n;
                if (op_len - n > long_indel_cutoff) {
                    n_longindel_qry += op_len - n;
                }
                q_pos += op_len;
            } break;
            case INV_OP: {
                assert(check_inversions);
                assert(q_pos + op_len <= query.size());
                query_check += query_rc.substr(query_rc.size() - q_pos - op_len, op_len);
                assert(is_reverse_complement(std::string_view(query_check.c_str() + q_pos, op_len),
                                             std::string_view(query.c_str() + q_pos, op_len)));
            }
        }

        std::cout << op_len << last_op;
    };

    for (size_t i = 0; i < cigar_parts.size(); ++i) {
        cigar_caller(cigar_parts[i], [&](char c, Offset num, Offset /* rel_r_pos */, Offset /* rel_q_pos */) {
            push_op(c, num);
        }, nref[i]);
    }

    std::cout << std::endl;

    assert(query_check.size() == query.size());

    std::cout << neq << " " << nmatch << " " << n_ref << " " << n_qry << " " << n_longindel_ref << " " << n_longindel_qry << "\n";

    Offset rnon = target.size() - n_ref;
    Offset qnon = query.size() - n_qry;
    Offset min_non = std::min(rnon, qnon);
    Offset max_non = std::max(rnon, qnon);

    Offset rnon_nolong = rnon - n_longindel_ref;
    Offset qnon_nolong = qnon - n_longindel_qry;
    Offset min_nolong = std::min(rnon_nolong, qnon_nolong);
    Offset max_nolong = std::max(rnon_nolong, qnon_nolong);
    std::cout << static_cast<double>(neq*100) / max_non << "-"
              << static_cast<double>(neq*100) / min_non << "\t"
              << static_cast<double>(nmatch*100) / max_non << "-"
              << static_cast<double>(nmatch*100) / min_non << "\t"
              << static_cast<double>(neq*100) / nmatch << "\t"
              << static_cast<double>(neq*100) / max_nolong << "-"
              << static_cast<double>(neq*100) / min_nolong
              << "\n";

    assert(r_pos == target.size());
    assert(q_pos == query.size());

    return 0;
}
