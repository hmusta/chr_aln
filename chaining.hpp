#pragma once

#include "chaining_score_model.h"
#include "helpers.hpp"
#include "cigar.hpp"
#include "offset_vector.hpp"

#include <functional>
#include <ostream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <cassert>
#include <cstddef>

// How chain_forward_ranges() finds its chain. All of them have passes with a bound on the
// penalty of the chain, which is raised until the chain is within it. LOOKUPS is the one
// to use. The other two are the published methods, kept to compare against: BOUNDS has
// the passes of the paper, which LOOKUPS is checked against, and CHAINX the ones of
// ChainX before that paper, which leave out an anchor before another one if the two
// begin more bases apart in the target than the bound. That can only miss the best chain
// if a chain can have less penalty than the target has bases, which none can with the
// penalties here, so all three give the chain with the least penalty.
enum class ForwardChaining { LOOKUPS, BOUNDS, CHAINX };

// The chain of the forward anchors of ranges with the least penalty, and that penalty,
// negated, as its score. first_bound is the bound that the passes start with. If it is
// 0, LOOKUPS starts with the penalty of the chain without anchors, which is never too
// low, and the others with a guess from the anchors.
std::pair<std::vector<Ranges>, ChainScore>
chain_forward_ranges(const SeqIndex &target_idx,
                     const SeqIndex &query_idx,
                     std::string_view target,
                     std::string_view query,
                     const std::vector<Ranges> &ranges,
                     const ChainScoreModel &chain_score_model,
                     size_t nthreads = 1,
                     bool show_progress = false,
                     ForwardChaining method = ForwardChaining::LOOKUPS,
                     ChainPenalty first_bound = 0);

std::pair<std::vector<Ranges>, ChainScore> chain_ranges(const SeqIndex &target_idx,
                                                   const SeqIndex &query_idx,
                                                   const SeqIndex &query_rc_idx,
                                                   std::string_view target,
                                                   std::string_view query,
                                                   std::string_view query_rc,
                                                   std::vector<Ranges>& ranges,
                                                   const ChainScoreModel &chain_score_model,
                                                   bool chain_inversions = false,
                                                   size_t nthreads = 1,
                                                   bool show_progress = false);

void reseed_large_gaps(const SeqIndex &target_idx,
                       const SeqIndex &query_idx,
                       const SeqIndex &query_rc_idx,
                       const ChainScoreModel &local_chain_score_model,
                       std::vector<Ranges>& best_chain,
                       std::vector<size_t>& inv_starts,
                       std::vector<size_t>& inv_ends,
                       SOffset k,
                       const std::function<bool(SOffset, SOffset)> &check_if_heuristics,
                    //    SOffset max_gap = max_offset,
                       double exp_mismatch_frac_between_mum_bp = 0.01,
                       bool check_inversions = false,
                       size_t nthreads = 1,
                       bool show_progress = false,
                       bool show_progress_per_chaining = false,
                       bool verbose = false);

void print_chain(std::ostream &out,
                 std::string_view theader,
                 std::string_view target,
                 std::string_view qheader,
                 std::string_view query,
                 const std::vector<Ranges> &chain,
                 ChainScore chain_score);


std::tuple<bool, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_continue(std::string_view target,
                          std::string_view query,
                          std::string_view query_rc,
                          const std::vector<Ranges>& best_chain,
                          size_t i);

template <bool is_close>
std::tuple<bool, std::string_view, std::string_view, std::string_view, SOffset, SOffset, SOffset, SOffset>
extract_gap_seqs_switch(std::string_view target,
                        std::string_view query,
                        std::string_view query_rc,
                        const std::vector<Ranges>& ranges,
                        size_t i_prev,
                        size_t i_start,
                        size_t i_end,
                        size_t i_next = nidx);

std::pair<Diag, Diag> compute_diag(const std::string& target,
                                   const std::string& query,
                                   const std::string& query_rc,
                                   const std::vector<Ranges>& best_chain,
                                   const std::vector<size_t>& inv_starts,
                                   const std::vector<size_t>& inv_ends);

std::pair<std::vector<size_t>, std::vector<size_t>>
compute_invs(std::string_view target,
             std::string_view query,
             std::string_view query_rc,
             std::vector<Ranges>& best_chain);