#include <gtest/gtest.h>

#include "helpers.hpp"

#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "chaining.hpp"
#include "repeat_aligner.hpp"

// chain_ranges_approx() has to chain exactly the expected anchors, between the two
// endpoints. It returns the score of that chain.
static ChainScore expect_approx_chain(   const SeqIndex &target_idx,
                                         const SeqIndex &query_idx,
                                         const SeqIndex &query_rc_idx,
                                         std::string_view target,
                                         std::string_view query,
                                         std::string_view query_rc,
                                         std::vector<Ranges> ranges,
                                         const ChainScoreModel &chain_score_model,
                                         const std::vector<Ranges> &expected) {
    auto [chain, chain_score]
            = chain_ranges_approx(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true);

    EXPECT_EQ(expected.size() + 2, chain.size()) << ::testing::PrintToString(chain);
    if (expected.size() + 2 == chain.size()) {
        EXPECT_EQ(0u, chain.front().size());
        EXPECT_EQ(0u, chain.back().size());
        for (size_t i = 0; i < expected.size(); ++i) {
            EXPECT_EQ(expected[i], chain[i + 1]) << "chain_ranges_approx(), anchor " << i;
        }
    }

    return chain_score;
}

TEST(ChainingTest, NoOverlapNoInv) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string target_middle = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATT";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";
    std::string query_middle = reverse_complement(target_middle);

    std::string target = shared_prefix + target_middle + shared_suffix;
    std::string query = shared_prefix + query_middle + shared_suffix;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    ASSERT_EQ(target.size(), query.size());

    std::vector<Ranges> ranges;
    ranges.emplace_back(0, shared_prefix.size(), false,
                        0, shared_prefix.size(), false,
                        0, 0);
    ranges.emplace_back(shared_prefix.size(), shared_prefix.size() + target_middle.size(), false,
                        shared_prefix.size(), shared_prefix.size() + target_middle.size(), true,
                        0, 0);
    ranges.emplace_back(shared_prefix.size() + target_middle.size(), target.size(), false,
                        shared_prefix.size() + target_middle.size(), query.size(), false,
                        0, 0);

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);

    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model);

    ASSERT_LE(2u, chain.size());
    EXPECT_EQ(0u, chain.front().size());
    EXPECT_EQ(0u, chain.back().size());

    EXPECT_EQ(ranges[0], chain[1]);

    ASSERT_LT(2u, chain.size());
    EXPECT_EQ(ranges[2], chain[2]);

    EXPECT_EQ(4u, chain.size());
}

TEST(ChainingTest, NoOverlap) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string target_middle = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCATAGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCAT";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";
    std::string query_middle = reverse_complement(target_middle);

    std::string target = shared_prefix + target_middle + shared_suffix;
    std::string query = shared_prefix + query_middle + shared_suffix;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    ASSERT_EQ(target.size(), query.size());

    std::vector<Ranges> ranges;
    ranges.emplace_back(0, shared_prefix.size(), false,
                        0, shared_prefix.size(), false,
                        0, 0);
    ranges.emplace_back(shared_prefix.size(), shared_prefix.size() + target_middle.size(), false,
                        shared_prefix.size(), shared_prefix.size() + target_middle.size(), true,
                        0, 0);
    ranges.emplace_back(shared_prefix.size() + target_middle.size(), target.size(), false,
                        shared_prefix.size() + target_middle.size(), query.size(), false,
                        0, 0);

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);
    bool check_inversions = true;

    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    ASSERT_LE(2u, chain.size());
    EXPECT_EQ(0u, chain.front().size());
    EXPECT_EQ(0u, chain.back().size());

    EXPECT_EQ(ranges[0], chain[1]);

    ASSERT_LT(2u, chain.size());
    EXPECT_EQ(ranges[1], chain[2]);

    ASSERT_LT(3u, chain.size());
    EXPECT_EQ(ranges[2], chain[3]);

    EXPECT_EQ(5u, chain.size());
}

TEST(ChainingTest, Overlap) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string target_middle = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCATAGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCAT";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";
    std::string query_middle = reverse_complement(target_middle);

    std::string target = shared_prefix + target_middle + shared_suffix;
    std::string query = shared_prefix + query_middle + shared_suffix;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    ASSERT_EQ(target.size(), query.size());

    std::vector<Ranges> ranges;
    ranges.emplace_back(0, shared_prefix.size() + 1, false,
                        0, shared_prefix.size() + 1, false,
                        0, 0);
    ranges.emplace_back(shared_prefix.size(), shared_prefix.size() + target_middle.size() + 1, false,
                        shared_prefix.size(), shared_prefix.size() + target_middle.size() + 1, true,
                        0, 0);
    ranges.emplace_back(shared_prefix.size() + target_middle.size() - 1, target.size(), false,
                        shared_prefix.size() + target_middle.size() - 1, query.size(), false,
                        0, 0);

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);
    bool check_inversions = true;

    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    ASSERT_LE(2u, chain.size());
    EXPECT_EQ(0u, chain.front().size());
    EXPECT_EQ(0u, chain.back().size());

    EXPECT_EQ(ranges[0], chain[1]);

    ASSERT_LT(2u, chain.size());
    EXPECT_EQ(ranges[1], chain[2]);

    ASSERT_LT(3u, chain.size());
    EXPECT_EQ(ranges[2], chain[3]);

    EXPECT_EQ(5u, chain.size());
}

// An inversion made of two reverse-complement seeds. The forward seed before it either
// touches it or is one base away, and its opening and closing seeds either end at the
// forward seeds around it or overlap them.
TEST(ChainingTest, TwoSeedInv) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string middle = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCATAGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCAT";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";

    // a substitution splits the inversion into two seeds
    const SOffset split = middle.size() / 2;
    std::string query_middle = middle;
    query_middle[split] = query_middle[split] == 'A' ? 'C' : 'A';
    query_middle = reverse_complement(query_middle);

    for (SOffset gap : { 0, 1 }) {
        // a substitution before the inversion separates it from the forward seed
        std::string target = shared_prefix + std::string(gap, 'G') + middle + shared_suffix;
        std::string query = shared_prefix + std::string(gap, 'T') + query_middle + shared_suffix;
        std::string query_rc = reverse_complement(query);
        SeqIndex target_idx(target);
        SeqIndex query_idx(query);
        SeqIndex query_rc_idx(query_rc);

        ASSERT_EQ(target.size(), query.size());

        const SOffset inv_begin = shared_prefix.size() + gap;
        const SOffset inv_end = inv_begin + middle.size();

        for (SOffset seed_overlap : { 0, 2 }) {
            SCOPED_TRACE("gap: " + std::to_string(gap) + ", seed overlap: " + std::to_string(seed_overlap));

            std::vector<Ranges> ranges;
            ranges.emplace_back(0, shared_prefix.size(), false,
                                0, shared_prefix.size(), false);
            ranges.emplace_back(inv_begin - seed_overlap, inv_begin + split, false,
                                inv_end - split, inv_end + seed_overlap, true);
            ranges.emplace_back(inv_begin + split + 1, inv_end + seed_overlap, false,
                                inv_begin - seed_overlap, inv_end - split - 1, true);
            ranges.emplace_back(inv_end, target.size(), false,
                                inv_end, query.size(), false);

            // the overlapping seeds are not exact matches
            if (!seed_overlap) {
                for (const auto &range : ranges) {
                    ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
                }
            }

            ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);
            bool check_inversions = true;

            auto [chain, chain_score]
                    = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

            ASSERT_EQ(6u, chain.size()) << ::testing::PrintToString(chain);
            EXPECT_EQ(0u, chain.front().size());
            EXPECT_EQ(0u, chain.back().size());

            for (size_t i = 0; i < ranges.size(); ++i) {
                EXPECT_EQ(ranges[i], chain[i + 1]) << i;
            }

            ChainScore chain_score_approx
                    = expect_approx_chain(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, ranges);
            EXPECT_NEAR(chain_score, chain_score_approx, 1e-6);
        }
    }
}

// An (AAT)n(ATT)m microsatellite is its own reverse complement, so an indel in it
// produces a reverse-complement seed across the AAT/ATT junction that overlaps the
// forward seeds on both sides. Only the few bases between those forward seeds are
// left for it to explain, which is not worth an inversion.
TEST(ChainingTest, NoShortInvBetweenOverlappingForwardSeeds) {
    // HG002 chr19_PATERNAL:39165925-39166163 vs. chr19_MATERNAL:38933685-38933926
    std::string seed_a = "AACTCCTGACCTCAGGTGATCCACCTGCCTCAGCCTCCCAAAGTGCTCAGATTACAGGCA"
                         "TGAGCCACCGTGCCTGGCCTCCCATTATTTAACTCAAAATAATAATAATAATAAT";
    std::string target_gap = "AATA";
    std::string query_gap = "TATTATT";
    std::string seed_c = "ATTATTATTATTATTATTATTATTTGAGATGGAGTTTCGTTCTTGTTGCCCAGGCTGGAG"
                         "TGCAATGGCTCGATCTCGACTCACCGCAACCTCCGGCTCCCAGGTTCAAGCAATTCTTCT";

    std::string target = seed_a + target_gap + seed_c;
    std::string query = seed_a + query_gap + seed_c;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    // the reverse-complement seed is centered on the target gap and extends this
    // far into the forward seed on each side
    const size_t inv_flank = 18;
    const size_t inv_begin = seed_a.size() - inv_flank;
    const size_t inv_end = seed_a.size() + target_gap.size() + inv_flank;

    std::vector<Ranges> ranges;
    ranges.emplace_back(0, seed_a.size(), false,
                        0, seed_a.size(), false);
    ranges.emplace_back(inv_begin, inv_end, false,
                        inv_begin, inv_end, true);
    ranges.emplace_back(target.size() - seed_c.size(), target.size(), false,
                        query.size() - seed_c.size(), query.size(), false);

    for (const auto &range : ranges) {
        ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    // if the reverse-complement seed were chained between the two forward seeds,
    // trimming it against them would leave only the target gap
    {
        std::vector<Ranges> chain_with_inv;
        chain_with_inv.emplace_back(0, 0, false, 0, 0, false);
        chain_with_inv.insert(chain_with_inv.end(), ranges.begin(), ranges.end());
        chain_with_inv.emplace_back(target.size(), target.size(), false,
                                    query.size(), query.size(), false);

        compute_invs(target, query, query_rc, chain_with_inv);
        ASSERT_EQ(target_gap.size(), chain_with_inv[2].size()) << chain_with_inv[2];
    }

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);
    bool check_inversions = true;

    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    ASSERT_LE(2u, chain.size());
    EXPECT_EQ(0u, chain.front().size());
    EXPECT_EQ(0u, chain.back().size());

    for (const auto &range : chain) {
        EXPECT_FALSE(range.qorientation)
            << "chain (score " << chain_score << ") includes reverse-complement seed " << range
            << "; inv_open_s: " << chain_score_model.inv_open_s;
    }

    ASSERT_LT(1u, chain.size());
    EXPECT_EQ(ranges[0], chain[1]);

    ASSERT_LT(2u, chain.size());
    EXPECT_EQ(ranges[2], chain[2]);

    EXPECT_EQ(4u, chain.size());

    ChainScore chain_score_approx
            = expect_approx_chain(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, { ranges[0], ranges[2] });
    EXPECT_NEAR(chain_score, chain_score_approx, 1e-6);
}

// A reverse-complement seed can either open an inversion or extend the one that an
// earlier reverse-complement seed opened, and which of the two scores higher is only
// known once the inversion is closed by the forward seed after it.
//
// Here the target has 100 bp before the inversion that the query has after it. If
// the big seed opens the inversion, that stretch counts as part of it. A small seed
// from the same stretch lies 10 bp off the diagonal of the big one, so extending
// from it costs a gap instead, which is worse. Any chain of the seeds without the
// small one is also a chain of the seeds with it, so the score can't be lower.
TEST(ChainingTest, ExtraInvSeedDoesNotLowerScore) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string inverted = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCATAGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCAT";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";

    // only in the target, before the inversion
    std::string target_gap = "AACTCCTGACCTCAGGTGATCCACCTGCCTCAGCCTCCCAAAGTGCTCAGATTACAGGCA"
                             "TGAGCCACCGTGCCTGGCCTCCCATTATTTAACTCAAAAT";

    // only in the query, after the inversion, apart from the small seed
    const SOffset small_size = 40;
    const SOffset small_target_offset = 30;
    const SOffset small_query_offset = 20;
    std::string small_seq = target_gap.substr(small_target_offset, small_size);
    std::string query_gap = "TTGAGATGGAGTTTCGTTCT"
                            + reverse_complement(small_seq)
                            + "CCAGGCTGGAGTGCAATGGCTCGATCTCGACTCACCGCAA";
    ASSERT_EQ(target_gap.size(), query_gap.size());

    std::string target = shared_prefix + target_gap + inverted + shared_suffix;
    std::string query = shared_prefix + reverse_complement(inverted) + query_gap + shared_suffix;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    const SOffset gap_begin = shared_prefix.size();
    const SOffset inv_size = inverted.size();
    const SOffset suffix_begin = gap_begin + target_gap.size() + inv_size;

    Ranges prefix(0, gap_begin, false,
                  0, gap_begin, false);
    Ranges small(gap_begin + small_target_offset, gap_begin + small_target_offset + small_size, false,
                 gap_begin + inv_size + small_query_offset, gap_begin + inv_size + small_query_offset + small_size, true);
    Ranges big(gap_begin + target_gap.size(), suffix_begin, false,
               gap_begin, gap_begin + inv_size, true);
    Ranges suffix(suffix_begin, target.size(), false,
                  suffix_begin, query.size(), false);

    for (const auto &range : { prefix, small, big, suffix }) {
        ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    // the two reverse-complement seeds are not on the same diagonal
    ASSERT_EQ(10, (big.rbegin + big.qend) - (small.rbegin + small.qend));

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);
    bool check_inversions = true;

    std::vector<Ranges> ranges { prefix, big, suffix };
    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    ASSERT_EQ(5u, chain.size()) << ::testing::PrintToString(chain);
    EXPECT_EQ(prefix, chain[1]);
    EXPECT_EQ(big, chain[2]);
    EXPECT_EQ(suffix, chain[3]);

    std::vector<Ranges> ranges_extra { prefix, small, big, suffix };
    auto [chain_extra, chain_score_extra]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges_extra, chain_score_model, check_inversions);

    EXPECT_GE(chain_score_extra, chain_score)
        << "without the small seed: " << ::testing::PrintToString(chain) << "\n"
        << "with the small seed: " << ::testing::PrintToString(chain_extra);

    // the same holds for chain_ranges_approx() here, which can't score higher either
    ChainScore chain_score_approx
            = expect_approx_chain(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, ranges);
    EXPECT_NEAR(chain_score, chain_score_approx, 1e-6);

    auto [chain_extra_approx, chain_score_extra_approx]
            = chain_ranges_approx(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges_extra, chain_score_model, check_inversions);
    EXPECT_GE(chain_score_extra_approx, chain_score_approx) << ::testing::PrintToString(chain_extra_approx);
    EXPECT_LE(chain_score_extra_approx, chain_score_extra + 1e-6) << ::testing::PrintToString(chain_extra_approx);
}

// A real inversion with four reverse-complement seeds, in which the target has a
// palindrome. The palindrome also gives a short forward seed that ends where the
// first seed of the inversion starts in the query, so a gap from it to that seed
// looks cheap. A reverse-complement seed keeps one forward seed to open the
// inversion after, picked before the forward seed that closes the inversion is
// known. Here the short seed is picked, the inversion is worse when it is closed,
// and its first seed is dropped. Any chain of the seeds without the short one is
// also a chain of the seeds with it, so the score can't be lower.
TEST(ChainingTest, ExtraForwardSeedDoesNotLowerScore) {
    std::string target = "ACGATCACAAGGCTAGCCTGGTAAACTAGACATGTTGAACAAGTAACTTAGAGCGCTTCT"
                         "ACGGAACCGCCGACTGGCGGGATGTTTCTCGGAGGAGAGAAACATCCCGCCAGTCGGCGG"
                         "TTCCGTAATCTGTGGGATTCTGGCTGAGCCAGAATCCCACAGATTCCATCAGAGCGAGTG"
                         "CTTTTTGCCCAACTTCTGATTTCCGAGTTTTAGTGCATATGGGAACTGGTTAGTGTGGAC"
                         "CTTTGATACTCATCACACCCCAATGGGCCACTAGAATGTGTCGTGCGGTATAGCGCTCGT"
                         "CACCGAACAGCTACGAGCTAATCATGCATTCGCAATGCCTGTGGAAATAGATTGGACGC";
    std::string query = "ACGATCACAAGGCTAGCCTGGTAAACTAGACATGTTGAACAAGTAACTTAGAGCGCTTCA"
                        "ACCTAGTGGCCCATTGGGGTGTGATGAGTATCAAAGGTCCACACTAACCAGTTCCCATAT"
                        "GCACTAAAACTCAGAAATCAGAAGTTGGGCAAAAAGCACTCGCTCTGATGGAATCTGTGG"
                        "GATTCTGGCTCAGCCAGAATCCCACCGATTACGGAACCGCCGACTGGCGGAATGTTTCTC"
                        "TCCTCCGAGAAACATCCCGCCAGTCGGCGGTTCCAATGTGTCGTGCGGTATAGCGCTCAT"
                        "CACCGAACAGCTACGAGCTAATCATGCATTCGCAATGCCTGTGGAAATAGATTGGACGC";
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    Ranges before(0, 59, false, 0, 59, false);
    std::vector<Ranges> inversion {
        Ranges(62, 105, false, 231, 274, true),
        Ranges(106, 130, false, 206, 230, true),
        Ranges(131, 203, false, 133, 205, true),
        Ranges(204, 274, false, 62, 132, true),
    };
    std::vector<Ranges> after {
        Ranges(274, 298, false, 274, 298, false),
        Ranges(299, 359, false, 299, 359, false),
    };

    // from the palindrome at the start of the inversion
    Ranges small(59, 80, false, 209, 230, false);

    std::vector<Ranges> ranges { before };
    std::vector<Ranges> ranges_extra { before, small };
    for (const auto &part : { inversion, after }) {
        for (const auto &range : part) {
            ranges.push_back(range);
            ranges_extra.push_back(range);
        }
    }

    for (const auto &range : ranges_extra) {
        ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
    bool check_inversions = true;

    std::vector<Ranges> expected = ranges;
    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    // without the short seed, the whole inversion is chained
    ASSERT_EQ(expected.size() + 2, chain.size()) << ::testing::PrintToString(chain);
    for (size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(expected[i], chain[i + 1]) << i;
    }

    auto [chain_extra, chain_score_extra]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges_extra, chain_score_model, check_inversions);

    EXPECT_GE(chain_score_extra, chain_score)
        << "without the short seed: " << ::testing::PrintToString(chain) << "\n"
        << "with the short seed: " << ::testing::PrintToString(chain_extra);

    // the same holds for chain_ranges_approx() here, which can't score higher either
    ChainScore chain_score_approx
            = expect_approx_chain(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, expected);
    EXPECT_NEAR(chain_score, chain_score_approx, 1e-6);

    auto [chain_extra_approx, chain_score_extra_approx]
            = chain_ranges_approx(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges_extra, chain_score_model, check_inversions);
    EXPECT_GE(chain_score_extra_approx, chain_score_approx) << ::testing::PrintToString(chain_extra_approx);
    EXPECT_LE(chain_score_extra_approx, chain_score_extra + 1e-6) << ::testing::PrintToString(chain_extra_approx);
}

// Two forward seeds and then an inversion with three reverse-complement seeds. The
// first seed of the inversion keeps both forward seeds to open after: the earlier one
// has the higher closed estimate and the later one the higher unclosed score. The
// second seed of the inversion keeps only one extension, though, and the one of the
// inversion opened after the earlier forward seed replaces the other one, since its
// closed estimate is higher. Once the inversion is closed, the chain with the later
// forward seed is the one that scores higher, so all of the seeds should be chained.
TEST(ChainingTest, ForwardSeedBeforeInvIsChained) {
    std::string target = "CTGCAGGAAGCACGCACTAAACCATGGCCGCCTAAGTAGGGCTGAAACTGTGTACGATGA"
                         "TATGCTTATACTGTCCACCGGCGTCTCCCGCACCCATGTAAAGTCGAGCGCTGGTTGACC"
                         "AGATGGTAAAGATATGAGTGGTAAACTGGCCTGCGCGAGTAGATGTGAATCTACTCGCGC"
                         "AGGCCAGTTTACCACAAGCGTCATAAGGCTCCACTCGGTAGCTGGGTCGATAGGATGCCT"
                         "TGACTTCGAAGT";
    std::string query = "CTGCAGGAAGCACGCACTAAACCATGGCTAAGTAGGGCTGAAACTGTGTACGAAGATAGC"
                        "CTTATGACGCTTGTGGTAAACTGGCCTGCGCGAGTAGATTCACAACTACTCGCGCAGGCC"
                        "AGTTTACCACTCATATCTTTACCATCTGGTCAACCAGCGCTAGACTTTACATGGGTGCGG"
                        "GAGACGCCGGTGGACAGTATAAGCATCCACTCGGTAGCTGGGTCGATAGGATGCCTTGAC"
                        "TTCGAAGT";
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    std::vector<Ranges> ranges {
        Ranges(0, 28, false, 0, 28, false),
        Ranges(31, 57, false, 27, 53, false),
        Ranges(61, 105, false, 162, 206, true),
        Ranges(106, 162, false, 105, 161, true),
        Ranges(163, 210, false, 57, 104, true),
        Ranges(209, 252, false, 205, 248, false),
    };

    for (const auto &range : ranges) {
        ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
    bool check_inversions = true;

    std::vector<Ranges> expected = ranges;
    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    ASSERT_EQ(expected.size() + 2, chain.size()) << ::testing::PrintToString(chain);
    for (size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(expected[i], chain[i + 1]) << i;
    }

    ChainScore chain_score_approx
            = expect_approx_chain(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, expected);
    EXPECT_NEAR(chain_score, chain_score_approx, 1e-6);
}

// A forward seed, an inversion with five reverse-complement seeds, and a forward seed.
// At the fourth seed, there are extensions of inversions opened at the first, at the
// second and at the third seed. The one opened at the first seed is not the best one
// there by its unclosed score, but it is the one that scores highest once the
// inversion is closed, so all of the seeds should be chained.
//
// In chain_ranges_approx(), a seed in the inversion keeps two extensions, the one with
// the best closed estimate and the one with the best unclosed score. The one opened at
// the first seed is second by both scores, so it is not kept, and the chain is missed.
TEST(ChainingTest, InvOpenedAtFirstSeedIsChained) {
    std::string target = "ACACGACCCAAGGGGTGGTGGTCGAGAGGGAGCAGAAGGAGTGACACTTATGTAGCTTGT"
                         "TTTTGCGCCATAGCCTCAGGGTACATTACGTCCTGTACCCGACAGAAGAGGAGACTCTTC"
                         "TGTCGGGTACAGGACGTAATGTACCCTGAGGCTAGAATTGTACGCGTATCCCAGCCAAAT"
                         "GGCCACTGCATATTCTTTACGCCTTGAGGGGTACTCTTACATGAAGACTACCCCCGCTTG"
                         "CTCACCAAAGTAGCCAGGTATACGATATTTGCGACTTTACGAATAACCACTAAGGTTCGT"
                         "GTGTTGCAGCTGACCCAGTAACAGACCTACCTTGCATACAGACACAAGCGACAATTTAGA"
                         "TAAATAACCTCCTGCGGTTACAGTAACCCTAGCCAGAATAGATCTCGTCATTCATTCATT"
                         "CATTCATTCATTCATTCATTCATTCATTGGGGTCAGCTCGCCATTGGGGTAAAGGATGTT"
                         "ACGAGGTTAGGCCACAGCACGCTTCCCCGAGCTGTAGAGAGATCTGTTTCAGCTGGACCT"
                         "GGACCAGAA";
    std::string query = "ACACGACCCAAGGGGTGATATCGTATACCTGGCTACTTTGGTGAGCAAGCGGGGGTAGTC"
                        "TTCATATAAGAGTACCCCTCAAGGCGTAAAGAATATGCAGTGGCCATTTGGCTGGGATAC"
                        "GCGTACAATACTAGCCTCAGGGTACATTACGTCCTGTACCCGACAGAAGAGTCTCCTCTT"
                        "CTGTCGGGTACAGGAAGTAATGTACCCTGAGGCTATGGCGAAAAAACAAGCTATCGCATA"
                        "AGTGTAACTCCTTCTGCTCCCTCTCGACCACAATGACGAGATCTATTCTGGCTAGGGTTA"
                        "CTGTAACCGCAGGAGGTTATTTATCTACATTGTCGCTTGTGTCTGTATGCAAGGTAGGTC"
                        "TGTTACTGGGTCAGCTGCACCACACGAACCTTAGTGGTTATTCGTAAAGTCGCACTTTAC"
                        "CCCAATGGCGAGCTGACCCCAATGAATGAATGAATGAATGAAAATGAATGAATGGGATGT"
                        "TACGAGGTTAGGCCACAGCACGCTTCCCCGAGCTGTAGAGAGATCTGTTTCAGCTGGACC"
                        "TGGACCAGAA";
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    std::vector<Ranges> ranges {
        Ranges(0, 17, false, 0, 17, false),
        Ranges(17, 42, false, 246, 271, true),
        Ranges(65, 89, false, 196, 220, true),
        Ranges(90, 155, false, 130, 195, true),
        Ranges(156, 219, false, 66, 129, true),
        Ranges(220, 268, false, 17, 65, true),
        Ranges(473, 549, false, 474, 550, false),
    };

    for (const auto &range : ranges) {
        ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
    bool check_inversions = true;

    std::vector<Ranges> expected = ranges;
    auto [chain, chain_score]
            = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);

    ASSERT_EQ(expected.size() + 2, chain.size()) << ::testing::PrintToString(chain);
    for (size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(expected[i], chain[i + 1]) << i;
    }

    auto [chain_approx, chain_score_approx]
            = chain_ranges_approx(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, check_inversions);
    EXPECT_LE(chain_score_approx, chain_score + 1e-6) << ::testing::PrintToString(chain_approx);
}

// The chain only has the first of the two reverse-complement seeds of an inversion, so
// reseeding the gap after it has to add the second one.
TEST(ChainingTest, ReseedTwoSeedInv) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string middle = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCATAGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCAT";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";

    // a substitution splits the inversion into two seeds
    const SOffset split = middle.size() / 2;
    std::string query_middle = middle;
    query_middle[split] = query_middle[split] == 'A' ? 'C' : 'A';
    query_middle = reverse_complement(query_middle);

    std::string target = shared_prefix + middle + shared_suffix;
    std::string query = shared_prefix + query_middle + shared_suffix;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    const SOffset inv_begin = shared_prefix.size();
    const SOffset inv_end = inv_begin + middle.size();

    Ranges begin(0, 0, false, 0, 0, false);
    Ranges prefix(0, inv_begin, false, 0, inv_begin, false);
    Ranges inv_first(inv_begin, inv_begin + split, false, inv_end - split, inv_end, true);
    Ranges inv_second(inv_begin + split + 1, inv_end, false, inv_begin, inv_end - split - 1, true);
    Ranges suffix(inv_end, target.size(), false, inv_end, query.size(), false);
    Ranges end(target.size(), target.size(), false, query.size(), query.size(), false);

    std::vector<Ranges> chain { begin, prefix, inv_first, suffix, end };
    auto [inv_starts, inv_ends] = compute_invs(target, query, query_rc, chain);

    SOffset k = 31;
    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), k);
    bool check_inversions = true;

    reseed_large_gaps(target_idx, query_idx, query_rc_idx, chain_score_model, chain, inv_starts, inv_ends, k,
                      [](SOffset, SOffset) { return true; }, 0.01, check_inversions);

    std::vector<Ranges> expected { begin, prefix, inv_first, inv_second, suffix, end };
    ASSERT_EQ(expected, chain) << ::testing::PrintToString(chain);

    for (const auto &range : chain) {
        EXPECT_TRUE(range.check_equal(target, query, query_rc)) << range;
        EXPECT_EQ(0, range.left_trim) << range;
        EXPECT_EQ(0, range.right_trim) << range;
    }

    size_t n = chain.size();
    EXPECT_EQ(std::vector<size_t>({ n, n, 2, 2, n, n }), inv_starts);
    EXPECT_EQ(std::vector<size_t>({ n, n, 3, 3, n, n }), inv_ends);
}

// The chain only has a piece from the middle of an inversion, and a forward stretch that
// it doesn't have either follows the inversion. The seed for that stretch reaches one
// base into the inversion, in the target and in the query. The reverse-complement seeds
// that reseeding adds stay whole, and the forward seed is trimmed there.
TEST(ChainingTest, ReseedTrimsForwardSeedAfterInv) {
    std::string shared_prefix = "TTTAGGATTGCAGATGATTTTGCTTTTAGTTATATTTTCCACACACTGTCCAGAATTACC";
    std::string middle = "AGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCATAGATGTTATACACAAAATGTCGAGCAGACTTCACTTGAGAAAACATTCTTTCTCAGGATTGCTGTGACGTGTAGGAGTATGAGCATAGCAGCAT";
    std::string shared_forward = "GGCATCGTTACGCTAGGATCCAATGCGTACGATTGCACCGTTAGCATGCAAGTCCGATAC";
    std::string shared_suffix = "CCAGTCACAACCTGCAATTGTGCGGCAAAGTGCAGCAAAGTATTTCCTAAATCTGCAAAC";

    // a substitution splits the inversion into two seeds
    const SOffset split = middle.size() / 2;
    std::string query_middle = middle;
    query_middle[split] = query_middle[split] == 'A' ? 'C' : 'A';
    query_middle = reverse_complement(query_middle);

    std::string target = shared_prefix + middle + shared_forward + shared_suffix;
    std::string query = shared_prefix + query_middle + shared_forward + shared_suffix;
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    SeqIndex query_rc_idx(query_rc);

    const SOffset inv_begin = shared_prefix.size();
    const SOffset inv_end = inv_begin + middle.size();
    const SOffset suffix_begin = inv_end + shared_forward.size();

    Ranges begin(0, 0, false, 0, 0, false);
    Ranges prefix(0, inv_begin, false, 0, inv_begin, false);
    Ranges inv_piece(inv_begin + 20, inv_begin + 80, false, inv_end - 80, inv_end - 20, true);
    Ranges suffix(suffix_begin, target.size(), false, suffix_begin, query.size(), false);
    Ranges end(target.size(), target.size(), false, query.size(), query.size(), false);

    // the inversion ends in the reverse complement of its first base, so the forward
    // seed after it starts one base early
    ASSERT_EQ(target[inv_end - 1], query[inv_end - 1]);
    ASSERT_NE(target[inv_end - 2], query[inv_end - 2]);

    // what reseeding should add: the two seeds of the inversion, and the forward seed
    // without the base that it shares with each of them
    Ranges inv_first(inv_begin, inv_begin + split, false, inv_end - split, inv_end, true);
    Ranges inv_second(inv_begin + split + 1, inv_end, false, inv_begin, inv_end - split - 1, true);
    Ranges forward(inv_end, suffix_begin, false, inv_end, suffix_begin, false);

    std::vector<Ranges> chain { begin, prefix, inv_piece, suffix, end };
    for (const auto &range : chain) {
        ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    auto [inv_starts, inv_ends] = compute_invs(target, query, query_rc, chain);

    SOffset k = 31;
    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), k);
    bool check_inversions = true;

    reseed_large_gaps(target_idx, query_idx, query_rc_idx, chain_score_model, chain, inv_starts, inv_ends, k,
                      [](SOffset, SOffset) { return true; }, 0.01, check_inversions);

    std::vector<Ranges> expected { begin, prefix, inv_first, inv_second, forward, suffix, end };
    ASSERT_EQ(expected, chain) << ::testing::PrintToString(chain);

    for (const auto &range : chain) {
        EXPECT_TRUE(range.check_equal(target, query, query_rc)) << range;
    }

    // The forward seed overlaps the opening seed in the query and the closing seed in
    // the target, by one base each, so one base is trimmed off its start. The seeds of
    // the inversion are not trimmed
    EXPECT_EQ(0, chain[2].left_trim);
    EXPECT_EQ(0, chain[2].right_trim);
    EXPECT_EQ(0, chain[3].left_trim);
    EXPECT_EQ(0, chain[3].right_trim);
    EXPECT_EQ(1, chain[4].left_trim);
    EXPECT_EQ(0, chain[4].right_trim);

    size_t n = chain.size();
    EXPECT_EQ(std::vector<size_t>({ n, n, 2, 2, n, n, n }), inv_starts);
    EXPECT_EQ(std::vector<size_t>({ n, n, 3, 3, n, n, n }), inv_ends);
}

// Random sequences to test the chainers on. The target is
// at least target_size bp of random sequence with short tandem repeats and palindromes
// in it. The query is the target cut into segments of 60 to 300 bp, of which a quarter
// are reverse-complemented, with a substitution every 20 to 90 bp and a short indel in
// a quarter of the segments.
static std::pair<std::string, std::string> random_target_and_query(std::mt19937 &gen, size_t target_size) {
    // these only depend on the values that gen gives, which are the same everywhere
    auto rnd = [&gen](size_t lo, size_t hi) -> size_t { return lo + gen() % (hi - lo + 1); };
    auto rnd_seq = [&gen](size_t n) {
        std::string seq(n, 'A');
        for (char &c : seq) {
            c = "ACGT"[gen() % 4];
        }
        return seq;
    };

    std::string target;
    while (target.size() < target_size) {
        size_t type = rnd(0, 99);
        if (type < 65) {
            target += rnd_seq(rnd(40, 200));
        } else if (type < 82) {
            std::string unit = rnd_seq(rnd(1, 4));
            for (size_t n = rnd(5, 15); n; --n) {
                target += unit;
            }
        } else {
            std::string arm = rnd_seq(rnd(15, 40));
            target += arm + rnd_seq(rnd(0, 6)) + reverse_complement(arm);
        }
    }

    std::string query;
    for (size_t pos = 0; pos < target.size();) {
        size_t len = std::min<size_t>(rnd(60, 300), target.size() - pos);
        std::string seg = target.substr(pos, len);
        pos += len;

        if (rnd(0, 99) < 25)
            seg = reverse_complement(seg);

        for (size_t i = rnd(20, 90); i < seg.size(); i += rnd(20, 90)) {
            seg[i] = seg[i] == 'A' ? 'C' : 'A';
        }

        if (rnd(0, 99) < 25 && seg.size() > 20) {
            size_t at = rnd(5, seg.size() - 10);
            if (rnd(0, 1)) {
                seg.erase(at, rnd(1, 5));
            } else {
                seg.insert(at, rnd_seq(rnd(1, 5)));
            }
        }

        query += seg;
    }

    return std::make_pair(std::move(target), std::move(query));
}

// An index reports to std::cerr when it is built, which is too much for the random
// cases. Nothing gets there while one of these is around
struct QuietCerr {
    QuietCerr() : cerr_buf(std::cerr.rdbuf(log.rdbuf())) {}
    ~QuietCerr() { restore(); }
    void restore() { std::cerr.rdbuf(cerr_buf); }

    std::ostringstream log;
    std::streambuf *cerr_buf;
};

static const size_t random_case_k = 16;
static const size_t random_case_num_anchors = 100;

// The sequences of a random case and its anchors, which are MEMs of at least 16 bp
// of them. There are always 100 anchors, so that a limit on how many of them a chainer
// looks back at means the same in every case. gen is the generator as the case left
// it, to draw further values for the case from.
struct RandomCase {
    unsigned seed;
    std::string target;
    std::string query;
    std::string query_rc;
    std::vector<Ranges> seeds;
    std::mt19937 gen;
};

// A fixed set of random cases. They only depend on the seeds here, so they are the
// same in every run
static const std::vector<RandomCase>& random_cases() {
    static const std::vector<RandomCase> cases = [] {
        const unsigned num_cases = 100;
        std::vector<RandomCase> cases(num_cases);
        QuietCerr quiet;

        for (unsigned seed = 1; seed <= num_cases; ++seed) {
            auto &[case_seed, target, query, query_rc, seeds, gen] = cases[seed - 1];
            case_seed = seed;

            // how many anchors a target of some size gives is only known once the
            // sequences are there, so make it larger until there are enough of them
            for (size_t target_size = 1000; seeds.size() < random_case_num_anchors; target_size += 250) {
                gen.seed(seed);
                std::tie(target, query) = random_target_and_query(gen, target_size);
                query_rc = reverse_complement(query);

                SeqIndex target_idx(target);
                seeds.clear();
                call_seeds(query, query_rc, target_idx, target, random_case_k,
                           [&seeds](Ranges &&range) { seeds.emplace_back(std::move(range)); },
                           SeedType::MEM);
            }

            // and then take anchors away at random until the right number is left
            while (seeds.size() > random_case_num_anchors) {
                seeds.erase(seeds.begin() + gen() % seeds.size());
            }
        }

        return cases;
    }();

    return cases;
}

// Calls check for each of the random cases. The generator is passed on, so that a check
// can draw further values for the case.
template <class Check>
static void for_each_random_case(const Check &check) {
    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), random_case_k);

    for (const auto &[seed, target, query, query_rc, seeds, case_gen] : random_cases()) {
        SCOPED_TRACE("random case " + std::to_string(seed));

        ASSERT_EQ(random_case_num_anchors, seeds.size());
        for (const auto &range : seeds) {
            ASSERT_TRUE(range.check_equal(target, query, query_rc)) << range;
        }

        QuietCerr quiet;
        SeqIndex target_idx(target);
        SeqIndex query_idx(query);
        SeqIndex query_rc_idx(query_rc);
        quiet.restore();

        std::mt19937 gen = case_gen;
        check(target_idx, query_idx, query_rc_idx, target, query, query_rc, seeds, chain_score_model, gen);
    }
}

// What has to hold for a chain after compute_invs() has trimmed its inversions
static void expect_valid_trimmed_chain(const std::string &target,
                                       const std::string &query,
                                       const std::string &query_rc,
                                       const std::vector<Ranges> &chain) {
    for (size_t i = 0; i < chain.size(); ++i) {
        SCOPED_TRACE("anchor " + std::to_string(i) + " of " + ::testing::PrintToString(chain));
        const Ranges &cur = chain[i];
        ASSERT_LE(cur.rbegin, cur.rend);
        ASSERT_LE(cur.qbegin, cur.qend);
        ASSERT_EQ(cur.rend - cur.rbegin, cur.qend - cur.qbegin);
        EXPECT_TRUE(cur.check_equal(target, query, query_rc));

        // only the two endpoints are empty
        EXPECT_EQ(i == 0 || i + 1 == chain.size(), cur.size() == 0);

        if (i == 0)
            continue;

        const Ranges &last = chain[i - 1];
        EXPECT_LE(last.rend, cur.rend);

        // a forward anchor and an inversion next to it don't overlap in the target
        if (last.qorientation != cur.qorientation) {
            EXPECT_LE(last.rend, cur.rbegin);
        }

        if (last.qorientation || !cur.qorientation)
            continue;

        // or in the query, where the first anchor of the inversion is before the next
        // forward anchor and its last anchor is after the previous one
        size_t i_end = i;
        while (i_end + 1 < chain.size() && chain[i_end + 1].qorientation) {
            ++i_end;
        }

        ASSERT_LT(i_end + 1, chain.size()) << "the inversion is not closed";
        EXPECT_LE(last.qend, chain[i_end].qbegin);
        EXPECT_LE(cur.qend, chain[i_end + 1].qbegin);
    }
}

// chain_ranges() on random sequences, without a limit on how far it looks back. Its
// chain has to be valid once it is trimmed. Any chain of the anchors without one of
// them is also a chain of all of the anchors, so removing an anchor can't raise the
// score. chain_ranges_approx() scores a chain in the same way and picks among fewer of
// them, so its chain can't score higher.
TEST(ChainingTest, RandomSequences) {
    for_each_random_case([](const SeqIndex &target_idx,
                            const SeqIndex &query_idx,
                            const SeqIndex &query_rc_idx,
                            const std::string &target,
                            const std::string &query,
                            const std::string &query_rc,
                            const std::vector<Ranges> &seeds,
                            const ChainScoreModel &chain_score_model,
                            std::mt19937 &gen) {
        std::vector<Ranges> ranges = seeds;
        auto [chain, chain_score]
                = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true);

        EXPECT_EQ(seeds, ranges);
        ASSERT_LT(2u, chain.size());

        auto [chain_approx, chain_score_approx]
                = chain_ranges_approx(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true);

        EXPECT_EQ(seeds, ranges);
        EXPECT_LE(chain_score_approx, chain_score + 1e-6)
            << "chain_ranges_approx(): " << ::testing::PrintToString(chain_approx) << "\n"
            << "chain_ranges(): " << ::testing::PrintToString(chain);

        std::vector<Ranges> trimmed = chain;
        auto [inv_starts, inv_ends] = compute_invs(target, query, query_rc, trimmed);
        EXPECT_EQ(trimmed.size(), inv_starts.size());
        EXPECT_EQ(trimmed.size(), inv_ends.size());
        expect_valid_trimmed_chain(target, query, query_rc, trimmed);
        compute_diag(target, query, query_rc, trimmed, inv_starts, inv_ends);

        for (size_t n = 4; n; --n) {
            size_t removed = gen() % seeds.size();
            std::vector<Ranges> fewer;
            for (size_t i = 0; i < seeds.size(); ++i) {
                if (i != removed)
                    fewer.push_back(seeds[i]);
            }

            auto [chain_fewer, chain_score_fewer]
                    = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, fewer, chain_score_model, true);

            if (!chain_fewer.empty()) {
                EXPECT_LE(chain_score_fewer, chain_score + 1e-6)
                    << "without " << seeds[removed] << ": " << ::testing::PrintToString(chain_fewer) << "\n"
                    << "with it: " << ::testing::PrintToString(chain);
            }
        }
    });
}

// chain_ranges() with a limit on how far back the forward anchor before an inversion
// can be from an anchor in it. It then finds a chain among fewer of them, which can't
// score higher than the best one and still has to be valid. With the number of anchors
// as the limit, nothing is left out, so this is the same as without a limit.
TEST(ChainingTest, LookbackOnRandomSequences) {
    for_each_random_case([](const SeqIndex &target_idx,
                            const SeqIndex &query_idx,
                            const SeqIndex &query_rc_idx,
                            const std::string &target,
                            const std::string &query,
                            const std::string &query_rc,
                            const std::vector<Ranges> &seeds,
                            const ChainScoreModel &chain_score_model,
                            std::mt19937&) {
        std::vector<Ranges> ranges = seeds;
        auto [chain_all, chain_score_all]
                = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true);

        for (size_t inv_lookback : { size_t(0), size_t(4), size_t(16) }) {
            SCOPED_TRACE("lookback " + std::to_string(inv_lookback));
            auto [chain, chain_score]
                    = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true, inv_lookback);

            ASSERT_LT(2u, chain.size());
            EXPECT_LE(chain_score, chain_score_all + 1e-6)
                << "with the limit: " << ::testing::PrintToString(chain) << "\n"
                << "without: " << ::testing::PrintToString(chain_all);

            auto [inv_starts, inv_ends] = compute_invs(target, query, query_rc, chain);
            expect_valid_trimmed_chain(target, query, query_rc, chain);
            compute_diag(target, query, query_rc, chain, inv_starts, inv_ends);
        }

        auto [chain_size, chain_score_size]
                = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true, seeds.size());
        EXPECT_EQ(chain_all, chain_size);
        EXPECT_EQ(chain_score_all, chain_score_size);
    });
}

// The limit that main() chains with. Nothing guarantees that it gives the best chain,
// but in these cases, which have 100 anchors, it does. The number of threads makes no
// difference to the chain.
TEST(ChainingTest, LookbackOfMainFindsBestChainOnRandomSequences) {
    for_each_random_case([](const SeqIndex &target_idx,
                            const SeqIndex &query_idx,
                            const SeqIndex &query_rc_idx,
                            const std::string &target,
                            const std::string &query,
                            const std::string &query_rc,
                            const std::vector<Ranges> &seeds,
                            const ChainScoreModel &chain_score_model,
                            std::mt19937&) {
        const size_t inv_lookback = 64;

        std::vector<Ranges> ranges = seeds;
        auto [chain_all, chain_score_all]
                = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true);

        auto [chain, chain_score]
                = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true, inv_lookback);

        EXPECT_NEAR(chain_score_all, chain_score, 1e-6)
            << "with the limit: " << ::testing::PrintToString(chain) << "\n"
            << "without: " << ::testing::PrintToString(chain_all);

        auto [chain_threads, chain_score_threads]
                = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges, chain_score_model, true, inv_lookback, 4);
        EXPECT_EQ(chain, chain_threads);
        EXPECT_EQ(chain_score, chain_score_threads);
    });
}

TEST(ChainingTest, MismatchScoring) {
    std::string seq = "GCTAGCTAGTAGCGATCTTGTATATATAAAGCTAGTGACGCATACGTGACGTGAGGAGAGGGGAGCATTACG";
    assert(seq.size() >= (entropy_k + 1) * 2);
    SeqIndex idx(seq);

    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 31);

    ASSERT_EQ(idx.get_entropy(seq), idx.get_entropy());

    long double all_match = chain_score_model.get_match_score_logodds(idx, seq);
    long double all_mismatch = chain_score_model.get_mismatch_score_logodds(idx, seq);
    EXPECT_GT(all_match, all_mismatch);

    for (size_t i = entropy_k + 1; i < seq.size() - entropy_k - 1; ++i) {
        std::string_view seq_prefix(seq.data(), i);
        std::string_view seq_suffix(seq.data() + i, seq.size() - i);

        long double match_score = chain_score_model.get_match_score_logodds(idx, seq_suffix);
        long double mismatch_score = chain_score_model.get_mismatch_score_logodds(idx, seq_prefix);
        long double split_score = match_score + mismatch_score;
        EXPECT_GT(all_match, split_score) << " = " << match_score << " + " << mismatch_score << "\t" << i << " / " << seq.size() << "\t" << seq_prefix << " vs. " << seq_suffix;
        EXPECT_LT(all_mismatch, split_score) << " = " << match_score << " + " << mismatch_score << "\t"  << i << " / " << seq.size() << "\t" << seq_prefix << " vs. " << seq_suffix;
    }
}