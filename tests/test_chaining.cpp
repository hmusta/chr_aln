#include <gtest/gtest.h>

#include "helpers.hpp"

#include <random>
#include <string>
#include <string_view>

#include "chain_lookup.hpp"
#include "chaining.hpp"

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
}

// A reverse-complement seed can either open an inversion or extend the one that an
// earlier reverse-complement seed opened, and which of the two has less penalty is only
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
}

// A real inversion with four reverse-complement seeds, in which the target has a
// palindrome. The palindrome also gives a short forward seed that ends where the
// first seed of the inversion starts in the query, so a gap from it to that seed
// looks cheap. Which forward seed an inversion is best opened after is only known
// with the forward seed that closes it: after the short seed, the inversion is worse
// once it is closed, and it would not have its first seed. Any chain of the seeds
// without the short one is also a chain of the seeds with it, so the score can't be
// lower.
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
}

// Two forward seeds and then an inversion with three reverse-complement seeds. The
// inversion can be opened after either of the two forward seeds, and which one is
// better is only known once it is closed. The chain with the later forward seed is the
// one with the least penalty then, so all of the seeds should be chained.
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
}

// A forward seed, an inversion with five reverse-complement seeds, and a forward seed.
// The inversion can be opened at each of its seeds, and which one is the best is only
// known once it is closed. The one opened at the first seed has the least penalty then,
// so all of the seeds should be chained.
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

    ASSERT_GT(chain.size(), 2) << ::testing::PrintToString(chain);
    chain.pop_back();
    chain.erase(chain.begin(), chain.begin() + 1);
    ASSERT_EQ(expected.size(), chain.size()) << ::testing::PrintToString(chain)
                                             << "\nvs.\n"
                                             << ::testing::PrintToString(expected);
    for (size_t i = 0; i < expected.size(); ++i) {
        EXPECT_EQ(expected[i], chain[i]) << i;
    }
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
// base into the inversion, in the target and in the query, so the reverse-complement
// seeds that reseeding adds have to be trimmed there.
TEST(ChainingTest, ReseedTrimsInvBeforeForwardSeed) {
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

    // what reseeding should add: the two seeds of the inversion without the base that
    // the forward seed takes from each of them, and the forward seed
    Ranges inv_first(inv_begin + 1, inv_begin + split, false, inv_end - split, inv_end - 1, true);
    Ranges inv_second(inv_begin + split + 1, inv_end - 1, false, inv_begin + 1, inv_end - split - 1, true);
    Ranges forward(inv_end - 1, suffix_begin, false, inv_end - 1, suffix_begin, false);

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

    // each seed of the inversion is trimmed once: the opening seed at its start, which
    // overlaps the forward seed in the query, and the closing seed at its end, which
    // overlaps it in the target
    EXPECT_EQ(1, chain[2].left_trim);
    EXPECT_EQ(0, chain[2].right_trim);
    EXPECT_EQ(0, chain[3].left_trim);
    EXPECT_EQ(1, chain[3].right_trim);

    size_t n = chain.size();
    EXPECT_EQ(std::vector<size_t>({ n, n, 2, 2, n, n, n }), inv_starts);
    EXPECT_EQ(std::vector<size_t>({ n, n, 3, 3, n, n, n }), inv_ends);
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

    // TODO: find a better way to set the bounds for i
    for (size_t i = entropy_k + 5; i < seq.size() - entropy_k - 5; ++i) {
        std::string_view seq_prefix(seq.data(), i);
        std::string_view seq_suffix(seq.data() + i, seq.size() - i);

        long double match_score = chain_score_model.get_match_score_logodds(idx, seq_suffix);
        long double mismatch_score = chain_score_model.get_mismatch_score_logodds(idx, seq_prefix);
        long double split_score = match_score + mismatch_score;
        EXPECT_GT(all_match, split_score) << " = " << match_score << " + " << mismatch_score << "\t" << i << " / " << seq.size() << "\t" << seq_prefix << " vs. " << seq_suffix;
        EXPECT_LT(all_mismatch, split_score) << " = " << match_score << " + " << mismatch_score << "\t"  << i << " / " << seq.size() << "\t" << seq_prefix << " vs. " << seq_suffix;
    }
}

// The cases below are the smallest ones that reach parts of the chainer that the cases
// above do not: where it leaves out seeds that cannot lower a penalty, where many
// forward seeds have about the same penalty, and inversions of more than one seed that
// need the query in the gaps around them to be inverted too.
namespace {

// A sequence that looks random but is always the same
std::string fixed_seq(unsigned seed, size_t len) {
    std::mt19937 gen(seed);
    std::string seq(len, 'A');
    for (char &c : seq) {
        c = "ACGT"[gen() % 4];
    }

    return seq;
}

// A query that is put together from copies of pieces of the target, with the anchor that
// each copy gives
struct ChainCase {
    std::string target;
    std::string query;
    std::vector<Ranges> anchors;

    // appends a copy of the target from begin to end to the query
    Ranges forward(size_t begin, size_t end) {
        anchors.emplace_back(begin, end, false, query.size(), query.size() + end - begin, false);
        query += target.substr(begin, end - begin);
        return anchors.back();
    }

    // appends the reverse complement of the target from begin to end to the query
    Ranges inverted(size_t begin, size_t end) {
        anchors.emplace_back(begin, end, false, query.size(), query.size() + end - begin, true);
        query += reverse_complement(target.substr(begin, end - begin));
        return anchors.back();
    }

    // The anchors of the best chain, without the two empty ones at its ends
    std::vector<Ranges> chain(bool chain_inversions = true, size_t nthreads = 1, ChainScore *score = nullptr) const {
        std::string query_rc = reverse_complement(query);
        SeqIndex target_idx(target);
        SeqIndex query_idx(query);
        SeqIndex query_rc_idx(query_rc);
        for (const Ranges &anchor : anchors) {
            EXPECT_TRUE(anchor.check_equal(target, query, query_rc)) << anchor;
        }

        ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
        std::vector<Ranges> ranges = anchors;
        auto [chain, chain_score] = chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc,
                                                 ranges, chain_score_model, chain_inversions, nthreads);
        if (score)
            *score = chain_score;

        if (chain.size() < 2)
            return {};

        EXPECT_EQ(0u, chain.front().size());
        EXPECT_EQ(0u, chain.back().size());
        return std::vector<Ranges>(chain.begin() + 1, chain.end() - 1);
    }

    // the same for the chain without inversions, found in one of the ways that
    // chain_forward_ranges() has
    std::vector<Ranges> chain_forward(ForwardChaining method, ChainPenalty first_bound = 0) const {
        SeqIndex target_idx(target);
        SeqIndex query_idx(query);
        ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
        auto [chain, chain_score] = chain_forward_ranges(target_idx, query_idx, target, query, anchors,
                                                         chain_score_model, 1, false, method, first_bound);
        if (chain.size() < 2)
            return {};

        return std::vector<Ranges>(chain.begin() + 1, chain.end() - 1);
    }
};

} // namespace

// A short inverted seed next to two forward seeds that follow each other directly. The
// step between the two has no penalty and opening an inversion has one, so the inverted
// seed is not in the chain.
TEST(ChainingTest, SpuriousShortInvSeedIsSkipped) {
    ChainCase c;
    c.target = fixed_seq(1, 300);
    Ranges first = c.forward(0, 150);
    Ranges second = c.forward(150, 300);
    c.inverted(140, 156);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain());
}

// Two forward seeds that follow each other directly, a forward seed after them in the
// target whose query is before theirs, so that it has a high penalty, and a short
// inverted seed before and after it. Neither inverted seed can pay for opening an
// inversion in a chain through the first two forward seeds, and no chain through the
// third one has less penalty than that chain. So the chain is the first two.
TEST(ChainingTest, InvSeedIsOnlyTriedWithSeedsItCanImprove) {
    ChainCase c;
    c.target = fixed_seq(2, 260);
    c.forward(210, 230);
    Ranges first = c.forward(0, 100);
    Ranges second = c.forward(100, 200);
    c.inverted(95, 111);
    c.inverted(232, 248);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain());
}

// 65 forward seeds of which none can follow another, since their order in the query is
// reversed, so the chains up to them all have about the same penalty and the end has
// to try many of them. The one in the middle is on the diagonal and makes the best
// chain. The result does not depend on the number of threads.
TEST(ChainingTest, MoreForwardSeedsThanOneBlock) {
    const size_t num_seeds = 65;
    const size_t len = 30;
    ChainCase c;
    c.target = fixed_seq(3, num_seeds * len);
    for (size_t i = num_seeds; i-- > 0; ) {
        c.forward(i * len, (i + 1) * len);
    }

    const size_t mid = num_seeds / 2;
    Ranges middle(mid * len, (mid + 1) * len, false, mid * len, (mid + 1) * len, false);

    ChainScore score = 0;
    EXPECT_EQ(std::vector<Ranges>({ middle }), c.chain(true, 1, &score));

    ChainScore score_threads = 0;
    EXPECT_EQ(std::vector<Ranges>({ middle }), c.chain(true, 4, &score_threads));
    EXPECT_EQ(score, score_threads);
}

// An inversion of 200 bases of which only two seeds off its centre were found: 10 bases
// are missing on one side and 68 on the other. The gaps around the seeds only have the
// same length in the target and in the query if the query in them is inverted too, so
// the chain needs that reading for an inversion of more than one seed.
TEST(ChainingTest, InvSeedsOffCentreUseInvertedGaps) {
    ChainCase c;
    c.target = fixed_seq(4, 400);
    Ranges prefix = c.forward(0, 100);
    c.query += reverse_complement(c.target.substr(100, 200));
    Ranges suffix = c.forward(300, 400);

    Ranges inv_first(110, 170, false, 230, 290, true);
    Ranges inv_second(172, 232, false, 168, 228, true);
    c.anchors.emplace_back(inv_first);
    c.anchors.emplace_back(inv_second);

    EXPECT_EQ(std::vector<Ranges>({ prefix, inv_first, inv_second, suffix }), c.chain());
}

// Without inversions, the last seed can be reached from a long seed whose query comes
// before the inversion. With them, the seed after the inversion has much less penalty
// than it had, so the step from it to the last seed has to be tried too, also if it is
// not the one that the best chain without inversions has.
TEST(ChainingTest, HopFromSeedAfterInvBeatsForwardOnlyPredecessor) {
    ChainCase c;
    c.target = fixed_seq(5, 520);
    Ranges prefix = c.forward(0, 60);
    Ranges before_inv = c.forward(300, 400);
    Ranges inv = c.inverted(60, 260);
    Ranges after_inv = c.forward(260, 300);
    c.query += fixed_seq(6, 120);
    Ranges last = c.forward(420, 520);
    std::ignore = before_inv;

    EXPECT_EQ(std::vector<Ranges>({ prefix, inv, after_inv, last }), c.chain());
}

// Two inverted seeds in a repeat that is its own reverse complement, so they overlap
// in the target. The forward seed before them overlaps the first one by 6 bases, and
// what is left of it then starts after the second one does. So the two cannot be in one
// inversion, and the chain has the longer one of them alone.
TEST(ChainingTest, OverlappingInvSeedsAfterTrimmedFirstSeed) {
    std::string repeat;
    for (size_t i = 0; i < 40; ++i) {
        repeat += "ACGT";
    }

    ChainCase c;
    c.target = fixed_seq(7, 100) + repeat + fixed_seq(8, 100);
    c.query = c.target;

    Ranges prefix(0, 106, false, 0, 106, false);
    Ranges suffix(260, 360, false, 260, 360, false);
    Ranges inv_first(100, 184, false, 176, 260, true);
    Ranges inv_second(104, 204, false, 100, 200, true);
    c.anchors = { prefix, suffix, inv_first, inv_second };

    EXPECT_EQ(std::vector<Ranges>({ prefix, inv_second, suffix }), c.chain());
}

// A forward seed that begins inside the seed before it in the target: 36 bases of the
// target are in the query twice. The seeds before a seed are looked up by the least
// penalty that a step from them can have, but not the ones that overlap it, since less
// of the seed is left after these. They are all tried, and here the chain needs one of
// them.
TEST(ChainingTest, ForwardSeedAfterSeedItOverlapsInTarget) {
    ChainCase c;
    c.target = fixed_seq(5, 100);
    Ranges first = c.forward(0, 72);
    Ranges second = c.forward(36, 100);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain(false));
    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain());
}

// Two forward seeds with 4 more bases between them in the target than in the query, so
// the step between them has a gap. The seeds before a seed are looked up by the least
// penalty that a step from them can have, which is not the penalty that it has, so the
// lookup has to go on after the first one that it finds.
TEST(ChainingTest, BestSeedBeforeIsNotTheFirstOneLookedUp) {
    ChainCase c;
    c.target = fixed_seq(3, 100);
    Ranges first = c.forward(8, 32);
    Ranges second = c.forward(36, 100);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain(false));
    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain());
}

// Three inverted seeds and no forward one. The chain with the least penalty is an
// inversion of the longest seed and the seed after it in the target. An inversion is
// chained from each seed that can be its first one, and the one of that seed alone is
// tried before the ones that go on from it, so the best inversion is not the first one
// that is tried.
TEST(ChainingTest, BestInversionIsNotTheFirstOneTried) {
    ChainCase c;
    c.target = fixed_seq(31, 300);
    c.query = fixed_seq(141, 1);
    Ranges last = c.inverted(150, 230);
    Ranges first = c.inverted(30, 130);
    c.inverted(60, 134);

    EXPECT_EQ(std::vector<Ranges>({ first, last }), c.chain());
}

// Without inversions, the chain is the one with the least penalty, and an anchor is only
// tried after the anchors that it can follow within the bound on that penalty. Four seeds
// that follow each other directly have no penalty at all, so the bound stays at its
// first value, and the first seed is too far before the last one to be tried with it.
// The chain still has all four.
TEST(ChainingTest, ForwardSeedsOutsideTheWindowAreNotNeeded) {
    ChainCase c;
    c.target = fixed_seq(9, 8000);
    std::vector<Ranges> seeds;
    for (size_t begin = 0; begin < c.target.size(); begin += 2000) {
        seeds.emplace_back(c.forward(begin, begin + 2000));
    }

    EXPECT_EQ(seeds, c.chain(false));
}

// Two forward seeds with four bases between them in the target and one in the query, so
// the first seed and the start of the chain are both on lower diagonals than the second
// seed. In the lookup for the second seed, the start comes up first, since the least
// penalty that a chain through it can have is lower. The chain through the first seed
// has the lower penalty, so the lookup has to go on after the first anchor that it
// finds.
TEST(ChainingTest, BestForwardSeedBeforeIsNotTheFirstOneLookedUpByPenalty) {
    ChainCase c;
    c.target = fixed_seq(39, 120);
    Ranges first = c.forward(44, 64);
    c.query += fixed_seq(133, 1);
    Ranges second = c.forward(68, 120);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain(false));
}

// The example with which the paper that the chainer without inversions follows shows
// that ChainX could miss the best chain (Observation 2 of Rizzo, Caceres and Makinen,
// "Practical colinear chaining on sequences revisited"), with every length times six and
// the first seed 400 bases longer. The query is the target, which has three copies of 12
// bases in a row. The first and the last seed are on the diagonal, and the two in
// between match two of the copies with the two after or before them. The best chain has
// the first and the last seed, with an unanchored stretch of 18 bases between them.
//
// ChainX left out an anchor before another one if the two begin more bases apart than
// its bound. The first seed begins 424 bases before the last one, though it ends 18
// bases before it. So with a bound of 423, ChainX goes from the first seed through one
// of the others, which takes two gaps of 12 bases, and since the penalty of that is
// within the bound, it stops there. With a bound of 424, the last seed is tried after
// the first one. In the paper, a gap base has a penalty of one and a seed has none, so
// the two gaps are within a bound of 9. Here a gap base has more than two and a base of
// a seed has its match penalty, so the first seed has to begin further back for the
// bound to leave it out and still have the chain within it, and its bases are four that
// repeat, each after three other ones, which is what has the least match penalty.
TEST(ChainingTest, BestChainOfTheChainXCounterexample) {
    const std::string copy = fixed_seq(11, 12);
    std::string begin;
    while (begin.size() < 400) {
        begin += "ACGT";
    }

    ChainCase c;
    c.target = begin + copy + copy + copy + fixed_seq(12, 6);
    c.query = c.target;

    Ranges first(0, 406, false, 0, 406, false);
    Ranges copy_before(400, 424, false, 412, 436, false);
    Ranges copy_after(412, 436, false, 400, 424, false);
    Ranges last(424, 442, false, 424, 442, false);
    c.anchors = { first, copy_before, copy_after, last };

    const std::vector<Ranges> best({ first, last });
    EXPECT_EQ(best, c.chain(false));
    EXPECT_EQ(best, c.chain());
    EXPECT_EQ(best, c.chain_forward(ForwardChaining::LOOKUPS));
    EXPECT_EQ(best, c.chain_forward(ForwardChaining::BOUNDS));
    EXPECT_EQ(best, c.chain_forward(ForwardChaining::BOUNDS, 423));

    // with a bound that no chain is within, the passes go on until one is
    EXPECT_EQ(best, c.chain_forward(ForwardChaining::LOOKUPS, 1));

    const std::vector<Ranges> chainx = c.chain_forward(ForwardChaining::CHAINX, 423);
    ASSERT_EQ(3u, chainx.size());
    EXPECT_EQ(first, chainx[0]);
    EXPECT_TRUE(chainx[1] == copy_before || chainx[1] == copy_after) << chainx[1];
    EXPECT_EQ(last, chainx[2]);

    EXPECT_EQ(best, c.chain_forward(ForwardChaining::CHAINX, 424));
}

// Two forward seeds with 160 bases of the query between them. A gap in the query has
// nothing for its bases, whichever they are, so it has much less than a stretch of that
// many, and what is taken as the least that the two seeds can have between them must
// not be more than that. If it is, a chain through both seems to have more than the
// best chain without inversions, and they are left out.
TEST(ChainingTest, GapOfOneRepeatedBaseInQueryIsNotRuledOut) {
    ChainCase c;
    c.target = fixed_seq(1, 80);
    c.inverted(8, 32);
    Ranges first = c.forward(0, 40);
    c.query += std::string(160, 'A');
    Ranges second = c.forward(40, 80);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain(false));
    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain());
}

// The same with 160 bases of the target that are all the same base. A gap in the target
// has the entropy of its bases, which is next to nothing for these, so it has much less
// than a gap of as many other bases, and less than a stretch of that many.
TEST(ChainingTest, GapOfOneRepeatedBaseInTargetIsNotRuledOut) {
    ChainCase c;
    c.target = fixed_seq(1, 40) + std::string(160, 'A') + fixed_seq(2, 40);
    c.inverted(8, 32);
    Ranges first = c.forward(0, 40);
    Ranges second = c.forward(200, 240);

    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain(false));
    EXPECT_EQ(std::vector<Ranges>({ first, second }), c.chain());
}

// A gap has at least get_min_run_base() plus get_min_run_rate() for each of the bases
// that are gapped in it, for each run of bases of a target that has bases of all kinds
// and bases that repeat, and the same for the query.
TEST(ChainLookupTest, GapHasAtLeastTheRatesOfItsBases) {
    const std::string target = fixed_seq(5, 20) + std::string(12, 'A') + "CACACACACA" + fixed_seq(6, 8);
    const std::string query = fixed_seq(7, 10) + "GTTGTTGTTGTT" + fixed_seq(8, 10);
    const std::vector<Ranges> anchors;
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
    ChainLookup lookup(target_idx, query_idx, target, query, chain_score_model, anchors);
    ASSERT_LT(0, lookup.get_min_run_base());

    for (bool in_query : { false, true }) {
        const std::string_view seq = in_query ? query : target;
        for (size_t begin = 0; begin < seq.size(); ++begin) {
            ChainPenalty min_penalty = lookup.get_min_run_base();
            for (size_t end = begin + 1; end <= seq.size(); ++end) {
                min_penalty += lookup.get_min_run_rate();
                const std::string_view run = seq.substr(begin, end - begin);
                const ChainStep step{ in_query ? std::string_view() : run, in_query ? run : std::string_view(), 0 };
                EXPECT_LE(min_penalty, lookup.get_penalty(step) + ChainLookup::slack)
                    << in_query << " " << begin << " " << end;
            }
        }
    }
}

// Three seeds on one diagonal with 10 unanchored bases between them. The anchors before
// the last one come up in the order of the least penalty of a chain through them, which
// is what they were added with plus at least something for the stretch up to the last
// seed: the nearer one first if both start from nothing, and the further one first if
// the nearer one starts from much more. That least penalty is never above the penalty
// of the chain. Once the anchors are taken out again, none comes up.
TEST(ChainLookupTest, AnchorsComeUpByWhatTheyWereAddedWith) {
    const std::string target = fixed_seq(13, 140);
    const std::string query = target;
    const std::vector<Ranges> anchors({ Ranges(0, 40, false, 0, 40, false),
                                        Ranges(50, 90, false, 50, 90, false),
                                        Ranges(100, 140, false, 100, 140, false) });
    SeqIndex target_idx(target);
    SeqIndex query_idx(query);
    ChainScoreModel chain_score_model(ScoreModel(0.005, 0.007, 0.02, 26), 16);
    ChainLookup lookup(target_idx, query_idx, target, query, chain_score_model, anchors);
    ASSERT_TRUE(lookup.has_lookups());

    ChainLookup::TreeRanges tree_ranges;
    std::vector<size_t> found;
    auto look_up = [&](const std::vector<ChainPenalty> &added) {
        found.clear();
        lookup.for_each_before(2, tree_ranges, [&](size_t j, ChainPenalty min_penalty) {
            found.emplace_back(j);
            const ChainPenalty penalty = added[j] + lookup.get_penalty(lookup.get_step(anchors[j], anchors[2]));
            EXPECT_GE(min_penalty, added[j]);
            EXPECT_LE(min_penalty, penalty + ChainLookup::slack);
            return true;
        });
    };

    lookup.add(0, 0);
    lookup.add(1, 0);
    look_up({ 0, 0 });
    EXPECT_EQ(std::vector<size_t>({ 1, 0 }), found);

    lookup.clear();
    EXPECT_FALSE(lookup.is_added(0));
    look_up({ 0, 0 });
    EXPECT_TRUE(found.empty());

    lookup.add(0, 0);
    lookup.add(1, 1000);
    look_up({ 0, 1000 });
    EXPECT_EQ(std::vector<size_t>({ 0, 1 }), found);
}
