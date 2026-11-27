#include <gtest/gtest.h>

#include "helpers.hpp"

#include <string>
#include <string_view>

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