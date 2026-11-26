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

    SOffset max_gap = max_offset;
    ScoreModel score_model(0.005, 0.007, 0.02, 26);
    ChainScoreModel chain_score_model(score_model, 31, max_gap);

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

    SOffset max_gap = max_offset;
    ScoreModel score_model(0.005, 0.007, 0.02, 26);
    ChainScoreModel chain_score_model(score_model, 31, max_gap);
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

    SOffset max_gap = max_offset;
    ScoreModel score_model(0.005, 0.007, 0.02, 26);
    ChainScoreModel chain_score_model(score_model, 31, max_gap);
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

TEST(ChainingTest, MismatchScoring) {
    std::string seq = "GCTAGCTAGTAGCGATCTTGTATATATAAAGCTAGTGACGCATACGTGACGTGAGGAGAGGGGAGCATTACG";
    SeqIndex idx(seq);

    SOffset max_gap = max_offset;
    ScoreModel score_model(0.005, 0.007, 0.02, 26);
    ChainScoreModel chain_score_model(score_model, 31, max_gap);

    ASSERT_EQ(idx.get_entropy(seq), idx.get_entropy());

    long double all_match = chain_score_model.get_match_score_logodds(idx, seq);
    long double all_mismatch = chain_score_model.get_mismatch_score_logodds(idx, seq);
    EXPECT_GT(all_match, all_mismatch);

    for (size_t i = 1; i < seq.size() - 1; ++i) {
        std::string_view seq_prefix(seq.data(), i);
        std::string_view seq_suffix(seq.data() + i, seq.size() - i);

        long double match_score = chain_score_model.get_match_score_logodds(idx, seq_suffix);
        long double mismatch_score = chain_score_model.get_mismatch_score_logodds(idx, seq_prefix);
        long double split_score = match_score + mismatch_score;
        EXPECT_GT(all_match, split_score) << " = " << match_score << " + " << mismatch_score << "\t" << i << " / " << seq.size() << "\t" << seq_prefix << " vs. " << seq_suffix;
        EXPECT_LT(all_mismatch, split_score) << " = " << match_score << " + " << mismatch_score << "\t"  << i << " / " << seq.size() << "\t" << seq_prefix << " vs. " << seq_suffix;
    }
}