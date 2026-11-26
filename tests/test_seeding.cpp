#include <gtest/gtest.h>

#include "repeat_aligner.hpp"

#include <string>
#include <string_view>

TEST(SeedTest, CallMAMs) {
    std::string target = "ATGC";
    SeqIndex target_idx(target);
    std::string query = "ATGC";
    std::string query_rc = "GCAT";

    std::vector<Ranges> mums;
    call_seeds(query, query_rc, target_idx, target, 4, [&mums](Ranges&& mum) {
        mums.emplace_back(std::move(mum));
    }, SeedType::MAM);

    ASSERT_EQ(1u, mums.size());
    EXPECT_EQ(mums[0], Ranges(0, 4, false, 0, 4, false));
}

TEST(SeedTest, CallMAMsWithN) {
    std::string target = "ATGCN";
    SeqIndex target_idx(target);
    std::string query = "ATGCN";
    std::string query_rc = "NGCAT";

    std::vector<Ranges> mums;
    call_seeds(query, query_rc, target_idx, target, 4, [&mums](Ranges&& mum) {
        mums.emplace_back(std::move(mum));
    }, SeedType::MAM);

    ASSERT_EQ(1u, mums.size());
    EXPECT_EQ(mums[0], Ranges(0, 4, false, 0, 4, false));
}

TEST(SeedTest, Complexity) {
    std::string complex = "GCTAGCTAGTAGCGATCTTGTATATATAAAGCTAGTGAC";
    std::string med =     "ATATATATATATATATATATATATATATATATATATATA";
    std::string low =     "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";

    SeqIndex complex_idx(complex);
    SeqIndex med_idx(med);
    SeqIndex low_idx(low);

    long double complex_entropy = complex_idx.get_entropy();
    long double med_entropy = med_idx.get_entropy();
    long double low_entropy = low_idx.get_entropy();

    EXPECT_GT(complex_entropy, med_entropy) << complex_entropy << " vs. " << med_entropy;
    EXPECT_GT(med_entropy, low_entropy) << med_entropy << " vs. " << low_entropy;

    std::cerr << complex_entropy << " > " << med_entropy << " > " << low_entropy << std::endl;
}