#include <gtest/gtest.h>

#include "repeat_aligner.hpp"

#include <algorithm>
#include <string>
#include <string_view>
#include <vector>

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

// MUMmer finds MEMs by keeping two matches of the current query position in its suffix
// array, the minimum-length one and the longest one, and moving both to the next
// position with a suffix link. It gives up on a link that takes too many steps, which
// happens when the match is much more frequent without its first base. Up to v4.0.1,
// it only checks this for the minimum-length match (mummer4/mummer#235), and after
// that it reports matches that are longer than what really matches.
//
// Here, the target has a run of A that is long enough for the link to be given up on.
// The query has G + 20 A. Its longest match, G + 20 A, is only at the start of the
// run, and without the G it is everywhere in the run, so that link is given up on.
// Its minimum-length match, G + 19 A, is also before a second, short run. These two
// places are the first and the last of all the places with 19 A in the suffix array,
// so that link takes no steps at all and is kept.
TEST(SeedTest, CallMEMsInLongRepeat) {
    const size_t min_length = 20;
    const size_t run_length = 600;

    std::string target_begin = "CTGACTGCATCGTACGTCAGTCGATCAGTC";
    std::string query_begin = "TACGTTGCAACGGTCA";

    std::string target = target_begin
                            + "G" + std::string(run_length, 'A') + "C"
                            + "TCGATGCATGCTAGCTAGTCGATCGTAGCT"
                            + "G" + std::string(min_length - 1, 'A') + "T"
                            + "GACTAGCTGATCGTCAGCTAGCATCGATGC";
    std::string query = query_begin
                            + "G" + std::string(min_length, 'A') + "T"
                            + "CCGTATGGCTTACGAT";
    std::string query_rc = reverse_complement(query);
    SeqIndex target_idx(target);

    std::vector<Ranges> seeds;
    call_seeds(query, query_rc, target_idx, target, min_length, [&seeds](Ranges&& seed) {
        seeds.emplace_back(std::move(seed));
    }, SeedType::MEM);

    // G + 20 A at the start of the run
    Ranges run_begin(target_begin.size(), target_begin.size() + min_length + 1, false,
                     query_begin.size(), query_begin.size() + min_length + 1, false);
    EXPECT_NE(seeds.end(), std::find(seeds.begin(), seeds.end(), run_begin));

    size_t num_inexact = 0;
    std::string first_inexact;
    for (const auto &seed : seeds) {
        bool exact = seed.rbegin >= 0 && seed.qbegin >= 0
                        && seed.rend <= static_cast<SOffset>(target.size())
                        && seed.qend <= static_cast<SOffset>(query.size())
                        && seed.rend - seed.rbegin == seed.qend - seed.qbegin
                        && seed.rend - seed.rbegin >= static_cast<SOffset>(min_length)
                        && seed.get_seq_from_target(target) == seed.get_seq_from_query(query, query_rc);
        if (!exact && !num_inexact++)
            first_inexact = ::testing::PrintToString(seed);
    }

    EXPECT_EQ(0u, num_inexact) << "of " << seeds.size() << " seeds, e.g., " << first_inexact;
}
