#include <gtest/gtest.h>

#include "chaining_score_model.h"
#include "helpers.hpp"
#include "helpers_kmer_prob.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "max_tree.hpp"
#include "monotone_diagonal_profile.hpp"
#include "offset_vector.hpp"
#include "readers.hpp"

// ------------------------------------------------------------ OffsetVector --

TEST(OffsetVectorTest, DeallocFrontKeepsLogicalIndices) {
    OffsetVector<int> v;
    v.emplace_back(10);
    v.emplace_back(11);
    v.emplace_back(12);

    EXPECT_EQ(3u, v.size());
    EXPECT_EQ(3u, v.alloc_size());
    EXPECT_EQ(0u, v.offset());
    EXPECT_EQ(10, v[0]);

    v.dealloc_front(2);

    // indices stay logical: v[2] is still the third element pushed
    EXPECT_EQ(3u, v.size());
    EXPECT_EQ(1u, v.alloc_size());
    EXPECT_EQ(2u, v.offset());
    EXPECT_EQ(12, v[2]);
}

// clear() used to drop the elements without resetting the offset, so an
// emptied vector still reported a non-zero size and mis-indexed everything.
TEST(OffsetVectorTest, ClearResetsOffset) {
    OffsetVector<int> v;
    v.emplace_back(1);
    v.emplace_back(2);
    v.emplace_back(3);
    v.dealloc_front(2);
    ASSERT_EQ(2u, v.offset());

    v.clear();

    EXPECT_EQ(0u, v.size());
    EXPECT_EQ(0u, v.alloc_size());
    EXPECT_EQ(0u, v.offset());
}

TEST(OffsetVectorTest, ResizeGrowsPastTheOffset) {
    OffsetVector<int> v;
    v.emplace_back(1);
    v.emplace_back(2);
    v.dealloc_front();
    ASSERT_EQ(1u, v.offset());

    v.resize(5);
    EXPECT_EQ(5u, v.size());
    EXPECT_EQ(4u, v.alloc_size());
    EXPECT_EQ(2, v[1]);
}

// -------------------------------------------------------------- ScoreModel --

TEST(ScoreModelTest, DefaultIsEditDistance) {
    ScoreModel model;
    EXPECT_EQ("Edit distance", model.get_model_str());
}

TEST(ScoreModelTest, ZeroGapOpenIsLinear) {
    // o1 == o2 == 0 and e1 == e2: no affine component
    ScoreModel model(2, -4, 0, -2, 0, -2, 0, 0);
    EXPECT_EQ("Gap linear", model.get_model_str());
}

// A single-piece affine model used to be reported as "Gap linear", because the
// classifier tested `gap_open_s > 0` while the constructor asserts it is <= 0.
TEST(ScoreModelTest, NegativeGapOpenIsAffine) {
    ScoreModel model(2, -4, -4, -2, -4, -2, 0, 0);
    ASSERT_LT(model.gap_open_s, 0);
    EXPECT_EQ("Gap affine", model.get_model_str());
}

TEST(ScoreModelTest, DifferingPiecesAreTwoPieceAffine) {
    ScoreModel model(2, -4, -4, -2, -8, -1, 0, 0);
    EXPECT_EQ("2-piece gap affine", model.get_model_str());

    // the long-gap piece must be cheaper beyond the switch length
    ASSERT_GT(model.gap_switch, 1);
    ASSERT_LT(model.gap_switch, max_offset);
    EXPECT_LE(model.get_gap_penalty(model.gap_switch),
              model.gap_open_p + model.gap_ext_p * model.gap_switch);
}

TEST(ScoreModelTest, GapPenaltyTakesTheCheaperPiece) {
    ScoreModel model(2, -4, -4, -2, -8, -1, 0, 0);
    for (SOffset len = 1; len < 20; ++len) {
        EXPECT_EQ(std::min(model.gap_open_p + model.gap_ext_p * len,
                           model.gap_open2_p + model.gap_ext2_p * len),
                  model.get_gap_penalty(len)) << "at length " << len;
    }
    EXPECT_EQ(0u, model.get_gap_penalty(0));
}

// ---------------------------------------------------------------- sequence --

TEST(SequenceTest, SanitizeNucUpperCases) {
    EXPECT_EQ('A', sanitize_nuc('a'));
    EXPECT_EQ('C', sanitize_nuc('c'));
    EXPECT_EQ('G', sanitize_nuc('g'));
    EXPECT_EQ('T', sanitize_nuc('t'));
    EXPECT_EQ('N', sanitize_nuc('n'));
}

// Bytes with the high bit set used to index seq_ntext_table at a negative
// offset, because the char was cast to a signed type.
TEST(SequenceTest, SanitizeNucMapsHighBytesToN) {
    for (int byte : { 0x80, 0xA5, 0xC3, 0xFF }) {
        EXPECT_EQ('N', sanitize_nuc(static_cast<char>(byte)))
            << "byte 0x" << std::hex << byte;
    }
}

TEST(SequenceTest, ReverseComplementRoundTrips) {
    const std::string fw = "ACGTACGGTTCA";
    const std::string rc = reverse_complement(fw);

    EXPECT_EQ(fw.size(), rc.size());
    EXPECT_EQ("TGAACCGTACGT", rc);
    EXPECT_EQ(fw, reverse_complement(rc));
    EXPECT_TRUE(is_reverse_complement(fw, rc));
}

TEST(SequenceTest, ReverseComplementHandlesAmbiguityCodes) {
    // N is its own complement, R<->Y, K<->M, B<->V, D<->H, S and W are self
    EXPECT_EQ("N", reverse_complement("N"));
    EXPECT_EQ("Y", reverse_complement("R"));
    EXPECT_EQ("R", reverse_complement("Y"));
    EXPECT_EQ("M", reverse_complement("K"));
    EXPECT_EQ("S", reverse_complement("S"));
    EXPECT_EQ("W", reverse_complement("W"));
}

// The complement table is indexed by the character, so a byte >= 0x80 used to
// read out of bounds. Such bytes have no complement and map to themselves.
TEST(SequenceTest, ReverseComplementHandlesHighBytes) {
    std::string fw = "ACGT";
    fw.push_back(static_cast<char>(0xC3));

    const std::string rc = reverse_complement(fw);
    ASSERT_EQ(fw.size(), rc.size());
    EXPECT_EQ(static_cast<char>(0xC3), rc.front());
    EXPECT_EQ("ACGT", rc.substr(1));
}

TEST(SequenceTest, IsReverseComplementRejectsMismatches) {
    // ACGT is a palindrome, so it really is its own reverse complement
    EXPECT_TRUE(is_reverse_complement("ACGT", "ACGT"));

    // ACGG is not
    EXPECT_FALSE(is_reverse_complement("ACGG", "ACGG"));
    EXPECT_TRUE(is_reverse_complement("ACGG", "CCGT"));

    // differing lengths never match
    EXPECT_FALSE(is_reverse_complement("ACGT", "ACG"));
}

TEST(SequenceTest, HasLargeGapCountsNsPerSequence) {
    const std::string clean(100, 'A');
    const std::string gappy(100, 'N');

    EXPECT_FALSE(has_large_gap(clean, clean, 10));
    EXPECT_TRUE(has_large_gap(gappy, clean, 10));
    EXPECT_TRUE(has_large_gap(clean, gappy, 10));
}

TEST(SequenceTest, NucleotideSetsOfIupacCharacters) {
    EXPECT_EQ("A", n_sets['A']);
    EXPECT_EQ("T", n_sets['U']);
    EXPECT_EQ("AG", n_sets['R']);
    EXPECT_EQ("CGT", n_sets['B']);
    EXPECT_EQ("ACGT", n_sets['N']);
    EXPECT_EQ(n_sets['R'], n_sets['r']);
}

TEST(SequenceTest, OtherCharactersHaveNoNucleotides) {
    for (unsigned char c : { 'X', 'x', '-', '*', '\0', '\xFF' }) {
        EXPECT_TRUE(n_sets[c].empty()) << "character " << static_cast<int>(c);
    }
}

// the probability of a character is the sum over the nucleotides that it stands for
TEST(SequenceTest, CharacterProbabilitiesAreSumsOverTheirNucleotides) {
    EXPECT_EQ(alph_probs[0], n_probs['A']);
    EXPECT_EQ(alph_probs[3], n_probs['U']);
    EXPECT_EQ(alph_probs[0] + alph_probs[2], n_probs['R']);
    EXPECT_EQ(alph_probs[1] + alph_probs[2] + alph_probs[3], n_probs['b']);
    EXPECT_EQ(1.0L, n_probs['N']);
    EXPECT_EQ(0.0L, n_probs['X']);
}

// A character has a code if it stands for nucleotides, a quarter in n_probs for each of
// them, and the same nucleotides as all characters with its code.
TEST(SequenceTest, NucleotideSetsAgreeWithTheOtherTables) {
    for (size_t c = 0; c < n_sets.size(); ++c) {
        const std::string &set = n_sets[c];
        EXPECT_EQ(seq_ntext_table[c] < alph_size_ext, !set.empty()) << "character " << c;
        EXPECT_EQ(n_probs[c] * alph_size, set.size()) << "character " << c;
        EXPECT_TRUE(std::ranges::includes(alph, set)) << "character " << c;
        if (!set.empty()) {
            EXPECT_EQ(n_sets[static_cast<unsigned char>(alph_ext[seq_ntext_table[c]])], set) << "character " << c;
        }
    }
}

// ------------------------------------------------------------------ reader --

TEST(ReaderTest, ReadFastaUpperCasesAndSanitizes) {
    std::istringstream fin(">chr1 some description\nacgt\nACGT\n");
    auto [seq, header] = read_fasta(fin);

    EXPECT_EQ("chr1", header);
    EXPECT_EQ("ACGTACGT", seq);
}

TEST(ReaderTest, ReadFastaReplacesUnknownBytesWithN) {
    std::string fasta = ">chr1\nAC";
    fasta.push_back(static_cast<char>(0xC3));
    fasta += "gt\n";

    std::istringstream fin(fasta);
    auto [seq, header] = read_fasta(fin);

    EXPECT_EQ("chr1", header);
    EXPECT_EQ("ACNGT", seq);
}

// --------------------------------------------------- MonotoneDiagonalProfile --

TEST(DiagonalProfileTest, ForwardStoresDisjointAscendingRecords) {
    chr_aln::ForwardDiagonalProfile profile;
    EXPECT_TRUE(profile.empty());
    EXPECT_FALSE(profile.get_global_min().has_value());

    EXPECT_TRUE(profile.extend(0, 10, Penalty(5)));
    EXPECT_TRUE(profile.extend(10, 20, Penalty(7)));

    ASSERT_EQ(2u, profile.size());
    EXPECT_EQ(Penalty(5), profile.get_global_min().value());
    EXPECT_EQ(0, profile.get_global_begin());
    EXPECT_EQ(20, profile.get_global_end());
}

TEST(DiagonalProfileTest, ForwardExtendsAnEqualPenaltyRun) {
    chr_aln::ForwardDiagonalProfile profile;
    ASSERT_TRUE(profile.extend(0, 10, Penalty(5)));

    // same penalty and a longer reach: the existing record grows
    EXPECT_TRUE(profile.extend(0, 15, Penalty(5)));
    EXPECT_EQ(1u, profile.size());
    EXPECT_EQ(15, profile.get_global_end());

    // an empty or non-advancing range changes nothing
    EXPECT_FALSE(profile.extend(5, 5, Penalty(5)));
    EXPECT_FALSE(profile.extend(0, 12, Penalty(5)));
    EXPECT_EQ(1u, profile.size());
}

TEST(DiagonalProfileTest, ForwardQueryFindsTheCoveringRecord) {
    chr_aln::ForwardDiagonalProfile profile;
    ASSERT_TRUE(profile.extend(0, 10, Penalty(5)));
    ASSERT_TRUE(profile.extend(10, 20, Penalty(7)));

    auto [begin, end] = profile.query_min(0, 5);
    ASSERT_NE(begin, end);
    EXPECT_EQ(Penalty(5), begin->penalty);

    auto [begin2, end2] = profile.query_min(12, 15);
    ASSERT_NE(begin2, end2);
    EXPECT_EQ(Penalty(7), begin2->penalty);

    // a query past everything stored comes back empty
    auto [begin3, end3] = profile.query_min(100, 200);
    EXPECT_EQ(begin3, end3);
}

// The descending specialisation is never instantiated by the aligner, so a
// compile error in its branch went unnoticed. Instantiating it here keeps that
// branch built.
TEST(DiagonalProfileTest, BackwardProfileInstantiates) {
    chr_aln::BackwardDiagonalProfile profile;
    EXPECT_TRUE(profile.empty());

    auto [begin, end] = profile.query_min(0, 10);
    EXPECT_EQ(begin, end);

    auto [rbegin, rend] = profile.query_min_range(0, 10);
    EXPECT_EQ(rbegin, rend);
}
// --------------------------------------------------------------- Ranges --
TEST(RangesTest, TrimAccumulatesOnBothEnds) {
    Ranges r(100, 200, false, 300, 400, false);
    EXPECT_EQ(0, r.left_trim);
    EXPECT_EQ(0, r.right_trim);

    r.trim_prefix(7);
    r.trim_suffix(3);

    EXPECT_EQ(7, r.left_trim);
    EXPECT_EQ(3, r.right_trim);
    EXPECT_EQ(107, r.rbegin);
    EXPECT_EQ(197, r.rend);
    EXPECT_EQ(307, r.qbegin);
    EXPECT_EQ(397, r.qend);
    EXPECT_EQ(90u, r.size());
}

TEST(RangesTest, TrimOnAnInvertedRangeMovesTheOppositeQueryEnd) {
    Ranges r(100, 200, false, 300, 400, true);

    r.trim_prefix(10);
    EXPECT_EQ(110, r.rbegin);
    EXPECT_EQ(390, r.qend);     // inverted: the query shrinks from the far end
    EXPECT_EQ(90u, r.size());

    r.trim_suffix(5);
    EXPECT_EQ(195, r.rend);
    EXPECT_EQ(305, r.qbegin);
    EXPECT_EQ(85u, r.size());
}

// The constructor's trailing parameters were unnamed, so the trim counts they
// were given were silently replaced with zero.
TEST(RangesTest, ConstructorKeepsTheTrimCounts) {
    Ranges r(100, 200, false, 300, 400, false, 7, 3);
    EXPECT_EQ(7, r.left_trim);
    EXPECT_EQ(3, r.right_trim);
}

TEST(RangesTest, CopyKeepsTheTrimCounts) {
    Ranges r(100, 200, false, 300, 400, false);
    r.trim_prefix(7);
    r.trim_suffix(3);

    const Ranges copy = r;
    EXPECT_EQ(7, copy.left_trim);
    EXPECT_EQ(3, copy.right_trim);
}

TEST(RangesTest, RcRangesFlipsTheQueryAndKeepsTheTrims) {
    const SOffset query_size = 1000;

    Ranges r(100, 200, false, 300, 400, false);
    r.trim_prefix(7);
    r.trim_suffix(3);

    const std::vector<Ranges> flipped = rc_ranges({ r }, query_size);
    ASSERT_EQ(1u, flipped.size());

    // reference coordinates are untouched, query coordinates mirror
    EXPECT_EQ(r.rbegin, flipped[0].rbegin);
    EXPECT_EQ(r.rend, flipped[0].rend);
    EXPECT_EQ(query_size - r.qend, flipped[0].qbegin);
    EXPECT_EQ(query_size - r.qbegin, flipped[0].qend);
    EXPECT_NE(r.qorientation, flipped[0].qorientation);

    EXPECT_EQ(r.left_trim, flipped[0].left_trim);
    EXPECT_EQ(r.right_trim, flipped[0].right_trim);
}

TEST(RangesTest, RcRangesRoundTrips) {
    const SOffset query_size = 1000;
    const Ranges r(100, 200, false, 300, 400, false, 7, 3);

    const std::vector<Ranges> once = rc_ranges({ r }, query_size);
    const std::vector<Ranges> twice = rc_ranges(once, query_size);

    ASSERT_EQ(1u, twice.size());
    EXPECT_EQ(r, twice[0]);
    EXPECT_EQ(r.left_trim, twice[0].left_trim);
    EXPECT_EQ(r.right_trim, twice[0].right_trim);
}

// Three anchors for the same target interval, as a repeat gives when the query has it
// once on the forward strand and twice as a reverse complement. Anchors for the same
// target interval are ordered by ascending query position, unless both of them are
// reverse-complement, and then by descending query position. With these three, the two
// rules go around in a circle.
TEST(RangesTest, OrderOfAnchorsForTheSameTargetIntervalIsConsistent) {
    const Ranges fwd(0, 40, false, 100, 140, false);
    const Ranges inv_before(0, 40, false, 0, 40, true);
    const Ranges inv_after(0, 40, false, 200, 240, true);
    const std::vector<Ranges> anchors { fwd, inv_before, inv_after };

    // what std::sort needs of an order
    for (const auto &a : anchors) {
        EXPECT_FALSE(a < a) << a;

        for (const auto &b : anchors) {
            EXPECT_FALSE(a < b && b < a) << "[" << a << "] and [" << b << "]";

            for (const auto &c : anchors) {
                if (a < b && b < c) {
                    EXPECT_TRUE(a < c) << "[" << a << "] < [" << b << "] < [" << c << "], but not ["
                                       << a << "] < [" << c << "]";
                }
            }
        }
    }

    // sorted anchors start with one that no other anchor is ordered before
    size_t num_first = std::count_if(anchors.begin(), anchors.end(), [&](const auto &a) {
        return std::none_of(anchors.begin(), anchors.end(), [&](const auto &b) { return b < a; });
    });
    EXPECT_LT(0u, num_first) << "every anchor has another one that is ordered before it";
}

// ------------------------------------------------------------ read_mummer --

namespace {

// target and query share "ACGTACGT" at target[0..8) and query[2..10)
struct MummerFixture {
    std::string target = "ACGTACGTAA";
    std::string query = "TTACGTACGT";
    std::string query_rc = reverse_complement(query);
    std::string theader = "ref";
    std::string qheader = "qry";

    std::vector<Ranges> read(const std::string &text, SOffset min_len = 8) {
        std::istringstream fin(text);
        return read_mummer(fin, target, theader, query, qheader, query_rc, min_len);
    }
};

} // namespace

TEST(ReadMummerTest, ParsesAForwardMatch) {
    MummerFixture f;
    const std::vector<Ranges> mums = f.read("> qry\n1 3 8\n");

    ASSERT_EQ(1u, mums.size());
    EXPECT_EQ(0, mums[0].rbegin);
    EXPECT_EQ(8, mums[0].rend);
    EXPECT_EQ(2, mums[0].qbegin);
    EXPECT_EQ(10, mums[0].qend);
    EXPECT_FALSE(mums[0].qorientation);
}

// MUMmer output ends with a newline, so the final getline hands back an empty
// line. It used to be parsed as a record, leaving the coordinates untouched.
TEST(ReadMummerTest, SkipsBlankTrailingLines) {
    MummerFixture f;
    EXPECT_EQ(1u, f.read("> qry\n1 3 8\n").size());
    EXPECT_EQ(1u, f.read("> qry\n1 3 8\n\n").size());
    EXPECT_EQ(1u, f.read("> qry\n1 3 8\n   \n\t\n").size());
}

TEST(ReadMummerTest, RejectsATruncatedLine) {
    MummerFixture f;
    EXPECT_THROW(f.read("> qry\n1 3\n"), std::runtime_error);
    EXPECT_THROW(f.read("> qry\nnot a mum\n"), std::runtime_error);
}

// A negative field parses "successfully" into an unsigned type and wraps to a
// huge value, so the coordinates have to be read signed and range-checked.
TEST(ReadMummerTest, RejectsNegativeCoordinates) {
    MummerFixture f;
    EXPECT_THROW(f.read("> qry\n-1 3 8\n"), std::runtime_error);
    EXPECT_THROW(f.read("> qry\n1 -3 8\n"), std::runtime_error);
    EXPECT_THROW(f.read("> qry\n1 3 -8\n"), std::runtime_error);
    EXPECT_THROW(f.read("> qry\n0 3 8\n"), std::runtime_error);
}

TEST(ReadMummerTest, IgnoresExtraColumns) {
    MummerFixture f;
    // some MUMmer modes emit a fourth field
    EXPECT_EQ(1u, f.read("> qry\n1 3 8 extra\n").size());
}

// ----------------------------------------------------------------- MaxTree --

namespace {

// the leaves and values that a lookup gives, in the order in which it gives them
using Found = std::vector<std::pair<size_t, int>>;

} // namespace

// Of the leaves in the range that were set, the highest one comes first. The leaf 0 is
// outside the range and the leaf 2 was not set.
TEST(MaxTreeTest, ForEachBestGoesFromHighestToLowest) {
    MaxTree<int> tree(5);
    tree.set(0, 9);
    tree.set(1, 3);
    tree.set(3, 7);
    tree.set(4, 5);

    std::vector<MaxTreeBase<int>::TreeRange> ranges;
    Found found;
    tree.for_each_best(1, 5, ranges, [&](size_t leaf, int value) {
        found.emplace_back(leaf, value);
        return true;
    });
    EXPECT_EQ(Found({ { 3, 7 }, { 4, 5 }, { 1, 3 } }), found);
}

TEST(MaxTreeTest, ForEachBestStopsWhenTheCallbackReturnsFalse) {
    MaxTree<int> tree(3);
    tree.set(0, 1);
    tree.set(1, 2);
    tree.set(2, 3);

    std::vector<MaxTreeBase<int>::TreeRange> ranges;
    Found found;
    tree.for_each_best(0, 3, ranges, [&](size_t leaf, int value) {
        found.emplace_back(leaf, value);
        return found.size() < 2;
    });
    EXPECT_EQ(Found({ { 2, 3 }, { 1, 2 } }), found);
}

TEST(MaxTreeTest, UnsetLeafIsNotLookedUp) {
    MaxTree<int> tree(3);
    tree.set(0, 1);
    tree.set(1, 3);
    tree.set(2, 2);
    tree.unset(1);

    std::vector<MaxTreeBase<int>::TreeRange> ranges;
    Found found;
    tree.for_each_best(0, 3, ranges, [&](size_t leaf, int value) {
        found.emplace_back(leaf, value);
        return true;
    });
    EXPECT_EQ(Found({ { 2, 2 }, { 0, 1 } }), found);
}

// Five leaves whose ranks are in another order. The first three ranks have the leaves
// 2, 0 and 3, and of these, 2 and 0 are before the leaf 3. A leaf only comes up once it
// was set.
TEST(MaxTree2DTest, ForEachBestOnlyHasLeavesBeforeTheRankAndTheLeaf) {
    MaxTree2D<int> tree({ 2, 0, 3, 1, 4 });
    tree.set(3, 1, 9);
    tree.set(0, 2, 7);
    tree.set(2, 3, 8);
    tree.set(4, 4, 1);

    std::vector<MaxTreeBase<int>::TreeRange> ranges;
    Found found;
    auto add = [&](size_t leaf, int value) {
        found.emplace_back(leaf, value);
        return true;
    };

    tree.for_each_best(3, 3, ranges, add);
    EXPECT_EQ(Found({ { 2, 7 } }), found);

    tree.set(1, 0, 5);
    found.clear();
    tree.for_each_best(3, 3, ranges, add);
    EXPECT_EQ(Found({ { 2, 7 }, { 0, 5 } }), found);

    found.clear();
    tree.for_each_best(5, 5, ranges, add);
    EXPECT_EQ(Found({ { 1, 9 }, { 3, 8 }, { 2, 7 }, { 0, 5 }, { 4, 1 } }), found);

    // the leaf 3 is at the rank 2
    tree.unset(2, 3);
    found.clear();
    tree.for_each_best(5, 5, ranges, add);
    EXPECT_EQ(Found({ { 1, 9 }, { 2, 7 }, { 0, 5 }, { 4, 1 } }), found);
}

// with one byte for each leaf
TEST(MaxTree2DTest, LeafTypeCanBeChosen) {
    MaxTree2D<int, uint8_t> tree({ 1, 0 });
    tree.set(0, 1, 4);
    tree.set(1, 0, 6);

    std::vector<MaxTreeBase<int>::TreeRange> ranges;
    Found found;
    tree.for_each_best(2, 2, ranges, [&](size_t leaf, int value) {
        found.emplace_back(leaf, value);
        return true;
    });
    EXPECT_EQ(Found({ { 0, 6 }, { 1, 4 } }), found);
}

// The same five leaves, looked up by their value minus ten times their rank. The leaf 1,
// which has the highest value, is at the rank 3, so it comes after the leaves 2 and 0.
// The leaf 3 is not before the leaf 3, and the leaf 4 is not at one of the first four
// ranks.
TEST(MaxTree2DTest, ForEachBestWithABonusForTheRank) {
    MaxTree2D<int> tree({ 2, 0, 3, 1, 4 });
    tree.set(3, 1, 9);
    tree.set(0, 2, 7);
    tree.set(2, 3, 8);
    tree.set(4, 4, 1);
    tree.set(1, 0, 5);

    std::vector<MaxTreeBase<int>::TreeRange> ranges;
    Found found;
    tree.for_each_best(4, 3, ranges, [](size_t rank) { return -10 * static_cast<int>(rank); },
                       [&](size_t leaf, int value) {
        found.emplace_back(leaf, value);
        return true;
    });
    EXPECT_EQ(Found({ { 2, 7 }, { 0, -5 }, { 1, -21 } }), found);
}

// ---------------------------------------------------------- ChainScoreModel --

// Opening an inversion has a score that is not above 0, so its penalty, which is minus
// twice that, is not below 0. Extending one has no penalty in this model.
TEST(ChainScoreModelTest, InvPenaltyIsMinusTwiceTheScore) {
    ChainScoreModel model(0.005, 0.007, 0.02, 26, 31);

    EXPECT_GT(model.get_inv_penalty(0, true), 0);
    EXPECT_EQ(model.inv_open_s * -2, model.get_inv_penalty(0, true));
    EXPECT_EQ(model.get_inv_penalty(0, true), model.get_inv_penalty(100, true));
    EXPECT_EQ(0, model.get_inv_penalty(100, false));
}

// ----------------------------------------------------------------- kernels --

// The kernel of a context: the probability that two bases drawn after it are the same
// one. A base that is n of the k bases of the context has
// (alpha / alph_size + n) / (alpha + k).
static long double get_kernel(std::string_view context) {
    return get_kmer_entropies().kernels[context.size()][init_kmer(context)];
}

// the probability of a base that is n of the k bases of a context
static long double get_base_prob(long double n, size_t k) {
    return (alpha / alph_size + n) / (alpha + k);
}

// The kernels come from the logarithms of the probabilities, so with an alpha that is
// not a power of 2 they are off by a few epsilons
static constexpr long double kernel_tol = 64 * std::numeric_limits<long double>::epsilon();

TEST(KernelTest, EmptyContextIsUniform) {
    EXPECT_NEAR(1.0L / alph_size, get_kernel(""), 1e-15L);
}

TEST(KernelTest, BaseOfTheContextIsMoreLikely) {
    // A is the one base of the context, and the others are none of it
    long double a = get_base_prob(1, 1);
    long double other = get_base_prob(0, 1);
    EXPECT_NEAR(a * a + (alph_size - 1) * other * other, get_kernel("A"), kernel_tol);
    EXPECT_GT(get_kernel("A"), get_kernel(""));

    // A is all three
    a = get_base_prob(3, 3);
    other = get_base_prob(0, 3);
    EXPECT_NEAR(a * a + (alph_size - 1) * other * other, get_kernel("AAA"), kernel_tol);
    EXPECT_GT(get_kernel("AAA"), get_kernel("A"));
}

TEST(KernelTest, OrderOfTheContextDoesNotMatter) {
    // A, C and G are one of the three each, and T is none
    long double one = get_base_prob(1, 3);
    long double none = get_base_prob(0, 3);
    EXPECT_NEAR(3 * one * one + (alph_size - 3) * none * none, get_kernel("ACG"), kernel_tol);
    EXPECT_NEAR(get_kernel("ACG"), get_kernel("GCA"), kernel_tol);
}

// The match penalty of the chain score model is for a kernel of 1 / alph_size at
// least, see b in ChainScoreModel: with less, it is negative. Each of the nucleotides
// has a probability after any context, also one with other characters, and the alph_size
// of them add up to 1, so the kernel is never less.
TEST(KernelTest, NoContextIsBelowUniform) {
    std::vector<std::string> contexts{ "" };
    for (size_t begin = 0; begin < contexts.size(); ++begin) {
        const std::string context = contexts[begin];
        EXPECT_GE(get_kernel(context), 1.0L / alph_size) << "context " << context;
        EXPECT_LE(get_kernel(context), 1.0L + 1e-15L) << "context " << context;
        if (context.size() < entropy_k) {
            for (char c : alph_ext) {
                contexts.emplace_back(context + c);
            }
        }
    }

    size_t num_contexts = 0;
    for (size_t k = 0, num_of_k = 1; k <= entropy_k; ++k, num_of_k *= alph_size_ext) {
        num_contexts += num_of_k;
    }
    EXPECT_EQ(num_contexts, contexts.size());
}

// A k-mer with a character that stands for more than one nucleotide has the sum of the
// k-mers that it stands for.
TEST(KernelTest, UncertainKmerHasTheSumOverItsNucleotides) {
    // up to the longest k-mer below
    const auto l2probs_kmer = get_l2probs_kmer(4, alpha);
    auto get_prob = [&](std::string_view kmer) {
        return std::exp2(l2probs_kmer[kmer.size()][init_kmer(kmer)].first);
    };

    EXPECT_NEAR(get_prob("AA") + get_prob("AG"), get_prob("AR"), 1e-15L);
    EXPECT_NEAR(get_prob("AA") + get_prob("AG") + get_prob("GA") + get_prob("GG"), get_prob("RR"), 1e-15L);
    EXPECT_NEAR(1.0L, get_prob("N"), 1e-15L);
    EXPECT_NEAR(1.0L, get_prob("NNNN"), 1e-15L);

    // only a k-mer of nucleotides is marked as one
    EXPECT_TRUE(l2probs_kmer[2][init_kmer("AG")].second);
    EXPECT_FALSE(l2probs_kmer[2][init_kmer("AR")].second);
}

// An N can be any nucleotide, so a context has the same kernel with it as without it.
TEST(KernelTest, NInTheContextTellsNothing) {
    EXPECT_NEAR(get_kernel(""), get_kernel("N"), 1e-15L);
    EXPECT_NEAR(get_kernel("A"), get_kernel("AN"), 1e-15L);
    EXPECT_NEAR(get_kernel("A"), get_kernel("NAN"), 1e-15L);
    EXPECT_NEAR(get_kernel("AC"), get_kernel("ANC"), 1e-15L);
}

TEST(KernelTest, UncertainBaseOfTheContextIsEachOfItsNucleotides) {
    // After R, which is A or G as likely, A and G are half of the context each, and C
    // and T are none of it
    long double half = get_base_prob(0.5L, 1);
    long double none = get_base_prob(0, 1);
    EXPECT_NEAR(2 * half * half + (alph_size - 2) * none * none, get_kernel("R"), kernel_tol);

    // After AR, the R is the A that A is likely to be followed by, or a G
    long double r_is_a = get_base_prob(1, 1) / (get_base_prob(1, 1) + get_base_prob(0, 1));
    long double a = r_is_a * get_base_prob(2, 2) + (1 - r_is_a) * get_base_prob(1, 2);
    long double g = r_is_a * get_base_prob(0, 2) + (1 - r_is_a) * get_base_prob(1, 2);
    none = get_base_prob(0, 2);
    EXPECT_NEAR(a * a + g * g + (alph_size - 2) * none * none, get_kernel("AR"), kernel_tol);
}

TEST(KernelTest, L2KernelIsOfTheBasesBeforeEachBase) {
    // longer than a context, so that the last ones have entropy_k bases before them
    const std::string seq = std::string("CAAAGTTCAG").substr(0, entropy_k + 3);
    ASSERT_EQ(entropy_k + 3, seq.size());

    std::vector<long double> l2kernels;
    call_kmer_l2kernels(seq, entropy_k, [&](kmer_t, long double l2kernel) {
        l2kernels.emplace_back(l2kernel);
    });

    // of the last entropy_k bases at most
    ASSERT_EQ(seq.size(), l2kernels.size());
    for (size_t i = 0; i < seq.size(); ++i) {
        size_t begin = i > entropy_k ? i - entropy_k : 0;
        EXPECT_NEAR(std::log2(get_kernel(std::string_view(seq).substr(begin, i - begin))), l2kernels[i], 1e-15L)
            << "base " << i;
    }
}

TEST(KernelTest, SeqIndexSumsTheL2KernelsOfARange) {
    const std::string seq = "CAAAG";
    SeqIndex idx(seq);

    EXPECT_EQ(0.0L, idx.get_l2prob(2, 2));
    EXPECT_NEAR(std::log2(get_kernel("C")) + std::log2(get_kernel("CA")), idx.get_l2prob(1, 3), 1e-15L);
    EXPECT_EQ(idx.get_l2prob(1, 3), idx.get_l2prob(std::string_view(seq).substr(1, 2)));
    EXPECT_NEAR(idx.get_l2prob(0, 2) + idx.get_l2prob(2, 5), idx.get_l2prob(), 1e-15L);
    EXPECT_EQ(-idx.get_l2prob(), idx.get_entropy());
}

// A context with an N had no kernel, so all sums after the first N of a sequence were
// not finite.
TEST(KernelTest, SeqIndexIsFiniteAfterAnN) {
    const std::string seq = "ACNGT";
    SeqIndex idx(seq);

    for (long double prefix : idx.prefix_l2kernels) {
        EXPECT_TRUE(std::isfinite(prefix));
    }

    // the bases after the N, each with the entropy_k bases before it at most
    long double l2kernels = 0.0L;
    for (size_t i = 3; i < seq.size(); ++i) {
        size_t begin = i > entropy_k ? i - entropy_k : 0;
        l2kernels += std::log2(get_kernel(std::string_view(seq).substr(begin, i - begin)));
    }

    EXPECT_NEAR(l2kernels, idx.get_l2prob(3, 5), 1e-15L);
}

// What a match and a mismatch are expected to have after the contexts of a length.
// With one base, all contexts have the same kernel, and after two different ones, the
// next bases are the same if they are the base of one context and not of the other,
// for two of the nucleotides, or of neither, for the others.
TEST(KernelTest, ExpectedEntropiesOfContextsOfOneBase) {
    long double one = get_base_prob(1, 1);
    long double none = get_base_prob(0, 1);
    long double same = 2 * one * none + (alph_size - 2) * none * none;
    EXPECT_NEAR(-std::log2(get_kernel("A")), get_kmer_entropies().exp_entropies[1].first, kernel_tol);
    EXPECT_NEAR(-std::log2(1 - same), get_kmer_entropies().exp_entropies[1].second, kernel_tol);
}

TEST(KernelTest, SeqIndexScoresAreOfTheLongestContext) {
    EXPECT_EQ(get_kmer_entropies().exp_entropies[entropy_k].first, SeqIndex::get_match_score());
    EXPECT_EQ(get_kmer_entropies().exp_entropies[entropy_k].second, SeqIndex::get_mismatch_score());
    EXPECT_GT(SeqIndex::get_match_score(), 0.0L);
    EXPECT_GT(SeqIndex::get_mismatch_score(), 0.0L);
}
