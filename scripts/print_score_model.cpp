// Prints the score models that chr_aln has, as main.cpp makes them, with the alpha of
// helpers_seq_enc.h that it is compiled with: the match and mismatch scores of the
// connection model, the integer match and mismatch scores, and the integer penalties,
// as name, tab, value on each line.
// compare_alphas.py compiles this with each of the alphas that it compares.

#include "chaining_score_model.h"
#include "helpers_score_model.h"

#include <iostream>

int main() {
    // as in main.cpp
    SOffset k = 31;
    long double substitution_rate = 0.005;
    long double mutation_rate_no_long = 0.007;
    long double mutation_rate = 0.02;
    Offset long_indel_cutoff = 26;

    ChainScoreModel chain_score_model(substitution_rate, mutation_rate_no_long, mutation_rate,
                                      long_indel_cutoff, k);
    ChainScoreModel connection_score_model = chain_score_model.get_connection_score_model(
        substitution_rate, mutation_rate_no_long, mutation_rate, long_indel_cutoff
    );
    ScoreModel score_model = connection_score_model.get_score_model();

    std::cout << "alpha\t" << alpha << "\n"
              << "mk\t" << connection_score_model.mk << "\n"
              << "xk\t" << connection_score_model.xk << "\n"
              << "match_s\t" << score_model.match_s << "\n"
              << "mismatch_s\t" << score_model.mismatch_s << "\n"
              << "X\t" << score_model.mismatch_p << "\n"
              << "O1\t" << score_model.gap_open_p << "\n"
              << "E1\t" << score_model.gap_ext_p << "\n"
              << "O2\t" << score_model.gap_open2_p << "\n"
              << "E2\t" << score_model.gap_ext2_p << "\n"
              << "IO\t" << score_model.inv_open_p << "\n"
              << "MaxPenaltyJump\t" << score_model.max_pen << "\n"
              << "GapModelSwitchLen\t" << score_model.gap_switch << "\n";
}
