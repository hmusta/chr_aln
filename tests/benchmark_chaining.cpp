#include <benchmark/benchmark.h>

#include "helpers.hpp"

#include <algorithm>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include <csignal>
#include <cstdio>
#include <unistd.h>

#include "chain_lookup.hpp"
#include "chaining.hpp"

// Random small cases for the chainer with inversions: the time that it takes for them,
// and a stress test of it. A build with assertions checks the chain of each case with
// few enough anchors against a search over all chains, see chain_inverted_ranges(), so
// that is the build to run this in after a change to what the chainer leaves out. That
// is all cases of up to 25 copies, and more than half of those of up to 80. Without
// assertions, the only check is that no chain has more than the best chain without
// inversions.
namespace {

// what the case that is being chained was made from, for print_chained_case()
volatile std::sig_atomic_t chained_seed = 0;
volatile std::sig_atomic_t chained_max_pieces = 0;

// A failed assertion aborts, and does not say for which case, so this does
void print_chained_case(int) {
    char message[64];
    const int len = std::snprintf(message, sizeof(message), "while chaining the case of max_pieces %d, seed %d\n",
                                  static_cast<int>(chained_max_pieces), static_cast<int>(chained_seed));
    if (len > 0)
        std::ignore = write(STDERR_FILENO, message, std::min<size_t>(len, sizeof(message) - 1));
}

const auto default_abort_handler = std::signal(SIGABRT, print_chained_case);

// two sequences and their anchors, what make_case() made them from, and the penalty of
// the best chain without inversions, negated
struct ChainCase {
    ChainCase(unsigned seed, int max_pieces, std::string &&target_seq, std::string &&query_seq,
              std::vector<Ranges> &&ranges)
          : seed(seed), max_pieces(max_pieces), target(std::move(target_seq)), query(std::move(query_seq)),
            query_rc(reverse_complement(query)), anchors(std::move(ranges)), target_idx(target),
            query_idx(query), query_rc_idx(query_rc) {}

    // the indexes refer to the sequences
    ChainCase(const ChainCase&) = delete;
    ChainCase& operator=(const ChainCase&) = delete;

    std::pair<std::vector<Ranges>, ChainScore> chain(const ChainScoreModel &chain_score_model,
                                                     bool chain_inversions) const {
        chained_seed = seed;
        chained_max_pieces = max_pieces;
        std::vector<Ranges> ranges = anchors;
        return chain_ranges(target_idx, query_idx, query_rc_idx, target, query, query_rc, ranges,
                            chain_score_model, chain_inversions, 1);
    }

    unsigned seed;
    int max_pieces;
    std::string target;
    std::string query;
    std::string query_rc;
    std::vector<Ranges> anchors;
    SeqIndex target_idx;
    SeqIndex query_idx;
    SeqIndex query_rc_idx;
    ChainScore forward_score = 0;
};

// A target of a few pieces, and a query that is put together from copies of parts of it
// and from other bases, with the anchor that each copy gives. A third of the copies are
// inverted. Most of them are of a part right after the last one, which they can overlap
// or leave a gap to, and the others are of any part, so there are anchors off the
// diagonal too. Some pieces of the target and some of the other bases are one base or a
// few bases repeated, which a gap has much less for. There are up to max_pieces copies.
// It is nothing if no copy is inverted
std::unique_ptr<ChainCase> make_case(unsigned seed, int max_pieces) {
    const int min_len = 16;
    std::mt19937 gen(seed);
    auto rnd = [&](int lo, int hi) { return lo + static_cast<int>(gen() % (hi - lo + 1)); };
    auto random_seq = [&](int len) {
        static const std::string repeats[] = { "A", "AC", "CATTC" };
        const int kind = rnd(0, 5);
        std::string seq(len, 'A');
        for (int i = 0; i < len; ++i) {
            seq[i] = kind < 3 ? repeats[kind][i % repeats[kind].size()] : "ACGT"[gen() % 4];
        }

        return seq;
    };

    std::string target;
    const int num_target_pieces = rnd(2, 8);
    for (int i = 0; i < num_target_pieces; ++i) {
        target += random_seq(rnd(40, 400));
    }

    const int target_len = target.size();
    std::string query;
    std::vector<Ranges> anchors;
    std::set<std::tuple<int, int, size_t, bool>> seen;
    bool has_inverted = false;
    const int num_pieces = rnd(2, max_pieces);
    int pos = 0;
    for (int i = 0; i < num_pieces; ++i) {
        // other bases before the copy
        if (!rnd(0, 2))
            query += random_seq(rnd(1, rnd(0, 3) ? 60 : 500));

        int begin = rnd(0, target_len - min_len);
        if (rnd(0, 9) < 6)
            begin = std::clamp(pos + (rnd(0, 3) ? rnd(-10, 40) : rnd(0, 300)), 0, target_len - min_len);

        const int len = std::min(rnd(min_len, 90), target_len - begin);
        const bool inverted = !rnd(0, 2);
        std::string copy = target.substr(begin, len);
        if (inverted)
            copy = reverse_complement(copy);

        // the copy can begin with the bases that the query ends with
        size_t qbegin = query.size();
        const size_t overlap = !rnd(0, 4) ? rnd(1, 12) : 0;
        if (overlap && overlap <= query.size() && !query.compare(query.size() - overlap, overlap, copy, 0, overlap))
            qbegin -= overlap;

        query += copy.substr(query.size() - qbegin);
        if (seen.emplace(begin, len, qbegin, inverted).second) {
            anchors.emplace_back(begin, begin + len, false, qbegin, qbegin + len, inverted);
            has_inverted |= inverted;
        }

        if (!inverted || rnd(0, 1))
            pos = begin + len;
    }

    if (!rnd(0, 2))
        query += random_seq(rnd(1, 300));

    if (!has_inverted)
        return {};

    return std::make_unique<ChainCase>(seed, max_pieces, std::move(target), std::move(query), std::move(anchors));
}

ChainScoreModel make_model() { return ChainScoreModel(ScoreModel(0.005, 0.007, 0.02, 26), 16); }

// the cases of the first num_seeds seeds, which are made once
const std::vector<std::unique_ptr<ChainCase>>& get_cases(int max_pieces, unsigned num_seeds) {
    static std::map<std::pair<int, unsigned>, std::vector<std::unique_ptr<ChainCase>>> all_cases;
    auto [it, is_new] = all_cases.try_emplace({ max_pieces, num_seeds });
    if (is_new) {
        const ChainScoreModel chain_score_model = make_model();
        for (unsigned seed = 1; seed <= num_seeds; ++seed) {
            if (std::unique_ptr<ChainCase> chain_case = make_case(seed, max_pieces)) {
                chain_case->forward_score = chain_case->chain(chain_score_model, false).second;
                it->second.emplace_back(std::move(chain_case));
            }
        }
    }

    return it->second;
}

void BM_ChainRandomCasesWithInversions(benchmark::State &state) {
    const auto &cases = get_cases(state.range(0), state.range(1));
    const ChainScoreModel chain_score_model = make_model();
    size_t num_anchors = 0;
    for (const auto &chain_case : cases) {
        num_anchors += chain_case->anchors.size();
    }

    size_t num_with_inversion = 0;
    for (auto _ : state) {
        num_with_inversion = 0;
        for (const auto &chain_case : cases) {
            const auto [chain, score] = chain_case->chain(chain_score_model, true);

            // a penalty can be off by rounding
            if (score < chain_case->forward_score - 1e-6L * std::max<ChainScore>(1, -chain_case->forward_score)) {
                state.SkipWithError("a chain with inversions has more than the best chain without them");
                return;
            }

            num_with_inversion += std::any_of(chain.begin(), chain.end(), [](const Ranges &anchor) {
                return anchor.qorientation;
            });
        }
    }

    state.SetItemsProcessed(state.iterations() * cases.size());
    state.counters["cases"] = cases.size();
    state.counters["anchors"] = num_anchors;
    state.counters["with_inversion"] = num_with_inversion;
}

// the most copies in a query, and how many seeds
BENCHMARK(BM_ChainRandomCasesWithInversions)
    ->ArgNames({ "max_pieces", "seeds" })
    ->Args({ 12, 2000 })
    ->Args({ 25, 2000 })
    ->Args({ 45, 2000 })
    ->Args({ 80, 2000 })
    ->Unit(benchmark::kMillisecond);

} // namespace
