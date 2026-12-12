import math
import os
import pickle

import numpy as np

import plot_complexity as pc

# The simulations that the plots are from, which are run once into path, and loaded from
# it by the plots (make simulations.pkl). What is kept of each is what does not depend on
# the alpha of chr_aln, so that it is the same for every alpha:
# - stretches: of seq_len bases with a substitution at each with probability p, how many
#   stretches up to the end of the first run of k matches have each length and number
#   of mismatches (plot_est.py)
# - chr_aln: random sequences over the GC content, as how many of their bases have each
#   count of nucleotides in the entropy_k bases before them, which is all that the
#   entropy of chr_aln is of (plot_alpha.py, plot_alpha_kmask.py)
# - tools: what Kmask and longdust have for random sequences over the GC content
#   (plot_alpha_kmask.py)
# - runs: runs of random sequence with a GC content, in random sequence with all four
#   nucleotides as likely (context_locality.py)
# The settings of all of these are kept with them, and load() checks that they are those
# below, so that a plot is never from simulations with other settings.

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "simulations.pkl")

# the stretches
stretch_p = 0.005
stretch_k = 31
# a long stretch is rare: one in 30,000 has 100 bases, and one in 600 million has 200, so
# the sequence is long
stretch_seq_len = 2 * 10**10
stretch_max_n = 200

# the random sequences over the GC content, which are of the default window of longdust
gcs = tuple(range(0, 51, 5))
seq_len = 5000
chr_aln_num_seqs = 1000
tool_num_seqs = 200

# A count of each nucleotide among up to entropy_k bases is a number in base
# entropy_k + 1, with a digit for each nucleotide. Only those of up to entropy_k bases are
# ever there, so the histograms are of those alone: columns are their numbers, and counts
# what they are
radix = pc.entropy_k + 1
columns = np.array([index for index in range(radix**len(pc.alph))
                    if sum((index // radix**c) % radix for c in range(len(pc.alph))) <= pc.entropy_k])
counts = np.array([[(index // radix**c) % radix for c in range(len(pc.alph))] for index in columns])

# the runs: random sequence of each GC content and length, in flank random bases on each
# side, with all four nucleotides as likely, num_trials times
run_gcs = (0, 10, 40)
run_lens = (1, 2, 4, 8, 16, 32, 64, 128)
flank = 64
num_trials = 2000


# the settings that the simulations are run with
def get_settings():
    return {
        "alph": pc.alph, "entropy_k": pc.entropy_k, "kmask_k": pc.kmask_k, "kmask_l": pc.kmask_l,
        "longdust_k": pc.longdust_k,
        "stretch_p": stretch_p, "stretch_k": stretch_k, "stretch_seq_len": stretch_seq_len,
        "stretch_max_n": stretch_max_n,
        "gcs": gcs, "seq_len": seq_len, "chr_aln_num_seqs": chr_aln_num_seqs, "tool_num_seqs": tool_num_seqs,
        "run_lens": run_lens, "flank": flank, "num_trials": num_trials,
        "run_gcs": run_gcs,
    }


# Stretches from one sequence of seq_len bases or a few more that each have a
# substitution with probability rate, so that all that is needed of the sequence is where
# its mismatches are. A stretch begins at the start of the sequence, or after the mismatch
# that ends a run of k matches or more, and ends with the first k matches of the next
# such run. This gives how many of the stretches have n bases and m mismatches, as
# hist[n][m], for those of up to max_n bases
def simulate_stretches(seq_len, rate, max_n, k, seed=0):
    rng = np.random.default_rng(seed)
    width = max_n - k + 1
    hist = np.zeros((max_n + 1) * width, dtype=np.int64)

    # the sequence is in pieces of this many mismatches, and the stretch that is open
    # at the end of a piece goes on in the next
    chunk = 10**7
    n_open = 0
    m_open = 0
    bases = 0
    while bases < seq_len:
        # the matches before each mismatch
        runs = rng.geometric(rate, chunk) - 1
        bases += int(runs.sum()) + chunk

        # a run of k matches or more ends a stretch, and each shorter run is in the
        # stretch that the next such run ends, with the mismatch after it
        is_long = runs >= k
        num_ended = int(is_long.sum())
        stretch = np.cumsum(is_long) - is_long
        is_short = ~is_long
        ns = np.bincount(stretch[is_short], weights=runs[is_short] + 1, minlength=num_ended + 1)
        ms = np.bincount(stretch[is_short], minlength=num_ended + 1)
        ns[0] += n_open
        ms[0] += m_open
        n_open = ns[num_ended]
        m_open = ms[num_ended]
        ns = ns[:num_ended].astype(np.int64) + k
        ms = ms[:num_ended]
        kept = ns <= max_n
        hist += np.bincount(ns[kept] * width + ms[kept], minlength=hist.size)

    return hist.reshape(max_n + 1, width)


# A random sequence of seq_len bases with GC content gc%, from rng, as the index of each
# of its nucleotides in alph
def get_random_codes(gc, rng):
    probs = pc.get_base_probs(gc)
    return rng.choice(len(pc.alph), size=seq_len, p=[probs[c] for c in pc.alph])


# How many bases of each count there are in each of chr_aln_num_seqs random sequences
# with GC content gc%, where the bases before a base are the entropy_k before it, or the
# fewer that there are, as in get_chr_aln_entropies()
def get_count_hists(gc, rng):
    hists = np.zeros((chr_aln_num_seqs, len(columns)), dtype=np.uint16)
    for s in range(chr_aln_num_seqs):
        codes = get_random_codes(gc, rng)
        ones = np.zeros((seq_len + 1, len(pc.alph)), dtype=int)
        ones[np.arange(1, seq_len + 1), codes] = 1
        cumulative = np.cumsum(ones, axis=0)
        ends = np.arange(seq_len)
        before = cumulative[ends] - cumulative[np.maximum(ends - pc.entropy_k, 0)]
        hist = np.bincount(before @ radix**np.arange(len(pc.alph)), minlength=radix**len(pc.alph))
        hists[s] = hist[columns]

    return hists


# What Kmask has for a sequence, given as the index of each of its nucleotides in alph:
# the mean over its k-mers of the Shannon entropy of their l-mer spectra, in bits, as
# get_kmask_rate() of plot_complexity.py has it
def get_kmask_rate(codes):
    lmers = np.zeros(len(codes) - pc.kmask_l + 1, dtype=int)
    for i in range(pc.kmask_l):
        lmers = lmers * len(pc.alph) + codes[i:len(codes) - pc.kmask_l + 1 + i]

    # the l-mers of each k-mer, from the counts of each l-mer up to each position
    num_lmers = pc.kmask_k - pc.kmask_l + 1
    lmer_counts = np.zeros((len(lmers) + 1, len(pc.alph)**pc.kmask_l), dtype=np.int16)
    lmer_counts[1:][np.arange(len(lmers)), lmers] = 1
    lmer_counts = np.cumsum(lmer_counts, axis=0, dtype=np.int16)
    windows = lmer_counts[num_lmers:] - lmer_counts[:-num_lmers]

    # the entropy of counts c that sum to n is log2(n) - the sum of c log2(c) over n
    c_log_cs = np.zeros(num_lmers + 1)
    c_log_cs[1:] = np.arange(1, num_lmers + 1) * np.log2(np.arange(1, num_lmers + 1))
    entropies = np.log2(num_lmers) - c_log_cs[windows].sum(axis=1) / num_lmers
    return entropies.mean()


# What longdust has for a sequence, given as the index of each of its nucleotides in alph,
# per base: the entropy from its k-mer counts for the whole sequence, as
# get_longdust_entropies() has it, over the length
def get_longdust_rate(codes):
    kmers = np.zeros(len(codes) - pc.longdust_k + 1, dtype=int)
    for i in range(pc.longdust_k):
        kmers = kmers * len(pc.alph) + codes[i:len(codes) - pc.longdust_k + 1 + i]

    # log2 of m! over the product of c!
    kmer_counts = np.bincount(kmers)
    log_orders = math.lgamma(len(kmers) + 1) - sum(math.lgamma(c + 1) for c in kmer_counts[kmer_counts > 1])
    return log_orders / math.log(2) / len(codes)


# What Kmask and longdust have for each of tool_num_seqs random sequences at each GC
# content, from the same sequences: a row for each GC content, and a column for each
# sequence
def simulate_tools(rng):
    kmask = np.zeros((len(gcs), tool_num_seqs))
    longdust = np.zeros_like(kmask)
    for g, gc in enumerate(gcs):
        for s in range(tool_num_seqs):
            codes = get_random_codes(gc, rng)
            kmask[g, s] = get_kmask_rate(codes)
            longdust[g, s] = get_longdust_rate(codes)

    return kmask, longdust


# The runs, as the index of each of the nucleotides in alph of the sequence that each is
# in: for each GC content and length of run, an array with a row for each trial
def simulate_runs(rng):
    flank_probs = [1 / len(pc.alph)] * len(pc.alph)
    runs = {}
    for run_len in run_lens:
        for gc in run_gcs:
            run_probs = [pc.get_base_probs(gc)[c] for c in pc.alph]
            runs[gc, run_len] = np.concatenate([
                rng.choice(len(pc.alph), size=(num_trials, flank), p=flank_probs),
                rng.choice(len(pc.alph), size=(num_trials, run_len), p=run_probs),
                rng.choice(len(pc.alph), size=(num_trials, flank), p=flank_probs),
            ], axis=1).astype(np.uint8)

    return runs


# The simulations, as path has them, which must be there and be with the settings above
def load():
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} is not there: run make simulations.pkl")

    with open(path, "rb") as file:
        simulations = pickle.load(file)

    if simulations["settings"] != get_settings():
        raise ValueError(f"{path} has simulations with other settings: run make simulations.pkl")

    return simulations


if __name__ == "__main__":
    # each from its own random numbers, as the plots had them when they ran their own
    simulations = {"settings": get_settings()}
    simulations["stretch_hist"] = simulate_stretches(stretch_seq_len, stretch_p, stretch_max_n, stretch_k)
    rng = np.random.default_rng(0)
    simulations["count_hists"] = np.array([get_count_hists(gc, rng) for gc in gcs])
    simulations["kmask"], simulations["longdust"] = simulate_tools(np.random.default_rng(0))
    simulations["runs"] = simulate_runs(np.random.default_rng(0))

    # into a file of its own first, so that path is never half written
    with open(path + ".tmp", "wb") as file:
        pickle.dump(simulations, file, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(path + ".tmp", path)
