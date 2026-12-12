import itertools
import math
import random

import matplotlib.pyplot as plt
import numpy as np

# Arial, with the symbols that are written as $k$ in its italic
plt.rcParams.update({
    "font.family": "Arial",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    # text in the PDF stays text, in Arial itself
    "pdf.fonttype": 42,
    # large enough to read when the figure is scaled down to the width of a page
    "font.size": 14,
    "legend.fontsize": 12,
    "legend.title_fontsize": 12,
})

alph = "ACGT"

# as in helpers_seq_enc.h: entropy_k, alpha, and alph_probs, which are all the same
entropy_k = 5
alpha = 0.884
alph_prob = 1 / len(alph)

# as the defaults of Kmask: the k-mers, and the l-mers that are counted in each
kmask_k = 31
kmask_l = 3

# as the default of longdust: the k-mers that are counted
longdust_k = 7


# Each of these gives what the tool has for each prefix of a sequence, as a list of
# which the (n - 1)th is for the first n bases, and None for a prefix that the tool
# has nothing for


# The entropy that chr_aln has, in bits, as SeqIndex::get_entropy(). A base is drawn
# given the entropy_k bases before it, or the fewer that there are, with each
# nucleotide as likely as it is in those and alpha more of the alphabet. Each base adds
# -log2 of the probability that two such draws are the same
def get_chr_aln_entropies(seq):
    entropies = []
    entropy = 0.0
    for i in range(len(seq)):
        context = seq[max(i - entropy_k, 0):i]
        kernel = sum(((alpha * alph_prob + context.count(c)) / (alpha + len(context)))**2 for c in alph)
        entropy -= math.log2(kernel)
        entropies.append(entropy)

    return entropies


# The entropy with what Kmask has for a k-mer, in bits. The entropy of a k-mer is the
# Shannon entropy of its l-mer spectrum: of how many times each l-mer is in it, over
# all of its l-mers. Kmask masks a k-mer if this is under its threshold. The entropy
# of a sequence is the sum over its k-mers, and nothing for one that is shorter than
# a k-mer
def get_kmask_entropies(seq):
    num_lmers = kmask_k - kmask_l + 1
    entropies = [None] * min(kmask_k - 1, len(seq))
    entropy = 0.0
    for begin in range(len(seq) - kmask_k + 1):
        counts = {}
        for i in range(begin, begin + num_lmers):
            lmer = seq[i:i+kmask_l]
            counts[lmer] = counts.get(lmer, 0) + 1

        entropy -= sum(c / num_lmers * math.log2(c / num_lmers) for c in counts.values())
        entropies.append(entropy)

    return entropies


# The entropy from what longdust counts, in bits: log2 of the number of orders that the
# k-mers can be in, which is m! over the product of c! for each k-mer, where m is how
# many k-mers there are and c is how many times the k-mer is among them. Nothing for a
# sequence that has no k-mer. This is not what longdust reports. Its score is the sum
# of log(c!), which is higher for a sequence of lower complexity, less what that sum is
# expected to be for a random sequence. Here that sum is taken off log(m!), so that
# this is higher for a sequence of higher complexity, as an entropy is: it is about m
# times the Shannon entropy of the k-mers
def get_longdust_entropies(seq):
    entropies = [None] * min(longdust_k - 1, len(seq))
    counts = {}
    log_orders = 0.0
    for num_kmers, begin in enumerate(range(len(seq) - longdust_k + 1), 1):
        kmer = seq[begin:begin+longdust_k]
        counts[kmer] = counts.get(kmer, 0) + 1

        # m! / prod c! is m / c times what it is without this k-mer
        log_orders += math.log(num_kmers) - math.log(counts[kmer])
        entropies.append(log_orders / math.log(2))

    return entropies


# A random sequence of num_bases, with GC content gc%: a nucleotide is G or C with that
# probability, each as likely as the other, and A or T otherwise, each as likely as
# the other
def get_random_seq(num_bases, gc, seed):
    weights = [(gc if c in "GC" else 100 - gc) / 2 for c in alph]
    return "".join(random.Random(seed).choices(alph, weights=weights, k=num_bases))


# The probability of each nucleotide in a random sequence with GC content gc%, as
# get_random_seq() has it
def get_base_probs(gc):
    return {c: (gc if c in "GC" else 100 - gc) / 200 for c in alph}


# The entropy per base of a random sequence with GC content gc%, in bits: the Shannon
# entropy of the source, which each base is drawn from on its own
def get_source_entropy(gc):
    return -sum(p * math.log2(p) for p in get_base_probs(gc).values() if p > 0)


# The collision entropy per base of the same, in bits: the Renyi entropy of order 2 of
# the source, -log2 of the probability that two bases drawn from it are the same. This
# is what chr_aln has per base, -log2 of its kernel, if what it has after a context is
# the source itself
def get_collision_entropy(gc):
    return -math.log2(sum(p * p for p in get_base_probs(gc).values()))


# The kernel of a context with this alpha, as kernels_kmer has it
def get_kernel(context, context_alpha):
    return sum(((context_alpha * alph_prob + context.count(c)) / (context_alpha + len(context)))**2 for c in alph)


# What chr_aln has per base of a random sequence with GC content gc%, in bits, once there
# are entropy_k bases before it: the expected -log2 of the kernel of the entropy_k bases
# before a base, over all that they can be. The alpha is the one above, unless it is
# given
def get_chr_aln_rate(gc, rate_alpha=None):
    rate_alpha = alpha if rate_alpha is None else rate_alpha
    probs = get_base_probs(gc)
    rate = 0.0
    for context in itertools.product(alph, repeat=entropy_k):
        context_prob = math.prod(probs[c] for c in context)
        if context_prob > 0:
            rate -= context_prob * math.log2(get_kernel(context, rate_alpha))

    return rate


# What a match has after a context of entropy_k bases, as exp_entropy_kmer has it: the
# expected -log2 of the kernel of the context, over the contexts that the model has for
# a sequence with this alpha, with the probability that it has for each
def get_match_entropy(match_alpha):
    entropy = 0.0
    for context in itertools.product(alph, repeat=entropy_k):
        prob = 1.0
        for i, c in enumerate(context):
            prob *= (match_alpha * alph_prob + context[:i].count(c)) / (match_alpha + i)

        entropy -= prob * math.log2(get_kernel(context, match_alpha))

    return entropy


# What Kmask has per base of seq, in bits: the mean over its k-mers of the Shannon
# entropy of their l-mer spectra, as get_kmask_entropies() has them
def get_kmask_rate(seq):
    codes = np.array([alph.index(c) for c in seq])
    lmers = np.zeros(len(seq) - kmask_l + 1, dtype=int)
    for i in range(kmask_l):
        lmers = lmers * len(alph) + codes[i:len(codes) - kmask_l + 1 + i]

    # the l-mers of each k-mer, from the counts of each l-mer up to each position
    num_lmers = kmask_k - kmask_l + 1
    counts = np.zeros((len(lmers) + 1, len(alph)**kmask_l), dtype=int)
    counts[1:][np.arange(len(lmers)), lmers] = 1
    counts = np.cumsum(counts, axis=0)
    windows = (counts[num_lmers:] - counts[:-num_lmers]) / num_lmers
    with np.errstate(divide="ignore", invalid="ignore"):
        entropies = -np.where(windows > 0, windows * np.log2(windows), 0.0).sum(axis=1)

    return entropies.mean()
